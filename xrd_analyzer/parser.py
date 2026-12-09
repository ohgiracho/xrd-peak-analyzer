from __future__ import annotations

from pathlib import Path
import re

from .jade_txt import looks_like_jade_measurement_export, parse_jade_measurement_txt
from .models import Measurement, Peak, two_theta_to_d_spacing


STRICT_NUMERIC_LINE_RE = re.compile(
    r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
    r"(?:[\t ,;]+([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?))?"
    r"(?:[\t ,;]+([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?))?"
    r"\s*(?:#.*)?$"
)


def _extract_strict_numbers(line: str) -> list[float] | None:
    match = STRICT_NUMERIC_LINE_RE.match(line)
    if not match:
        return None
    return [float(group) for group in match.groups() if group is not None]


def _infer_kind(records: list[list[float]]) -> str:
    two_column_ratio = sum(1 for record in records if len(record) >= 2) / len(records)
    if len(records) >= 15 and two_column_ratio >= 0.8:
        return "profile"
    return "peak-list"


def parse_txt_content(
    text: str,
    source_name: str,
    input_kind: str,
    wavelength: float,
) -> Measurement:
    """Parse raw XRD text content (.txt, .xy, .csv, .dat, or Jade measurement export)."""
    if looks_like_jade_measurement_export(text):
        return parse_jade_measurement_txt_content(
            text=text,
            source_name=source_name,
            wavelength=wavelength,
        )

    lines = text.splitlines()
    numeric_records: list[list[float]] = []
    dropped_out_of_range = 0
    rejected_non_numeric = 0

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(("#", "//", ";", "%")):
            continue
        numbers = _extract_strict_numbers(stripped)
        if not numbers:
            rejected_non_numeric += 1
            continue
        two_theta = numbers[0]
        if not (0.5 <= two_theta <= 179.5):
            dropped_out_of_range += 1
            continue
        numeric_records.append(numbers)

    if not numeric_records:
        raise ValueError(
            f"No valid XRD numeric rows (0.5 <= 2theta <= 179.5 deg) found in {source_name}."
        )

    resolved_kind = _infer_kind(numeric_records) if input_kind == "auto" else input_kind
    if resolved_kind == "profile" and len(numeric_records) < 3:
        raise ValueError(
            f"At least 3 valid profile points are needed in {source_name}, found {len(numeric_records)}."
        )

    metadata = {
        "line_count": len(lines),
        "numeric_record_count": len(numeric_records),
        "inferred_kind": resolved_kind,
        "dropped_out_of_range_rows": dropped_out_of_range,
        "rejected_non_numeric_lines": rejected_non_numeric,
    }

    if resolved_kind == "profile":
        raw_points = [(record[0], record[1]) for record in numeric_records if len(record) >= 2]
        if len(raw_points) < 3:
            raise ValueError(
                f"Profile mode requires at least 3 two-column rows in {source_name}."
            )
        raw_points.sort(key=lambda item: item[0])
        return Measurement(
            kind="profile",
            wavelength=wavelength,
            raw_points=raw_points,
            metadata=metadata,
        )

    intensities = [record[1] for record in numeric_records if len(record) >= 2]
    max_intensity = max(intensities) if intensities else 100.0
    peaks: list[Peak] = []
    for record in numeric_records:
        two_theta = record[0]
        intensity = record[1] if len(record) >= 2 else max_intensity
        relative_intensity = 100.0 * intensity / max_intensity if max_intensity else 0.0
        peaks.append(
            Peak(
                two_theta=two_theta,
                intensity=intensity,
                relative_intensity=relative_intensity,
                d_spacing=two_theta_to_d_spacing(two_theta, wavelength),
                source="listed",
            )
        )

    peaks.sort(key=lambda peak: peak.two_theta)
    return Measurement(
        kind="peak-list",
        wavelength=wavelength,
        peaks=peaks,
        metadata=metadata,
    )


def parse_jade_measurement_txt_content(
    text: str,
    source_name: str,
    wavelength: float,
) -> Measurement:
    """Parse Jade measurement export directly from text."""
    from .jade_txt import NUMERIC_PAIR_RE

    raw_points: list[tuple[float, float]] = []
    metadata: dict[str, object] = {"jade_export": True, "jade_export_type": "measurement"}
    dropped_out_of_range = 0

    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue

        pair_match = NUMERIC_PAIR_RE.match(stripped)
        if pair_match:
            two_theta = float(pair_match.group(1))
            intensity = float(pair_match.group(2))
            if not (0.5 <= two_theta <= 179.5):
                dropped_out_of_range += 1
                continue
            raw_points.append((two_theta, intensity))
            continue

        if "\t" in line:
            parts = [part.strip() for part in line.split("\t")]
            key = parts[0]
            if not key:
                continue
            value = " ".join(part for part in parts[1:] if part)
            metadata[key] = value

    if len(raw_points) < 3:
        raise ValueError(f"No valid profile points were found in {source_name}")

    raw_points.sort(key=lambda item: item[0])
    metadata["line_count"] = len(text.splitlines())
    metadata["numeric_record_count"] = len(raw_points)
    metadata["inferred_kind"] = "profile"
    metadata["dropped_out_of_range_rows"] = dropped_out_of_range
    return Measurement(
        kind="profile",
        wavelength=wavelength,
        raw_points=raw_points,
        metadata=metadata,
    )


def parse_txt_file(path: Path, input_kind: str, wavelength: float) -> Measurement:
    text = path.read_text(encoding="utf-8", errors="ignore")
    if looks_like_jade_measurement_export(text):
        return parse_jade_measurement_txt(path=path, wavelength=wavelength)
    return parse_txt_content(
        text=text,
        source_name=str(path),
        input_kind=input_kind,
        wavelength=wavelength,
    )
