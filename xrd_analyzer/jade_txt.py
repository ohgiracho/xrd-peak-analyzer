from __future__ import annotations

import json
from pathlib import Path
import re
from typing import Any

from .models import Measurement, Peak, two_theta_to_d_spacing


NUMERIC_PAIR_RE = re.compile(
    r"^\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
    r"[\t ,]+([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*$"
)
NUMBER_RE = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
PDF_ID_RE = re.compile(r"PDF#\s*([^:]+)")
HKL_RE = re.compile(r"\(([^)]+)\)")


def _slugify(value: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9]+", "_", value.strip().lower())
    return cleaned.strip("_") or "jade_phase"


def _meaning_for_intensity(relative_intensity: float, phase_name: str) -> str:
    if relative_intensity >= 85.0:
        return f"Primary identification peak for {phase_name} imported from Jade card export."
    if relative_intensity >= 45.0:
        return f"Strong supporting reflection for {phase_name} imported from Jade card export."
    return f"Supporting reflection for {phase_name} imported from Jade card export."


def looks_like_jade_measurement_export(text: str) -> bool:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        return False

    required_prefixes = ("Filename\t", "ScanningMode\t", "Start\t", "Stop\t", "Step\t")
    prefix_hits = sum(1 for prefix in required_prefixes if any(line.startswith(prefix) for line in lines))
    numeric_pair_hits = sum(1 for line in lines if NUMERIC_PAIR_RE.match(line))
    return prefix_hits >= 4 and numeric_pair_hits >= 10


def parse_jade_measurement_txt(path: Path, wavelength: float) -> Measurement:
    text = path.read_text(encoding="utf-8", errors="ignore")
    if not looks_like_jade_measurement_export(text):
        raise ValueError(f"{path} does not look like a Jade measurement TXT export")

    raw_points: list[tuple[float, float]] = []
    metadata: dict[str, Any] = {"jade_export": True, "jade_export_type": "measurement"}

    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue

        pair_match = NUMERIC_PAIR_RE.match(stripped)
        if pair_match:
            raw_points.append((float(pair_match.group(1)), float(pair_match.group(2))))
            continue

        if "\t" in line:
            parts = [part.strip() for part in line.split("\t")]
            key = parts[0]
            if not key:
                continue
            value = " ".join(part for part in parts[1:] if part)
            metadata[key] = value

    if not raw_points:
        raise ValueError(f"No profile points were found in {path}")

    raw_points.sort(key=lambda item: item[0])
    metadata["line_count"] = len(text.splitlines())
    metadata["numeric_record_count"] = len(raw_points)
    metadata["inferred_kind"] = "profile"
    return Measurement(
        kind="profile",
        wavelength=wavelength,
        raw_points=raw_points,
        metadata=metadata,
    )


def looks_like_jade_card_export(text: str) -> bool:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        return False
    has_pdf_id = any(line.startswith("PDF#") for line in lines[:3])
    has_peak_table = any("2-Theta" in line and "I(f)" in line for line in lines)
    return has_pdf_id and has_peak_table


def parse_jade_card_txt(
    path: Path,
    min_relative_intensity: float = 5.0,
    category: str = "jade card export",
) -> dict[str, Any]:
    text = path.read_text(encoding="utf-8", errors="ignore")
    if not looks_like_jade_card_export(text):
        raise ValueError(f"{path} does not look like a Jade card TXT export")

    lines = text.splitlines()
    nonempty_lines = [line.strip() for line in lines if line.strip()]

    pdf_line = next((line for line in nonempty_lines if line.startswith("PDF#")), "")
    pdf_match = PDF_ID_RE.search(pdf_line)
    pdf_id = pdf_match.group(1).strip() if pdf_match else path.stem

    pdf_index = next(index for index, line in enumerate(nonempty_lines) if line.startswith("PDF#"))
    name = nonempty_lines[pdf_index + 1] if len(nonempty_lines) > pdf_index + 1 else path.stem
    formula = nonempty_lines[pdf_index + 2] if len(nonempty_lines) > pdf_index + 2 else None
    formula = formula or None

    table_index = next(
        index for index, line in enumerate(lines) if "2-Theta" in line and "I(f)" in line
    )

    peaks: list[dict[str, Any]] = []
    for line in lines[table_index + 1 :]:
        stripped = line.strip()
        if not stripped:
            continue
        numbers = NUMBER_RE.findall(stripped)
        if len(numbers) < 3:
            continue

        try:
            two_theta = float(numbers[0])
            relative_intensity = float(numbers[2])
        except ValueError:
            continue
        if relative_intensity < min_relative_intensity:
            continue

        hkl_match = HKL_RE.search(stripped)
        hkl = None
        if hkl_match:
            hkl = " ".join(hkl_match.group(1).split())

        peaks.append(
            {
                "two_theta": round(two_theta, 4),
                "relative_intensity": round(relative_intensity, 2),
                "hkl": hkl,
                "meaning": _meaning_for_intensity(relative_intensity, name),
            }
        )

    if not peaks:
        raise ValueError(f"No card peaks above threshold were found in {path}")

    notes = pdf_line
    return {
        "phase_id": _slugify(f"jade_{pdf_id}_{formula or name}"),
        "name": name,
        "formula": formula,
        "category": category,
        "notes": notes,
        "source_name": "jade-card-export",
        "source_file": str(path),
        "peaks": peaks,
    }


def _iter_text_files(inputs: list[Path]) -> list[Path]:
    files: list[Path] = []
    for input_path in inputs:
        resolved = input_path.resolve()
        if resolved.is_dir():
            files.extend(sorted(resolved.glob("*.txt")))
            files.extend(sorted(resolved.glob("*.TXT")))
        else:
            files.append(resolved)
    unique_files: dict[str, Path] = {}
    for file_path in files:
        unique_files[str(file_path).lower()] = file_path
    return list(unique_files.values())


def build_reference_library_from_jade_cards(
    inputs: list[Path],
    min_relative_intensity: float = 5.0,
    category: str = "jade card export",
) -> tuple[dict[str, Any], list[str]]:
    source_files = _iter_text_files(inputs)
    if not source_files:
        raise ValueError("No Jade TXT files were found.")

    phases_by_id: dict[str, dict[str, Any]] = {}
    skipped: list[str] = []

    for source_file in source_files:
        try:
            phase = parse_jade_card_txt(
                path=source_file,
                min_relative_intensity=min_relative_intensity,
                category=category,
            )
        except Exception as exc:
            skipped.append(f"{source_file}: {exc}")
            continue

        phase_id = phase["phase_id"]
        existing = phases_by_id.get(phase_id)
        if existing is None or len(phase["peaks"]) > len(existing.get("peaks", [])):
            phases_by_id[phase_id] = phase

    library = {
        "metadata": {
            "name": "Jade card export reference library",
            "source_name": "jade-card-export",
            "phase_count": len(phases_by_id),
            "source_file_count": len(source_files),
            "skipped_count": len(skipped),
        },
        "phases": sorted(phases_by_id.values(), key=lambda phase: phase["name"].lower()),
    }
    return library, skipped


def write_reference_library_from_jade_cards(
    inputs: list[Path],
    output_path: Path,
    min_relative_intensity: float = 5.0,
    category: str = "jade card export",
    skipped_log: Path | None = None,
) -> dict[str, Any]:
    library, skipped = build_reference_library_from_jade_cards(
        inputs=inputs,
        min_relative_intensity=min_relative_intensity,
        category=category,
    )
    output_path.write_text(json.dumps(library, indent=2), encoding="utf-8")
    if skipped_log is not None:
        skipped_log.write_text("\n".join(skipped), encoding="utf-8")
    return library
