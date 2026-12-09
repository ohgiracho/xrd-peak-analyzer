from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


def normalize_name(value: str | None) -> str:
    return (value or "").strip().lower()


def strongest_peak_positions(phase: dict[str, Any], limit: int = 5) -> tuple[float, ...]:
    peaks = sorted(
        phase.get("peaks", []),
        key=lambda peak: peak.get("relative_intensity", 0.0),
        reverse=True,
    )
    positions = [round(float(peak["two_theta"]), 2) for peak in peaks[:limit]]
    return tuple(sorted(positions))


def phase_fingerprint(phase: dict[str, Any]) -> tuple[str, tuple[float, ...]]:
    formula = normalize_name(phase.get("formula"))
    return formula, strongest_peak_positions(phase)


def choose_better_phase(current: dict[str, Any], candidate: dict[str, Any]) -> dict[str, Any]:
    current_peak_count = len(current.get("peaks", []))
    candidate_peak_count = len(candidate.get("peaks", []))
    if candidate_peak_count > current_peak_count:
        return candidate
    return current


def iter_reference_files(inputs: list[Path]) -> list[Path]:
    files: list[Path] = []
    for input_path in inputs:
        resolved = input_path.resolve()
        if resolved.is_dir():
            files.extend(sorted(resolved.glob("*.json")))
        else:
            files.append(resolved)
    return files


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Merge multiple JSON reference libraries into one deduplicated library."
    )
    parser.add_argument("inputs", nargs="+", type=Path, help="JSON files or folders")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("merged_reference_library.json"),
        help="Output JSON path",
    )
    args = parser.parse_args()

    source_files = iter_reference_files(args.inputs)
    if not source_files:
        raise SystemExit("No JSON reference files were found.")

    by_phase_id: dict[str, dict[str, Any]] = {}
    by_fingerprint: dict[tuple[str, tuple[float, ...]], str] = {}

    for source_file in source_files:
        data = json.loads(source_file.read_text(encoding="utf-8"))
        for phase in data.get("phases", []):
            phase = dict(phase)
            phase.setdefault("merged_from", []).append(source_file.name)

            phase_id = phase["phase_id"]
            if phase_id in by_phase_id:
                by_phase_id[phase_id] = choose_better_phase(by_phase_id[phase_id], phase)
                continue

            fingerprint = phase_fingerprint(phase)
            existing_phase_id = by_fingerprint.get(fingerprint)
            if existing_phase_id:
                better = choose_better_phase(by_phase_id[existing_phase_id], phase)
                by_phase_id[existing_phase_id] = better
                continue

            by_phase_id[phase_id] = phase
            by_fingerprint[fingerprint] = phase_id

    merged = {
        "metadata": {
            "name": "Merged reference library",
            "source_file_count": len(source_files),
            "phase_count": len(by_phase_id),
            "source_files": [str(path) for path in source_files],
        },
        "phases": sorted(by_phase_id.values(), key=lambda phase: normalize_name(phase.get("name"))),
    }
    args.output.write_text(json.dumps(merged, indent=2), encoding="utf-8")

    print(f"Merged {len(source_files)} files")
    print(f"Wrote {len(merged['phases'])} unique phases to {args.output.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
