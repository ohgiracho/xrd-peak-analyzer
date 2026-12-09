from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
from typing import Any


def hkl_to_text(hkl_value: object) -> str:
    if isinstance(hkl_value, (list, tuple)):
        return " ".join(str(part) for part in hkl_value)
    return str(hkl_value)


def slugify(value: str) -> str:
    cleaned = re.sub(r"[^a-zA-Z0-9]+", "_", value.strip().lower())
    return cleaned.strip("_") or "phase"


def load_overrides(path: Path | None) -> dict[str, dict[str, Any]]:
    if path is None:
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def iter_cif_paths(cif_root: Path, recursive: bool) -> list[Path]:
    pattern = "**/*.cif" if recursive else "*.cif"
    return sorted(cif_root.glob(pattern))


def build_library_from_cifs(
    cif_paths: list[Path],
    cif_root: Path,
    wavelength: str,
    min_relative_intensity: float,
    two_theta_min: float,
    two_theta_max: float,
    source_name: str,
    overrides: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], list[str]]:
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.core import Structure
    except ImportError as exc:
        raise SystemExit(
            "pymatgen is required for CIF conversion. Install it with "
            "`pip install -r requirements-optional.txt`."
        ) from exc

    calculator = XRDCalculator(wavelength=wavelength)
    merged_phases: dict[str, dict[str, Any]] = {}
    skipped: list[str] = []

    for cif_path in cif_paths:
        try:
            structure = Structure.from_file(cif_path)
            pattern = calculator.get_pattern(
                structure,
                two_theta_range=(two_theta_min, two_theta_max),
            )
        except Exception as exc:
            skipped.append(f"{cif_path}: {exc}")
            continue

        peaks: list[dict[str, Any]] = []
        for two_theta, intensity, hkl_group in zip(pattern.x, pattern.y, pattern.hkls):
            if intensity < min_relative_intensity:
                continue

            hkl_text = None
            if hkl_group:
                first_entry = hkl_group[0]
                if isinstance(first_entry, dict) and "hkl" in first_entry:
                    hkl_text = hkl_to_text(first_entry["hkl"])
                else:
                    hkl_text = hkl_to_text(first_entry)

            peaks.append(
                {
                    "two_theta": round(float(two_theta), 4),
                    "relative_intensity": round(float(intensity), 2),
                    "hkl": hkl_text,
                    "meaning": None,
                }
            )

        if not peaks:
            skipped.append(f"{cif_path}: no peaks above threshold")
            continue

        relative_key = cif_path.relative_to(cif_root).as_posix()
        stem_key = cif_path.stem
        override = (
            overrides.get(relative_key)
            or overrides.get(stem_key)
            or overrides.get(stem_key.lower())
            or {}
        )

        reduced_formula = structure.composition.reduced_formula
        phase_id = override.get("phase_id") or slugify(f"{source_name}_{relative_key}")
        phase = {
            "phase_id": phase_id,
            "name": override.get("name") or cif_path.stem,
            "formula": override.get("formula") or reduced_formula,
            "category": override.get("category") or "generated-from-cif",
            "notes": override.get("notes") or f"Generated from {relative_key}",
            "source_name": source_name,
            "source_file": relative_key,
            "peaks": peaks,
        }

        existing = merged_phases.get(phase_id)
        if existing is None or len(peaks) > len(existing.get("peaks", [])):
            merged_phases[phase_id] = phase

    library = {
        "metadata": {
            "name": f"{source_name} reference library",
            "wavelength": wavelength,
            "source_name": source_name,
            "source_root": str(cif_root),
            "source_count": len(merged_phases),
            "skipped_count": len(skipped),
        },
        "phases": sorted(merged_phases.values(), key=lambda phase: phase["name"].lower()),
    }
    return library, skipped


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build an XRD reference library JSON file from one or more CIF files."
    )
    parser.add_argument("cif_dir", type=Path, help="Directory containing CIF files")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("generated_reference_library.json"),
        help="Path to the output JSON file",
    )
    parser.add_argument(
        "--wavelength",
        default="CuKa",
        help="Wavelength understood by pymatgen XRDCalculator, for example CuKa",
    )
    parser.add_argument(
        "--min-relative-intensity",
        type=float,
        default=5.0,
        help="Only keep peaks above this relative intensity",
    )
    parser.add_argument("--two-theta-min", type=float, default=5.0)
    parser.add_argument("--two-theta-max", type=float, default=90.0)
    parser.add_argument(
        "--recursive",
        action="store_true",
        help="Search CIF files recursively under the given directory",
    )
    parser.add_argument(
        "--max-files",
        type=int,
        help="Optional limit on the number of CIF files to convert",
    )
    parser.add_argument(
        "--source-name",
        default="bulk-cif-import",
        help="Short source label such as cod, amcsd, or mp",
    )
    parser.add_argument(
        "--overrides",
        type=Path,
        help="Optional JSON file that overrides phase_id, name, formula, category, or notes by CIF stem or relative path",
    )
    parser.add_argument(
        "--skipped-log",
        type=Path,
        help="Optional path to save skipped-file reasons",
    )
    args = parser.parse_args()

    cif_root = args.cif_dir.resolve()
    cif_paths = iter_cif_paths(cif_root=cif_root, recursive=args.recursive)
    if not cif_paths:
        raise SystemExit(f"No CIF files found in {cif_root}")
    if args.max_files:
        cif_paths = cif_paths[: args.max_files]

    overrides = load_overrides(args.overrides.resolve() if args.overrides else None)
    library, skipped = build_library_from_cifs(
        cif_paths=cif_paths,
        cif_root=cif_root,
        wavelength=args.wavelength,
        min_relative_intensity=args.min_relative_intensity,
        two_theta_min=args.two_theta_min,
        two_theta_max=args.two_theta_max,
        source_name=args.source_name,
        overrides=overrides,
    )

    args.output.write_text(json.dumps(library, indent=2), encoding="utf-8")
    if args.skipped_log:
        args.skipped_log.write_text("\n".join(skipped), encoding="utf-8")

    print(f"Wrote {len(library['phases'])} phases to {args.output.resolve()}")
    print(f"Processed {len(cif_paths)} CIF files")
    print(f"Skipped {len(skipped)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
