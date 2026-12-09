from __future__ import annotations

import argparse
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.open_reference_formats import (
    build_reference_library_from_amc,
    write_reference_library,
)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build a reference JSON from one or more AMCSD AMC files, folders, or ZIP archives."
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help="AMC files, folders containing AMC files, or ZIP archives",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output JSON path",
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
        "--category",
        default="amcsd amc",
        help="Category label to apply to imported phases",
    )
    parser.add_argument(
        "--max-files",
        type=int,
        help="Optional cap on the number of successfully converted phases",
    )
    parser.add_argument(
        "--skipped-log",
        type=Path,
        help="Optional path to save skipped-file reasons",
    )
    args = parser.parse_args()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.skipped_log:
        args.skipped_log.parent.mkdir(parents=True, exist_ok=True)

    library, skipped = build_reference_library_from_amc(
        inputs=args.inputs,
        wavelength=args.wavelength,
        min_relative_intensity=args.min_relative_intensity,
        two_theta_min=args.two_theta_min,
        two_theta_max=args.two_theta_max,
        category=args.category,
        max_files=args.max_files,
    )
    write_reference_library(
        library=library,
        output_path=args.output,
        skipped=skipped,
        skipped_log=args.skipped_log,
    )
    print(f"Wrote {len(library['phases'])} phases to {args.output.resolve()}")
    print(f"Skipped {len(skipped)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
