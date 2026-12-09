from __future__ import annotations

import argparse
import json
from pathlib import Path

from .analysis import run_analysis
from .jade_txt import write_reference_library_from_jade_cards
from .open_reference_formats import (
    build_reference_library_from_amc,
    build_reference_library_from_rruff_dif,
    write_reference_library,
)
from .paths import default_reference_path
from .reporting import format_report


def _parse_csv_elements(value: str | None) -> set[str] | None:
    if not value:
        return None
    items = {part.strip() for part in value.split(",") if part.strip()}
    return items or None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Analyze XRD TXT files with a local reference library.")
    subparsers = parser.add_subparsers(dest="command", required=True)

    analyze_parser = subparsers.add_parser("analyze", help="Analyze a TXT file")
    analyze_parser.add_argument("input_path", type=Path, help="Path to the XRD TXT file")
    analyze_parser.add_argument(
        "--reference",
        type=Path,
        default=default_reference_path(),
        help="Path to a reference JSON file or a folder containing multiple JSON files",
    )
    analyze_parser.add_argument(
        "--kind",
        choices=["auto", "profile", "peak-list"],
        default="auto",
        help="Input file type",
    )
    analyze_parser.add_argument(
        "--wavelength",
        type=float,
        default=1.5406,
        help="Wavelength in angstrom, default is Cu Kalpha",
    )
    analyze_parser.add_argument(
        "--min-relative-intensity",
        type=float,
        default=5.0,
        help="Ignore peaks below this relative intensity percentage",
    )
    analyze_parser.add_argument(
        "--min-separation",
        type=float,
        default=0.25,
        help="Minimum separation between detected peaks in degrees",
    )
    analyze_parser.add_argument(
        "--tolerance",
        type=float,
        default=0.25,
        help="Matching tolerance in degrees 2theta",
    )
    analyze_parser.add_argument(
        "--top-phases",
        type=int,
        default=3,
        help="Number of candidate phases to report",
    )
    analyze_parser.add_argument(
        "--min-prominence",
        type=float,
        default=3.0,
        help="Minimum local prominence percentage for profile peak detection",
    )
    analyze_parser.add_argument(
        "--max-peaks",
        type=int,
        default=30,
        help="Maximum number of strong separated peaks used for matching",
    )
    analyze_parser.add_argument(
        "--scope",
        choices=["all", "battery_curated"],
        default="all",
        help="Reference library scope when pointing to a folder",
    )
    analyze_parser.add_argument(
        "--require-elements",
        type=str,
        default=None,
        help="Comma-separated elements that candidate phases must contain (e.g. Na,Cr,O)",
    )
    analyze_parser.add_argument(
        "--allow-elements",
        type=str,
        default=None,
        help="Comma-separated allowed element whitelist (e.g. Li,Ni,Co,Mn,O)",
    )
    analyze_parser.add_argument(
        "--exclude-elements",
        type=str,
        default=None,
        help="Comma-separated elements to exclude",
    )
    analyze_parser.add_argument(
        "--no-bg-subtract",
        action="store_true",
        help="Disable morphological background subtraction for profile peak detection",
    )
    analyze_parser.add_argument(
        "--json-out",
        type=Path,
        help="Optional path to write the analysis result as JSON",
    )

    jade_parser = subparsers.add_parser(
        "build-jade-reference",
        help="Build a reference JSON from one or more Jade card TXT exports",
    )
    jade_parser.add_argument("inputs", nargs="+", type=Path, help="Jade card TXT files or folders containing them")
    jade_parser.add_argument("--output", type=Path, required=True, help="Output JSON file path")
    jade_parser.add_argument("--min-relative-intensity", type=float, default=5.0)
    jade_parser.add_argument("--category", default="jade card export")
    jade_parser.add_argument("--skipped-log", type=Path)

    rruff_parser = subparsers.add_parser(
        "build-rruff-reference",
        help="Build a reference JSON from one or more RRUFF DIF files, folders, or ZIP archives",
    )
    rruff_parser.add_argument("inputs", nargs="+", type=Path)
    rruff_parser.add_argument("--output", type=Path, required=True)
    rruff_parser.add_argument("--min-relative-intensity", type=float, default=5.0)
    rruff_parser.add_argument("--category", default="rruff dif")
    rruff_parser.add_argument("--skipped-log", type=Path)

    amc_parser = subparsers.add_parser(
        "build-amc-reference",
        help="Build a reference JSON from one or more AMCSD AMC files, folders, or ZIP archives",
    )
    amc_parser.add_argument("inputs", nargs="+", type=Path)
    amc_parser.add_argument("--output", type=Path, required=True)
    amc_parser.add_argument("--wavelength", default="CuKa")
    amc_parser.add_argument("--min-relative-intensity", type=float, default=5.0)
    amc_parser.add_argument("--two-theta-min", type=float, default=5.0)
    amc_parser.add_argument("--two-theta-max", type=float, default=90.0)
    amc_parser.add_argument("--category", default="amcsd amc")
    amc_parser.add_argument("--max-files", type=int)
    amc_parser.add_argument("--skipped-log", type=Path)

    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    if args.command == "analyze":
        report = run_analysis(
            input_path=args.input_path,
            reference_path=args.reference,
            input_kind=args.kind,
            wavelength=args.wavelength,
            min_relative_intensity=args.min_relative_intensity,
            min_separation=args.min_separation,
            tolerance=args.tolerance,
            top_phase_count=args.top_phases,
            min_prominence=args.min_prominence,
            max_peak_count=args.max_peaks,
            library_scope=args.scope,
            required_elements=_parse_csv_elements(args.require_elements),
            allowed_elements=_parse_csv_elements(args.allow_elements),
            excluded_elements=_parse_csv_elements(args.exclude_elements),
            subtract_background=not args.no_bg_subtract,
        )
        print(format_report(report))

        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(
                json.dumps(report.to_dict(), indent=2),
                encoding="utf-8",
            )
            print("")
            print(f"JSON report written to {args.json_out.resolve()}")

        return 0

    if args.command == "build-jade-reference":
        args.output.parent.mkdir(parents=True, exist_ok=True)
        if args.skipped_log:
            args.skipped_log.parent.mkdir(parents=True, exist_ok=True)
        library = write_reference_library_from_jade_cards(
            inputs=args.inputs,
            output_path=args.output,
            min_relative_intensity=args.min_relative_intensity,
            category=args.category,
            skipped_log=args.skipped_log,
        )
        print(f"Wrote {len(library['phases'])} phases to {args.output.resolve()}")
        return 0

    if args.command == "build-rruff-reference":
        args.output.parent.mkdir(parents=True, exist_ok=True)
        if args.skipped_log:
            args.skipped_log.parent.mkdir(parents=True, exist_ok=True)
        library, skipped = build_reference_library_from_rruff_dif(
            inputs=args.inputs,
            min_relative_intensity=args.min_relative_intensity,
            category=args.category,
        )
        write_reference_library(
            library=library,
            output_path=args.output,
            skipped=skipped,
            skipped_log=args.skipped_log,
        )
        print(f"Wrote {len(library['phases'])} phases to {args.output.resolve()}")
        return 0

    if args.command == "build-amc-reference":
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
        return 0

    parser.error(f"Unsupported command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
