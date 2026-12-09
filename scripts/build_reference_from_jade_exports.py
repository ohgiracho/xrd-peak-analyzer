from __future__ import annotations

import argparse
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.jade_txt import write_reference_library_from_jade_cards


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build a reference JSON from one or more Jade card TXT exports."
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help="Jade card TXT files or folders containing them",
    )
    parser.add_argument(
        "--output",
        type=Path,
        required=True,
        help="Output JSON path",
    )
    parser.add_argument(
        "--min-relative-intensity",
        type=float,
        default=5.0,
        help="Only keep peaks above this relative intensity",
    )
    parser.add_argument(
        "--category",
        default="jade card export",
        help="Category label to apply to imported phases",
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

    library = write_reference_library_from_jade_cards(
        inputs=args.inputs,
        output_path=args.output,
        min_relative_intensity=args.min_relative_intensity,
        category=args.category,
        skipped_log=args.skipped_log,
    )
    print(f"Wrote {len(library['phases'])} phases to {args.output.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
