from __future__ import annotations

import argparse
import json
from pathlib import Path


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
        description="Print summary statistics for JSON reference libraries."
    )
    parser.add_argument("inputs", nargs="+", type=Path, help="JSON files or folders")
    args = parser.parse_args()

    source_files = iter_reference_files(args.inputs)
    if not source_files:
        raise SystemExit("No JSON reference files were found.")

    unique_phase_ids: dict[str, tuple[str, str]] = {}
    category_counts: dict[str, int] = {}

    print("Reference library summary")
    print("")
    for source_file in source_files:
        data = json.loads(source_file.read_text(encoding="utf-8"))
        phases = data.get("phases", [])
        peak_count = sum(len(phase.get("peaks", [])) for phase in phases)
        print(f"{source_file.name}: phases={len(phases)}, peaks={peak_count}")

        for phase in phases:
            unique_phase_ids[phase["phase_id"]] = (phase.get("name", ""), source_file.name)
            category = phase.get("category") or "uncategorized"
            category_counts[category] = category_counts.get(category, 0) + 1

    print("")
    print(f"Total files: {len(source_files)}")
    print(f"Unique phase IDs: {len(unique_phase_ids)}")
    print("Category counts:")
    for category, count in sorted(category_counts.items(), key=lambda item: item[0].lower()):
        print(f"- {category}: {count}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
