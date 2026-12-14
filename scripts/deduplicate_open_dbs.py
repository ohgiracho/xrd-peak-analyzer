"""Polymorph-safe de-duplication of the open reference databases (COD / AMCSD / RRUFF).

Priority (a lower-priority entry is dropped when a higher-priority source already holds it):

    curated JSON files (read-only)  >  mp_inorganic.json.gz (read-only)
        >  cod_inorganic.json.gz  >  amcsd_amc.json.gz  >  rruff_dif.json.gz

Keys (both include the top-4 strongest reflections quantised to 0.20 deg, so polymorphs such as anatase
(25.3 deg #1) vs rutile (27.4 deg #1), cubic vs tetragonal LLZO, or hydrate vs anhydrous never collide):

* cross-DB key  - only when ``formula`` is non-empty AND the entry has >= 3 peaks:
                  ``(norm_formula, top4_q020)``
* intra-file key - catches near-identical RRUFF / COD repeats inside one file:
                  ``(norm_formula_or_name, norm_name, top4_q020)``

Within an intra-file duplicate group the richest entry is kept (most peaks, longest notes, smallest
phase_id). Protected entries (``--protect`` ids plus every phase_id literally referenced in ``tests/``)
are never dropped. Entries with < 3 peaks are only dropped as an exact intra-file
``(name, formula, top2)`` repeat.

Usage:
    python scripts/deduplicate_open_dbs.py --dry-run      # default; report only
    python scripts/deduplicate_open_dbs.py --apply        # rewrite the .json.gz files in place
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_DIR = PROJECT_ROOT / "data"
TESTS_DIR = PROJECT_ROOT / "tests"

QUANT_STEP_DEG = 0.20
TOP_N = 4
MIN_PEAKS_FOR_KEY = 3

READ_ONLY_OPEN_FILES = ("reference_library.mp_inorganic.json.gz",)
DEDUP_FILES = (
    "reference_library.cod_inorganic.json.gz",
    "reference_library.amcsd_amc.json.gz",
    "reference_library.rruff_dif.json.gz",
)
DEFAULT_PROTECTED_IDS: frozenset[str] = frozenset()

Phase = dict[str, Any]

_HYDRATE_SPLIT_RE = re.compile(r"[·•*]")
_LEADING_COEF_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(?=[A-Z(\[{])")
_FORMULA_TOKEN_RE = re.compile(r"\s*(?:([A-Z][a-z]?)|([(\[{])|([)\]}]))\s*(\d+(?:\.\d+)?)?")


# ----------------------------------------------------------------------------- pure helpers
def _parse_composition_part(text: str) -> dict[str, float] | None:
    stack: list[dict[str, float]] = [{}]
    pos = 0
    text = text.strip()
    while pos < len(text):
        m = _FORMULA_TOKEN_RE.match(text, pos)
        if not m or m.end() == pos:
            return None
        element, opener, closer, count_txt = m.groups()
        count = float(count_txt) if count_txt else 1.0
        if element:
            stack[-1][element] = stack[-1].get(element, 0.0) + count
        elif opener:
            if count_txt:  # a number directly after "(" is malformed
                return None
            stack.append({})
        elif closer:
            if len(stack) == 1:
                return None
            inner = stack.pop()
            for el, n in inner.items():
                stack[-1][el] = stack[-1].get(el, 0.0) + n * count
        pos = m.end()
    if len(stack) != 1 or not stack[0]:
        return None
    return stack[0]


def parse_composition(formula: str | None) -> dict[str, float] | None:
    """Element -> amount, expanding brackets and hydrate parts (``LiOH·H2O``, ``CuSO4*5H2O``)."""
    if not formula or not formula.strip():
        return None
    total: dict[str, float] = {}
    for part in _HYDRATE_SPLIT_RE.split(formula):
        if not part.strip():
            continue
        multiplier = 1.0
        coef = _LEADING_COEF_RE.match(part)
        if coef:
            multiplier = float(coef.group(1))
            part = part[coef.end():]
        comp = _parse_composition_part(part)
        if comp is None:
            return None
        for el, n in comp.items():
            total[el] = total.get(el, 0.0) + n * multiplier
    total = {el: n for el, n in total.items() if n > 0}
    return total or None


def normalize_formula(formula: str | None) -> str:
    """Order- and Z-independent composition key (fractional, 4 d.p.); '' for empty formulas.

    ``SiO2`` == ``O2 Si`` == ``Si2O4`` but ``LiOH`` != ``LiOH·H2O`` and ``Fe2O3`` != ``Fe3O4``.
    Unparseable formulas fall back to the whitespace-stripped text.
    """
    if not formula or not formula.strip():
        return ""
    comp = parse_composition(formula)
    if comp is None:
        return re.sub(r"\s+", "", formula)
    tot = sum(comp.values())
    return ";".join(f"{el}:{comp[el] / tot:.4f}" for el in sorted(comp))


def normalize_name(name: str | None) -> str:
    return re.sub(r"[^0-9a-z]+", "", (name or "").lower())


def _peak_rows(phase: Phase) -> list[tuple[float, float]]:
    rows = []
    for peak in phase.get("peaks") or []:
        try:
            rows.append((float(peak["two_theta"]), float(peak.get("relative_intensity", 0.0))))
        except (KeyError, TypeError, ValueError):
            continue
    return rows


def _quantize(two_theta: float, step: float = QUANT_STEP_DEG) -> int:
    return int(math.floor(two_theta / step + 0.5))


def top_peaks_key(phase: Phase, n: int = TOP_N, step: float = QUANT_STEP_DEG) -> tuple[int, ...]:
    """Quantised positions of the ``n`` strongest reflections (sorted by position)."""
    rows = sorted(_peak_rows(phase), key=lambda r: (-r[1], r[0]))[:n]
    return tuple(sorted(_quantize(tt, step) for tt, _ in rows))


def cross_db_key(phase: Phase) -> tuple[str, tuple[int, ...]] | None:
    formula = (phase.get("formula") or "").strip()
    if not formula or len(_peak_rows(phase)) < MIN_PEAKS_FOR_KEY:
        return None
    return normalize_formula(formula), top_peaks_key(phase)


def intra_file_key(phase: Phase) -> tuple[Any, ...]:
    peaks = _peak_rows(phase)
    name = normalize_name(phase.get("name"))
    if len(peaks) < MIN_PEAKS_FOR_KEY:
        # Sparse cards only collapse on an exact (name, formula, top2) repeat.
        top2 = tuple(sorted(round(tt, 4) for tt, _ in sorted(peaks, key=lambda r: (-r[1], r[0]))[:2]))
        return ("sparse", (phase.get("name") or "").strip(), (phase.get("formula") or "").strip(), top2)
    formula_or_name = normalize_formula(phase.get("formula")) or name
    return ("full", formula_or_name, name, top_peaks_key(phase))


def richness(phase: Phase) -> tuple[int, int, str]:
    """Sort key: richest first (more peaks, longer notes, then smaller phase_id)."""
    return (-len(phase.get("peaks") or []), -len(phase.get("notes") or ""), str(phase.get("phase_id", "")))


@dataclass
class CleanResult:
    kept: list[Phase]
    dropped: list[dict[str, str]] = field(default_factory=list)

    @property
    def dropped_intra(self) -> int:
        return sum(1 for d in self.dropped if d["reason"] == "intra-file")

    @property
    def dropped_cross(self) -> int:
        return sum(1 for d in self.dropped if d["reason"] == "cross-db")


def clean_file_entries(
    phases: list[Phase],
    higher_priority_keys: Iterable[tuple[str, tuple[int, ...]]] = (),
    protected_ids: Iterable[str] = (),
) -> CleanResult:
    """De-duplicate one file's phases. Pure: inputs are not mutated; original order is preserved."""
    higher = set(higher_priority_keys)
    protected = set(protected_ids)

    groups: dict[tuple[Any, ...], list[int]] = {}
    for index, phase in enumerate(phases):
        groups.setdefault(intra_file_key(phase), []).append(index)

    drop: dict[int, dict[str, str]] = {}
    for members in groups.values():
        if len(members) < 2:
            continue
        winner = min(members, key=lambda i: richness(phases[i]))
        for i in members:
            if i != winner and phases[i].get("phase_id") not in protected:
                drop[i] = {"phase_id": str(phases[i].get("phase_id")), "reason": "intra-file",
                           "kept_by": str(phases[winner].get("phase_id"))}

    for index, phase in enumerate(phases):
        if index in drop or phase.get("phase_id") in protected:
            continue
        key = cross_db_key(phase)
        if key is not None and key in higher:
            drop[index] = {"phase_id": str(phase.get("phase_id")), "reason": "cross-db", "kept_by": "higher-priority"}

    kept = [phase for i, phase in enumerate(phases) if i not in drop]
    return CleanResult(kept=kept, dropped=[drop[i] for i in sorted(drop)])


def collect_cross_keys(phases: Iterable[Phase]) -> set[tuple[str, tuple[int, ...]]]:
    keys = set()
    for phase in phases:
        key = cross_db_key(phase)
        if key is not None:
            keys.add(key)
    return keys


# ----------------------------------------------------------------------------- I/O
def load_library(path: Path) -> dict[str, Any]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return json.load(fh)
    return json.loads(path.read_text(encoding="utf-8"))


def write_library_gz(path: Path, data: dict[str, Any]) -> None:
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=9, mtime=0) as gz:
            gz.write(payload)
    os.replace(tmp, path)


def protected_ids_from_tests(tests_dir: Path = TESTS_DIR) -> set[str]:
    ids: set[str] = set()
    if not tests_dir.is_dir():
        return ids
    for py in tests_dir.glob("*.py"):
        ids.update(re.findall(r"[\"']([A-Za-z0-9_.:\-]{3,})[\"']", py.read_text(encoding="utf-8", errors="ignore")))
    return ids


def curated_paths(data_dir: Path) -> list[Path]:
    sys.path.insert(0, str(PROJECT_ROOT))
    from xrd_analyzer.reference_db import CURATED_LIBRARY_FILENAMES

    return [data_dir / name for name in CURATED_LIBRARY_FILENAMES if (data_dir / name).exists()]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="report only (default)")
    mode.add_argument("--apply", action="store_true", help="rewrite the de-duplicated .json.gz files")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--protect", action="append", default=[], help="phase_id to never drop (repeatable)")
    parser.add_argument("--show", type=int, default=0, help="print the first N dropped entries per file")
    args = parser.parse_args(argv)
    data_dir: Path = args.data_dir

    protected = set(DEFAULT_PROTECTED_IDS) | set(args.protect) | protected_ids_from_tests()

    higher: set[tuple[str, tuple[int, ...]]] = set()
    curated_count = 0
    for path in curated_paths(data_dir):
        phases = load_library(path).get("phases", [])
        curated_count += len(phases)
        higher |= collect_cross_keys(phases)
    print(f"[ref] curated: {curated_count} phases (read-only), {len(higher)} cross keys")

    for name in READ_ONLY_OPEN_FILES:
        path = data_dir / name
        if not path.exists():
            print(f"[ref] {name}: missing, skipped")
            continue
        phases = load_library(path).get("phases", [])
        higher |= collect_cross_keys(phases)
        print(f"[ref] {name}: {len(phases)} phases (read-only)")

    total_before = total_after = 0
    for name in DEDUP_FILES:
        path = data_dir / name
        if not path.exists():
            print(f"[skip] {name}: missing")
            continue
        size_before = path.stat().st_size
        data = load_library(path)
        phases = data.get("phases", [])
        result = clean_file_entries(phases, higher, protected)
        higher |= collect_cross_keys(result.kept)
        total_before += len(phases)
        total_after += len(result.kept)
        line = (f"{name}: {len(phases)} -> {len(result.kept)} phases "
                f"(-{result.dropped_intra} intra, -{result.dropped_cross} cross), {size_before / 1024:.0f} KB")
        if args.apply and result.dropped:
            data["phases"] = result.kept
            meta = data.get("metadata")
            if not isinstance(meta, dict):
                meta = data["metadata"] = {}
            meta["phase_count"] = len(result.kept)
            write_library_gz(path, data)
            line += f" -> {path.stat().st_size / 1024:.0f} KB (written)"
        elif args.apply:
            line += " (unchanged)"
        else:
            line += " (dry-run)"
        print(line)
        for item in result.dropped[: max(0, args.show)]:
            print(f"    drop {item['phase_id']} [{item['reason']}] kept_by={item['kept_by']}")

    print(f"total open phases: {total_before} -> {total_after} ({total_before - total_after} removed)"
          + ("" if args.apply else "; re-run with --apply to write"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
