from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import gzip
import json
import os
from pathlib import Path
import re
import sys
import time
from typing import Any
import warnings

import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.reference_db import CURATED_LIBRARY_FILENAMES

DATA_DIR = PROJECT_ROOT / "data"
COD_CACHE_DIR = PROJECT_ROOT / "downloaded_cifs" / "cod"
QUERY_CACHE_DIR = COD_CACHE_DIR / "queries"
CIF_CACHE_DIR = COD_CACHE_DIR / "cifs"
MP_OUTPUT_PATH = DATA_DIR / "reference_library.mp_inorganic.json.gz"
OUTPUT_PATH = DATA_DIR / "reference_library.cod_inorganic.json.gz"

# Official Universidad de Granada COD mirror (fast & supports REST result JSON + direct .cif downloads).
COD_RESULT_URL = "http://qiserver.ugr.es/cod/result"
COD_CIF_URL_TEMPLATE = "http://qiserver.ugr.es/cod/{cod_id}.cif"

MAX_CIFS_TO_BUILD = 3200
MIN_REL_INTENSITY = 5.0
MAX_PEAKS = 20
MAX_SITES = 240

_FORMULA_EL_NUM_RE = re.compile(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)")
_XRD_CALC = None


# Curated queries targeting experimental inorganic hydrates, lab precursors, and battery/catalyst
# phases often absent from anhydrous DFT ICSD subsets.
HYDRATE_CATIONS = (
    "Na", "Li", "K", "Cr", "Ni", "Co", "Mn", "Fe", "Mo", "Ru",
    "Cu", "Zn", "Al", "Mg", "Ca", "V", "W", "Ti", "Sn", "Bi", "Zr",
)
INORG_COMPLEMENT_SYSTEMS: tuple[dict[str, Any], ...] = (
    # Hydrated & anhydrous dichromates / chromates (e.g. Na2Cr2O7*2H2O)
    {"el1": "Na", "el2": "Cr", "el3": "O", "strictmax": 4},
    {"el1": "K", "el2": "Cr", "el3": "O", "strictmax": 4},
    {"el1": "Li", "el2": "Cr", "el3": "O", "strictmax": 4},
    # Carbonates, oxalates, hydroxides for Li / Na / Ni / Co / Mn / Fe
    {"el1": "Li", "el2": "C", "el3": "O", "strictmax": 4},
    {"el1": "Na", "el2": "C", "el3": "O", "strictmax": 4},
    {"el1": "Ni", "el2": "C", "el3": "O", "strictmax": 4},
    {"el1": "Co", "el2": "C", "el3": "O", "strictmax": 4},
    # Sulfates / nitrates / chlorides / phosphates / molybdates (common lab precursors)
    {"el1": "Ni", "el2": "N", "el3": "O", "el4": "H", "strictmax": 4},
    {"el1": "Co", "el2": "N", "el3": "O", "el4": "H", "strictmax": 4},
    {"el1": "Ni", "el2": "S", "el3": "O", "el4": "H", "strictmax": 4},
    {"el1": "Co", "el2": "S", "el3": "O", "el4": "H", "strictmax": 4},
    {"el1": "Mo", "el2": "O", "el3": "H", "strictmax": 4},
    {"el1": "Ru", "el2": "O", "strictmax": 3},
    {"el1": "Ru", "el2": "Cl", "strictmax": 4},
    {"el1": "Ru", "el2": "S", "strictmax": 4},
    {"el1": "Ru", "el2": "Se", "strictmax": 4},
    # Battery solid electrolytes & layered/chalcogenide phases
    {"el1": "Li", "el2": "P", "el3": "S", "strictmax": 4},
    {"el1": "Na", "el2": "P", "el3": "S", "strictmax": 4},
    {"el1": "Li", "el2": "La", "el3": "Zr", "el4": "O", "strictmax": 4},
    {"el1": "Mo", "el2": "S", "strictmax": 3},
    {"el1": "Mo", "el2": "Se", "strictmax": 3},
    {"el1": "Ni", "el2": "S", "strictmax": 3},
    {"el1": "Ni", "el2": "Se", "strictmax": 3},
    {"el1": "Na", "el2": "V", "el3": "P", "el4": "O", "strictmax": 5},
    {"el1": "Li", "el2": "Fe", "el3": "P", "el4": "O", "strictmax": 4},
)


def _normalize_cod_formula(raw: str | None) -> str:
    text = (raw or "").strip()
    if text.startswith("-") and text.endswith("-"):
        text = text[1:-1].strip()
    return re.sub(r"\s+", "", text)


def _canonical_comp_tokens(formula: str) -> str:
    """Order-independent canonical formula key for coarse duplicate detection."""
    parts: list[tuple[str, float]] = []
    for sym, num in _FORMULA_EL_NUM_RE.findall(formula):
        if sym in {"D", "T"}:
            sym = "H"
        parts.append((sym, float(num) if num else 1.0))
    if not parts:
        return formula
    agg: dict[str, float] = {}
    for sym, cnt in parts:
        agg[sym] = agg.get(sym, 0.0) + cnt
    # Reduce ratios by smallest nonzero integer count when clean, else keep sorted symbols+rounded ratio
    min_cnt = min(agg.values())
    if min_cnt > 0:
        scaled = [(sym, round(cnt / min_cnt, 2)) for sym, cnt in sorted(agg.items())]
        return "".join(f"{sym}{val:g}" for sym, val in scaled)
    return "".join(sorted(agg))


def _is_likely_inorganic(formula_clean: str) -> bool:
    if not formula_clean:
        return False
    counts: dict[str, float] = {}
    for sym, num in _FORMULA_EL_NUM_RE.findall(formula_clean):
        counts[sym] = counts.get(sym, 0.0) + (float(num) if num else 1.0)
    if not counts:
        return False
    c_cnt = counts.get("C", 0.0)
    h_cnt = counts.get("H", 0.0)
    # Allow pure carbon, carbides, carbonates, simple oxalates/formates; reject organics.
    if c_cnt >= 3 and h_cnt >= 4:
        return False
    if "C" in counts and h_cnt >= 6 and c_cnt >= 2:
        return False
    return True


def _load_existing_formulas() -> set[str]:
    """Load canonical formula tokens already covered by MP & curated libraries."""
    covered: set[str] = set()
    files: list[Path] = []
    if MP_OUTPUT_PATH.exists():
        files.append(MP_OUTPUT_PATH)
    for fname in CURATED_LIBRARY_FILENAMES:
        p = DATA_DIR / fname
        if p.exists():
            files.append(p)
    for path in files:
        if path.suffix == ".gz":
            with gzip.open(path, "rt", encoding="utf-8") as fh:
                data = json.load(fh)
        else:
            data = json.loads(path.read_text(encoding="utf-8"))
        for ph in data.get("phases", []):
            formula = _normalize_cod_formula(ph.get("formula"))
            if formula:
                covered.add(_canonical_comp_tokens(formula))
    return covered


def _fetch_cod_query(label: str, params: dict[str, Any], retries: int = 3) -> list[dict[str, Any]]:
    cache_path = QUERY_CACHE_DIR / f"{label}.json.gz"
    if cache_path.exists():
        with gzip.open(cache_path, "rt", encoding="utf-8") as fh:
            return json.load(fh)

    query_params = {**params, "format": "json"}
    for attempt in range(retries):
        try:
            resp = requests.get(COD_RESULT_URL, params=query_params, timeout=40)
            if resp.status_code >= 500 or resp.status_code == 429:
                time.sleep(2.0 * (attempt + 1))
                continue
            resp.raise_for_status()
            rows = resp.json() if resp.text.strip() else []
            if not isinstance(rows, list):
                rows = []
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(cache_path, "wt", encoding="utf-8", compresslevel=5) as fh:
                json.dump(rows, fh, separators=(",", ":"))
            return rows
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return []


def _download_cif(cod_id: str, retries: int = 3) -> Path | None:
    cif_path = CIF_CACHE_DIR / f"{cod_id}.cif"
    if cif_path.exists() and cif_path.stat().st_size > 100:
        return cif_path

    url = COD_CIF_URL_TEMPLATE.format(cod_id=cod_id)
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=30)
            if resp.status_code == 404:
                return None
            if resp.status_code >= 500 or resp.status_code == 429:
                time.sleep(1.5 * (attempt + 1))
                continue
            resp.raise_for_status()
            text = resp.text
            if "data_" not in text:
                return None
            cif_path.parent.mkdir(parents=True, exist_ok=True)
            cif_path.write_text(text, encoding="utf-8", errors="ignore")
            return cif_path
        except Exception:
            time.sleep(1.0 * (attempt + 1))
    return None


def _format_hkl(hkls: list[dict[str, Any]]) -> str | None:
    if not hkls:
        return None
    raw = hkls[0].get("hkl")
    if not raw:
        return None
    return " ".join(str(int(v)) for v in raw)


def _build_phase_from_cod_entry(item: tuple[dict[str, Any], str]) -> dict[str, Any] | None:
    global _XRD_CALC
    meta, cif_file_str = item
    warnings.filterwarnings("ignore")
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.core import Structure

    if _XRD_CALC is None:
        _XRD_CALC = XRDCalculator(wavelength="CuKa")

    cod_id = str(meta["file"])
    try:
        cif_text = Path(cif_file_str).read_text(encoding="utf-8", errors="ignore")
        struct = Structure.from_str(cif_text, fmt="cif")
    except Exception:
        return None

    if not struct.sites or len(struct.sites) > MAX_SITES:
        return None
    # Skip disordered structures with partial occupancies that break or skew XRD intensities cleanly
    if not struct.is_ordered:
        return None

    try:
        pattern = _XRD_CALC.get_pattern(struct, two_theta_range=(5.0, 100.0))
    except Exception:
        return None

    peaks: list[dict[str, Any]] = []
    for two_theta, intensity, hkls in zip(pattern.x, pattern.y, pattern.hkls):
        rel = float(intensity)
        if rel < MIN_REL_INTENSITY:
            continue
        peaks.append(
            {
                "two_theta": round(float(two_theta), 3),
                "relative_intensity": round(rel, 1),
                "hkl": _format_hkl(hkls),
            }
        )
    if not peaks:
        return None

    peaks.sort(key=lambda pk: pk["relative_intensity"], reverse=True)
    peaks = peaks[:MAX_PEAKS]
    peaks.sort(key=lambda pk: pk["two_theta"])
    max_rel = max(pk["relative_intensity"] for pk in peaks)
    if max_rel > 0 and max_rel < 99.9:
        for pk in peaks:
            pk["relative_intensity"] = round(pk["relative_intensity"] / max_rel * 100.0, 1)

    try:
        formula_pretty = struct.composition.reduced_formula
    except Exception:
        formula_pretty = _normalize_cod_formula(meta.get("formula"))

    sg_symbol = str(meta.get("sg") or "").strip().replace(" ", "")
    label = str(meta.get("mineral") or meta.get("commonname") or meta.get("chemname") or "").strip()
    if label and label.lower() != formula_pretty.lower() and len(label) <= 45:
        display_name = f"{label} ({formula_pretty})"
    elif formula_pretty and sg_symbol:
        display_name = f"{formula_pretty} ({sg_symbol})"
    else:
        display_name = formula_pretty or f"COD-{cod_id}"

    return {
        "phase_id": f"cod_{cod_id}",
        "name": display_name,
        "formula": formula_pretty or None,
        "category": "cod-inorganic",
        "notes": f"COD {cod_id} | {meta.get('chemname') or ''} | {meta.get('sg') or ''}".strip(" |"),
        "peaks": peaks,
    }


def _row_priority(row: dict[str, Any], is_hydrate: bool) -> tuple[int, int, float, int]:
    """Lower is better: hydrate bonus, optimal flag, Rall, COD ID."""
    rall_raw = row.get("Rall") or row.get("Robs") or 0.99
    try:
        rall = float(rall_raw)
    except (TypeError, ValueError):
        rall = 0.99
    optimal = 0 if str(row.get("optimal") or "") == "1" else 1
    return (0 if is_hydrate else 1, optimal, rall, int(row.get("file") or 9999999))


def main() -> None:
    t0 = time.perf_counter()
    QUERY_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    CIF_CACHE_DIR.mkdir(parents=True, exist_ok=True)

    covered_comp = _load_existing_formulas()
    print(f"Existing canonical compositions (MP + Curated): {len(covered_comp)}")

    raw_candidates: dict[str, tuple[dict[str, Any], bool]] = {}

    queries: list[tuple[str, dict[str, Any], bool]] = []
    for cat in HYDRATE_CATIONS:
        queries.append(
            (
                f"hydrate_{cat}",
                {"el1": "H", "el2": "O", "el3": cat, "notel1": "C", "strictmax": 5},
                True,
            )
        )
    for idx, params in enumerate(INORG_COMPLEMENT_SYSTEMS):
        queries.append((f"comp_{idx:02d}", dict(params), ("O" in params.values() and "H" in params.values())))

    for q_idx, (label, params, is_hydrate) in enumerate(queries, start=1):
        rows = _fetch_cod_query(label, params)
        kept_here = 0
        for row in rows:
            cod_id = str(row.get("file") or "").strip()
            if not cod_id or row.get("duplicateof"):
                continue
            flags = str(row.get("flags") or "").lower()
            if "theoretical" in flags:
                continue
            formula_raw = _normalize_cod_formula(row.get("formula") or row.get("calcformula"))
            if not _is_likely_inorganic(formula_raw):
                continue
            prev = raw_candidates.get(cod_id)
            if prev is None or is_hydrate:
                raw_candidates[cod_id] = (row, is_hydrate)
                kept_here += 1
        if q_idx % 10 == 0 or q_idx == len(queries):
            print(f"  COD queries {q_idx}/{len(queries)} | unique inorganic candidates: {len(raw_candidates)}")

    # Group by (canonical_comp, sgNumber) to avoid downloading dozens of identical cards;
    # prefer hydrates & entries NOT already covered by MP (still keep up to ~1000 top hydrates
    # even if formula overlaps an anhydrous MP formula because H counts differ).
    best_by_struct: dict[tuple[str, str], tuple[dict[str, Any], bool]] = {}
    for row, is_hydrate in raw_candidates.values():
        formula_clean = _normalize_cod_formula(row.get("formula") or row.get("calcformula"))
        canon = _canonical_comp_tokens(formula_clean)
        # Skip non-hydrate if canonical composition already exists in MP.
        if (not is_hydrate) and (canon in covered_comp):
            continue
        sg_key = str(row.get("sgNumber") or row.get("sg") or "").strip()
        s_key = (canon, sg_key)
        prev = best_by_struct.get(s_key)
        if prev is None or _row_priority(row, is_hydrate) < _row_priority(prev[0], prev[1]):
            best_by_struct[s_key] = (row, is_hydrate)

    selected_pairs = sorted(
        best_by_struct.values(),
        key=lambda pair: _row_priority(pair[0], pair[1]),
    )[:MAX_CIFS_TO_BUILD]
    print(f"Selected unique COD complements to download/build: {len(selected_pairs)}")

    downloaded_items: list[tuple[dict[str, Any], str]] = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = {pool.submit(_download_cif, str(row["file"])): row for row, _ in selected_pairs}
        for idx, fut in enumerate(as_completed(futs), start=1):
            row = futs[fut]
            cif_path = fut.result()
            if cif_path is not None:
                downloaded_items.append((row, str(cif_path)))
            if idx % 500 == 0 or idx == len(selected_pairs):
                print(f"  downloaded COD CIFs: {idx}/{len(selected_pairs)} (ok={len(downloaded_items)})")

    phases: list[dict[str, Any]] = []
    skipped = 0
    workers = max(2, min(8, (os.cpu_count() or 4)))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for idx, res in enumerate(ex.map(_build_phase_from_cod_entry, downloaded_items, chunksize=32), start=1):
            if res is None:
                skipped += 1
            else:
                phases.append(res)
            if idx % 500 == 0 or idx == len(downloaded_items):
                print(f"  computed COD XRD: {idx}/{len(downloaded_items)} (kept={len(phases)}, skipped={skipped})")

    phases.sort(key=lambda ph: (str(ph["name"]).lower(), str(ph["phase_id"])))
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUTPUT_PATH, "wt", encoding="utf-8", compresslevel=9) as fh:
        json.dump({"phases": phases}, fh, separators=(",", ":"))

    mb = OUTPUT_PATH.stat().st_size / (1024 * 1024)
    print(f"Wrote {len(phases)} COD inorganic phases -> {OUTPUT_PATH} ({mb:.2f} MB) in {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
