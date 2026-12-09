from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import gzip
import json
import os
from pathlib import Path
import sys
import time
from typing import Any
import warnings

import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
CACHE_DIR = PROJECT_ROOT / "generated" / "mp_cache"
OUTPUT_PATH = DATA_DIR / "reference_library.mp_inorganic.json.gz"

MP_SUMMARY_URL = "https://api.materialsproject.org/materials/summary/"
QUERY_BASE = {
    "theoretical": "false",
    "energy_above_hull_max": 0.10,
    "_limit": 1000,
    "_fields": "material_id,formula_pretty,symmetry,energy_above_hull,structure",
}
MAX_SITES = 250
MIN_REL_INTENSITY = 5.0
MAX_PEAKS = 20

_XRD_CALC = None


def _get_mp_api_key() -> str:
    key = (os.environ.get("MP_API_KEY") or "").strip()
    if key:
        return key
    if sys.platform == "win32":
        import winreg

        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Environment") as rk:
            val, _ = winreg.QueryValueEx(rk, "MP_API_KEY")
            if isinstance(val, str) and val.strip():
                return val.strip()
    raise RuntimeError("MP_API_KEY not found in environment or HKCU\\Environment.")


def _fetch_page(skip: int, headers: dict[str, str], retries: int = 4) -> dict[str, Any]:
    cache_file = CACHE_DIR / f"page_{skip:05d}.json.gz"
    if cache_file.exists():
        with gzip.open(cache_file, "rt", encoding="utf-8") as fh:
            return json.load(fh)

    params = {**QUERY_BASE, "_skip": skip}
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(MP_SUMMARY_URL, params=params, headers=headers, timeout=90)
            if resp.status_code == 429 or resp.status_code >= 500:
                time.sleep(2.0 * (attempt + 1))
                continue
            resp.raise_for_status()
            payload = resp.json()
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(cache_file, "wt", encoding="utf-8", compresslevel=5) as fh:
                json.dump(payload, fh, separators=(",", ":"))
            return payload
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed fetching MP page _skip={skip}: {last_err}") from last_err


def _format_hkl(hkls: list[dict[str, Any]]) -> str | None:
    if not hkls:
        return None
    raw = hkls[0].get("hkl")
    if not raw:
        return None
    return " ".join(str(int(v)) for v in raw)


def _compute_phase_from_doc(doc: dict[str, Any]) -> dict[str, Any] | None:
    global _XRD_CALC
    warnings.filterwarnings("ignore")
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.core import Structure

    if _XRD_CALC is None:
        _XRD_CALC = XRDCalculator(wavelength="CuKa")

    struct_dict = doc.get("structure")
    if not struct_dict:
        return None
    sites = struct_dict.get("sites") or []
    if not sites or len(sites) > MAX_SITES:
        return None

    try:
        struct = Structure.from_dict(struct_dict)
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

    # Keep the strongest MAX_PEAKS reflections, then order by 2theta ascending.
    peaks.sort(key=lambda pk: pk["relative_intensity"], reverse=True)
    peaks = peaks[:MAX_PEAKS]
    peaks.sort(key=lambda pk: pk["two_theta"])

    # Ensure max relative intensity stays normalized cleanly to 100.0.
    max_rel = max(pk["relative_intensity"] for pk in peaks)
    if max_rel > 0 and max_rel < 99.9:
        for pk in peaks:
            pk["relative_intensity"] = round(pk["relative_intensity"] / max_rel * 100.0, 1)

    mat_id = str(doc["material_id"])
    formula = str(doc.get("formula_pretty") or "").strip()
    sym = doc.get("symmetry") or {}
    sg_symbol = str(sym.get("symbol") or "").strip()
    ehull = float(doc.get("energy_above_hull") or 0.0)
    display_name = f"{formula} ({sg_symbol})" if (formula and sg_symbol) else (formula or mat_id)

    return {
        "phase_id": f"mp_{mat_id.replace('-', '_')}",
        "name": display_name,
        "formula": formula or None,
        "category": "mp-inorganic",
        "notes": f"Materials Project {mat_id} | {sg_symbol} | Ehull={ehull:.3f} eV/atom",
        "peaks": peaks,
    }


def main() -> None:
    t0 = time.perf_counter()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    api_key = _get_mp_api_key()
    headers = {"X-API-KEY": api_key, "accept": "application/json"}

    print("Fetching page 0 from Materials Project...")
    page0 = _fetch_page(0, headers)
    total_doc = int((page0.get("meta") or {}).get("total_doc") or 0)
    print(f"Total matching experimental docs (theoretical=false, Ehull<=0.10): {total_doc}")

    skips = list(range(1000, total_doc, 1000))
    all_docs: list[dict[str, Any]] = list(page0.get("data") or [])

    if skips:
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = {pool.submit(_fetch_page, sk, headers): sk for sk in skips}
            done_cnt = 0
            for fut in as_completed(futs):
                payload = fut.result()
                all_docs.extend(payload.get("data") or [])
                done_cnt += 1
                if done_cnt % 10 == 0 or done_cnt == len(skips):
                    print(f"  downloaded {done_cnt}/{len(skips)} remaining pages ({len(all_docs)} docs)")

    # Clear API key header reference as soon as HTTP fetch completes.
    headers.clear()

    # Deduplicate polymorph cards with identical (formula, spacegroup_number) keeping lowest Ehull.
    best_by_key: dict[tuple[str, Any], dict[str, Any]] = {}
    for doc in all_docs:
        formula = str(doc.get("formula_pretty") or "").strip()
        sym = doc.get("symmetry") or {}
        sg_key = sym.get("number") or sym.get("symbol") or ""
        dedup_key = (formula, sg_key)
        ehull = float(doc.get("energy_above_hull") if doc.get("energy_above_hull") is not None else 999.0)
        prev = best_by_key.get(dedup_key)
        if prev is None:
            best_by_key[dedup_key] = doc
        else:
            prev_e = float(prev.get("energy_above_hull") if prev.get("energy_above_hull") is not None else 999.0)
            if (ehull, str(doc.get("material_id"))) < (prev_e, str(prev.get("material_id"))):
                best_by_key[dedup_key] = doc

    unique_docs = list(best_by_key.values())
    print(f"Deduplicated docs (unique formula+SG): {len(unique_docs)} (from {len(all_docs)})")

    phases: list[dict[str, Any]] = []
    skipped = 0
    workers = max(2, min(8, (os.cpu_count() or 4)))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for idx, res in enumerate(ex.map(_compute_phase_from_doc, unique_docs, chunksize=64), start=1):
            if res is None:
                skipped += 1
            else:
                phases.append(res)
            if idx % 5000 == 0 or idx == len(unique_docs):
                print(f"  computed XRD patterns: {idx}/{len(unique_docs)} (kept={len(phases)}, skipped={skipped})")

    phases.sort(key=lambda ph: (str(ph["name"]).lower(), str(ph["phase_id"])))
    out_payload = {"phases": phases}
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUTPUT_PATH, "wt", encoding="utf-8", compresslevel=9) as fh:
        json.dump(out_payload, fh, separators=(",", ":"))

    mb = OUTPUT_PATH.stat().st_size / (1024 * 1024)
    print(f"Wrote {len(phases)} MP inorganic phases -> {OUTPUT_PATH} ({mb:.2f} MB) in {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
