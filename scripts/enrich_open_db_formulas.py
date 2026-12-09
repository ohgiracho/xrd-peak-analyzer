from __future__ import annotations

import json
import re
import shutil
import tempfile
import zipfile
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.open_reference_formats import (
    _extract_dif_atom_elements,
    _infer_element,
    _normalize_formula_text,
    slugify,
)
from xrd_analyzer.reference_db import extract_elements

DATA_DIR = PROJECT_ROOT / "data"
CIF_ZIP = PROJECT_ROOT / "downloaded_cifs" / "amcsd" / "cif.zip"
AMC_ZIP = PROJECT_ROOT / "downloaded_cifs" / "amcsd" / "amc.zip"
DIF_ZIP = PROJECT_ROOT / "downloaded_cifs" / "rruff" / "DIF.zip"

AMCSD_CODE_RE = re.compile(r"_database_code_amcsd\s+(\d+)")
CIF_SUM_RE = re.compile(r"_chemical_formula_sum\s+'([^']+)'")
CIF_TITLE_RE = re.compile(r"_amcsd_formula_title\s+'([^']+)'")
CIF_MINERAL_RE = re.compile(r"_chemical_name_mineral\s+'([^']+)'")


def load_cif_maps() -> tuple[dict[str, str], dict[str, str]]:
    code_to_formula: dict[str, str] = {}
    name_to_formula: dict[str, str] = {}
    name_is_high_p: dict[str, bool] = {}

    with zipfile.ZipFile(CIF_ZIP) as zf:
        for name in zf.namelist():
            if not name.endswith(".cif"):
                continue
            txt = zf.read(name).decode("utf-8", "ignore")
            m_code = AMCSD_CODE_RE.search(txt)
            m_sum = CIF_SUM_RE.search(txt)
            m_title = CIF_TITLE_RE.search(txt)
            m_min = CIF_MINERAL_RE.search(txt)

            raw_formula = m_sum.group(1) if m_sum else (m_title.group(1) if m_title else None)
            formula = _normalize_formula_text(raw_formula)
            if not formula:
                continue

            if m_code:
                code_to_formula[m_code.group(1)] = formula

            if m_min:
                mkey = m_min.group(1).strip().lower()
                low_txt = txt.lower()
                is_hp = any(k in low_txt for k in ("gpa", "kbar", "high pressure"))
                if mkey not in name_to_formula or (name_is_high_p.get(mkey, False) and not is_hp):
                    name_to_formula[mkey] = formula
                    name_is_high_p[mkey] = is_hp

    return code_to_formula, name_to_formula


def load_amc_atom_fallback() -> dict[str, str]:
    code_to_elements: dict[str, str] = {}
    if not AMC_ZIP.exists():
        return code_to_elements

    with zipfile.ZipFile(AMC_ZIP) as zf:
        for name in zf.namelist():
            if not name.endswith(".amc"):
                continue
            txt = zf.read(name).decode("utf-8", "ignore")
            m_code = AMCSD_CODE_RE.search(txt)
            if not m_code:
                continue
            lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
            atom_idx = next((i for i, ln in enumerate(lines) if ln.lower().startswith("atom")), None)
            if atom_idx is None:
                continue
            els: list[str] = []
            seen: set[str] = set()
            for ln in lines[atom_idx + 1 :]:
                parts = ln.split()
                if len(parts) < 4:
                    continue
                try:
                    el = _infer_element(parts[0])
                except ValueError:
                    continue
                if el not in seen:
                    seen.add(el)
                    els.append(el)
            if els:
                code_to_elements[m_code.group(1)] = "-".join(els)
    return code_to_elements


def load_rruff_dif_map() -> dict[str, tuple[str | None, str | None, str | None]]:
    out: dict[str, tuple[str | None, str | None, str | None]] = {}
    if not DIF_ZIP.exists():
        return out

    with zipfile.ZipFile(DIF_ZIP) as zf:
        for entry in zf.infolist():
            if entry.is_dir() or not entry.filename.lower().endswith((".txt", ".dif")):
                continue
            txt = zf.read(entry.filename).decode("utf-8", "ignore")
            lines = [ln.rstrip() for ln in txt.splitlines()]
            m_code = AMCSD_CODE_RE.search(txt)
            amc_code = m_code.group(1) if m_code else None
            dif_els = _extract_dif_atom_elements(lines)
            amc_line = next((ln.strip() for ln in lines if "_database_code_amcsd" in ln), None)
            pid = slugify(f"rruff_{Path(entry.filename).stem}")
            out[pid] = (amc_code, dif_els, amc_line)
    return out


def _mineral_name_variants(name: str) -> list[str]:
    low = name.strip().lower()
    variants = [low]
    if "-(" in low:
        variants.append(low.replace("-(", "-").replace(")", ""))
    if "(" in low and ")" in low:
        variants.append(re.sub(r"\([^)]*\)", "", low).strip(" -"))
    # Handle Roman numeral suffix like 'Andorite VI' -> 'Andorite'
    stripped_roman = re.sub(r"\s+[ivx]+$", "", low).strip()
    if stripped_roman and stripped_roman != low:
        variants.append(stripped_roman)
    return variants


def main() -> None:
    code_to_formula, name_to_formula = load_cif_maps()
    amc_atom_fallback = load_amc_atom_fallback()
    dif_map = load_rruff_dif_map()

    # 1. Enrich AMCSD
    amc_path = DATA_DIR / "reference_library.amcsd_amc.json"
    amc_data = json.loads(amc_path.read_text(encoding="utf-8"))
    amc_filled = 0
    for ph in amc_data["phases"]:
        m = re.match(r"amcsd_(\d+)_", ph["phase_id"])
        code = m.group(1) if m else ""
        formula = code_to_formula.get(code)
        if not formula:
            for v in _mineral_name_variants(ph["name"]):
                if v in name_to_formula:
                    formula = name_to_formula[v]
                    break
        if not formula and extract_elements(None, ph["name"]):
            formula = _normalize_formula_text(ph["name"])
        if not formula and code in amc_atom_fallback:
            formula = amc_atom_fallback[code]
        if formula:
            ph["formula"] = formula
            amc_filled += 1

    amc_path.write_text(json.dumps(amc_data, ensure_ascii=False, indent=2), encoding="utf-8")

    # 2. Enrich RRUFF
    rruff_path = DATA_DIR / "reference_library.rruff_dif.json"
    rruff_data = json.loads(rruff_path.read_text(encoding="utf-8"))
    rruff_filled = 0
    for ph in rruff_data["phases"]:
        pid = ph["phase_id"]
        dif_code, dif_els, amc_line = dif_map.get(pid, (None, None, None))
        notes = ph.get("notes") or ""
        if amc_line and amc_line not in notes:
            ph["notes"] = f"{notes}; {amc_line}".strip("; ")
        if not dif_code:
            m_note = AMCSD_CODE_RE.search(ph.get("notes") or "")
            if m_note:
                dif_code = m_note.group(1)

        formula = code_to_formula.get(dif_code) if dif_code else None
        if not formula:
            for v in _mineral_name_variants(ph["name"]):
                if v in name_to_formula:
                    formula = name_to_formula[v]
                    break
        if not formula and dif_els:
            formula = dif_els
        if formula:
            ph["formula"] = formula
            rruff_filled += 1

    rruff_path.write_text(json.dumps(rruff_data, ensure_ascii=False, indent=2), encoding="utf-8")

    # 3. Clear pickle cache
    cache_dir = Path(tempfile.gettempdir()) / "xrd_peak_analyzer_cache"
    if cache_dir.exists():
        shutil.rmtree(cache_dir, ignore_errors=True)

    print(f"AMCSD formulas filled: {amc_filled}/{len(amc_data['phases'])}")
    print(f"RRUFF formulas filled: {rruff_filled}/{len(rruff_data['phases'])}")

    # Spot checks
    lookup = {ph["name"].lower(): ph["formula"] for ph in rruff_data["phases"] + amc_data["phases"]}
    for check in [
        "Stratlingite",
        "Knorringite",
        "Heazlewoodite",
        "Molybdenite",
        "Millerite",
        "Vaesite",
        "Laurite",
        "Polydymite",
    ]:
        print(f"  {check}: {lookup.get(check.lower())}")


if __name__ == "__main__":
    main()
