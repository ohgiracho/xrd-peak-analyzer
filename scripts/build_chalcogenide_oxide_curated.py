from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Lattice, Structure

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from xrd_analyzer.open_reference_formats import slugify
from xrd_analyzer.reference_db import CURATED_LIBRARY_FILENAMES

DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_PATH = DATA_DIR / "reference_library.chalcogenide_oxide_curated.json"


def _load_open_lookup() -> dict[str, dict[str, Any]]:
    lookup: dict[str, dict[str, Any]] = {}
    for fname in ("reference_library.rruff_dif.json", "reference_library.amcsd_amc.json"):
        data = json.loads((DATA_DIR / fname).read_text(encoding="utf-8"))
        for ph in data["phases"]:
            lookup[ph["phase_id"]] = ph
    return lookup


def _load_existing_curated() -> tuple[set[str], set[str]]:
    names: set[str] = set()
    ids: set[str] = set()
    for fname in CURATED_LIBRARY_FILENAMES:
        if fname == OUTPUT_PATH.name:
            continue
        p = DATA_DIR / fname
        if not p.exists():
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        for ph in data.get("phases", []):
            names.add(ph["name"].strip().lower())
            ids.add(ph["phase_id"].strip().lower())
    return names, ids


def _from_open(
    lookup: dict[str, dict[str, Any]],
    source_id: str,
    name: str,
    formula: str,
    category: str,
    expected_main_range: tuple[float, float] | None = None,
) -> dict[str, Any]:
    src = lookup[source_id]
    peaks = sorted(src["peaks"], key=lambda pk: float(pk["two_theta"]))
    if expected_main_range is not None:
        top_peak = max(peaks, key=lambda pk: float(pk["relative_intensity"]))
        lo, hi = expected_main_range
        if not (lo <= float(top_peak["two_theta"]) <= hi):
            raise AssertionError(
                f"{name} ({source_id}) strongest peak {top_peak['two_theta']} outside expected {expected_main_range}"
            )
    if len(peaks) < 3:
        raise AssertionError(f"{name} ({source_id}) has only {len(peaks)} peaks")

    return {
        "phase_id": slugify(f"curated_{name}"),
        "name": name,
        "formula": formula,
        "category": category,
        "notes": f"Curated ambient {name} ({formula}) from {source_id}: {src.get('notes', '')}",
        "source_name": src.get("source_name", "open-curated"),
        "source_file": src.get("source_file", source_id),
        "peaks": [
            {
                "two_theta": round(float(pk["two_theta"]), 4),
                "relative_intensity": round(float(pk["relative_intensity"]), 2),
                "hkl": pk.get("hkl"),
                "meaning": pk.get("meaning")
                or (
                    f"Primary reflection for {name} [{formula}]."
                    if float(pk["relative_intensity"]) >= 85.0
                    else f"Characteristic reflection for {name} [{formula}]."
                ),
            }
            for pk in peaks
        ],
    }


def _from_spacegroup(
    name: str,
    formula: str,
    category: str,
    spacegroup: str | int,
    lattice_params: tuple[float, float, float, float, float, float],
    species: list[str],
    coords: list[list[float]],
    notes: str,
    expected_main_range: tuple[float, float],
) -> dict[str, Any]:
    a, b, c, alpha, beta, gamma = lattice_params
    structure = Structure.from_spacegroup(
        spacegroup,
        Lattice.from_parameters(a, b, c, alpha, beta, gamma),
        species,
        coords,
    )
    pattern = XRDCalculator(wavelength="CuKa").get_pattern(structure, two_theta_range=(5.0, 90.0))
    peaks: list[dict[str, Any]] = []
    for two_theta, intensity, hkl_group in zip(pattern.x, pattern.y, pattern.hkls):
        if float(intensity) < 5.0:
            continue
        hkl = None
        if hkl_group:
            entry = hkl_group[0]
            raw_hkl = entry["hkl"] if isinstance(entry, dict) and "hkl" in entry else entry
            hkl = " ".join(str(part) for part in raw_hkl)
        peaks.append(
            {
                "two_theta": round(float(two_theta), 4),
                "relative_intensity": round(float(intensity), 2),
                "hkl": hkl,
                "meaning": (
                    f"Primary reflection for {name} [{formula}]."
                    if float(intensity) >= 85.0
                    else f"Characteristic reflection for {name} [{formula}]."
                ),
            }
        )
    if len(peaks) < 4:
        raise AssertionError(f"Generated {name} has fewer than 4 peaks ({len(peaks)})")
    top_peak = max(peaks, key=lambda pk: float(pk["relative_intensity"]))
    lo, hi = expected_main_range
    if not (lo <= float(top_peak["two_theta"]) <= hi):
        raise AssertionError(
            f"Generated {name} strongest peak {top_peak['two_theta']} outside expected {expected_main_range}"
        )
    return {
        "phase_id": slugify(f"curated_{name}"),
        "name": name,
        "formula": formula,
        "category": category,
        "notes": notes,
        "source_name": "pymatgen-xrd-curated",
        "source_file": "scripts/build_chalcogenide_oxide_curated.py",
        "peaks": peaks,
    }


def build_phases() -> list[dict[str, Any]]:
    lookup = _load_open_lookup()
    existing_names, existing_ids = _load_existing_curated()

    # Tuple: (source_id, name, formula, category, expected_main_range)
    open_specs: list[tuple[str, str, str, str, tuple[float, float] | None]] = [
        # ---- Sulfides ----
        ("rruff_molybdenite_r050209_1_powder_dif_file_23ccc4c4fa8b0fbd7dc24171ed5f", "MoS2-2H (Molybdenite)", "MoS2", "transition metal sulfide", (14.1, 14.7)),
        ("amcsd_0009789_molybdenite", "MoS2-3R (Molybdenite-3R)", "MoS2", "transition metal sulfide", (14.1, 14.8)),
        ("rruff_heazlewoodite_r061074_9_powder_dif_file_7f8f1a34779e25799d691a9da5f5", "Ni3S2 (Heazlewoodite)", "Ni3S2", "transition metal sulfide", (30.8, 31.5)),
        ("rruff_millerite_r060898_9_powder_dif_file_694fa0b07ae64742cb5465b85717", "NiS (Millerite)", "NiS", "transition metal sulfide", (32.0, 49.5)),
        ("amcsd_0017358_millerite", "NiS-hexagonal", "NiS", "transition metal sulfide", (45.0, 46.5)),
        ("rruff_vaesite_r070763_9_powder_dif_file_728d507d617413e66c5f2ff20980", "NiS2 (Vaesite)", "NiS2", "transition metal sulfide", (31.2, 31.9)),
        ("amcsd_0012049_polydymite", "Ni3S4 (Polydymite)", "Ni3S4", "transition metal sulfide", (31.0, 31.8)),
        ("rruff_laurite_r060309_9_powder_dif_file_2d760a493e7ae7eaec9660578ee3", "RuS2 (Laurite)", "RuS2", "transition metal sulfide", (31.5, 32.3)),
        ("rruff_cattierite_r061039_9_powder_dif_file_975218380a9ef89902d086666687", "CoS2 (Cattierite)", "CoS2", "transition metal sulfide", (32.0, 32.8)),
        ("amcsd_0015751_linnaeite", "Co3S4 (Linnaeite)", "Co3S4", "transition metal sulfide", (31.2, 31.9)),
        ("amcsd_0018076_cobaltpentlandite", "Co9S8 (Cobaltpentlandite)", "Co9S8", "transition metal sulfide", (51.7, 52.5)),
        ("amcsd_0011562_jaipurite", "CoS (Jaipurite)", "CoS", "transition metal sulfide", (46.5, 47.6)),
        ("amcsd_0004158_troilite", "FeS (Troilite)", "FeS", "transition metal sulfide", (42.8, 43.8)),
        ("rruff_greigite_r120103_powder_dif_file_820fea38f4af692a29a72e576897", "Fe3S4 (Greigite)", "Fe3S4", "transition metal sulfide", (29.6, 30.4)),
        ("rruff_covellite_r060129_1_powder_dif_file_f98e283ebfed21c7e65c8ec12659", "CuS (Covellite)", "CuS", "transition metal sulfide", (31.5, 32.2)),
        ("rruff_chalcocite_r120090_9_powder_dif_file_8d344652086b08758866a4d857aa", "Cu2S (Chalcocite)", "Cu2S", "transition metal sulfide", (45.5, 46.5)),
        ("rruff_chalcopyrite_r050018_9_powder_dif_file_83945bca34f9a11ea58f6e99d040", "CuFeS2 (Chalcopyrite)", "CuFeS2", "transition metal sulfide", (28.9, 29.7)),
        ("rruff_alabandite_r070174_1_powder_dif_file_21c1fbc376bfbbe6f17b5fae9d92", "MnS (Alabandite)", "MnS", "transition metal sulfide", (34.0, 34.7)),
        ("amcsd_0010837_herzenbergite", "SnS (Herzenbergite)", "SnS", "transition metal sulfide", (31.0, 32.0)),
        ("amcsd_0018172_berndtite", "SnS2 (Berndtite)", "SnS2", "transition metal sulfide", (14.8, 32.8)),
        ("rruff_tungstenite_r070616_1_powder_dif_file_048b8f4b0a3d83f51825bbac5c1f", "WS2 (Tungstenite)", "WS2", "transition metal sulfide", (14.0, 14.7)),
        ("amcsd_0017201_s2_ti", "TiS2", "TiS2", "transition metal sulfide", (33.9, 34.7)),
        ("amcsd_0003562_bismuthinite", "Bi2S3 (Bismuthinite)", "Bi2S3", "transition metal sulfide", (28.3, 29.1)),
        ("rruff_stibnite_r050016_1_powder_dif_file_b07828670da02caffff37a9bb992", "Sb2S3 (Stibnite)", "Sb2S3", "transition metal sulfide", (32.0, 32.8)),
        ("amcsd_0010493_wurtzite", "ZnS-wurtzite", "ZnS", "transition metal sulfide", (26.5, 30.8)),
        ("amcsd_0011743_na2s", "Na2S", "Na2S", "alkali sulfide", (38.7, 39.4)),
        ("amcsd_0011735_k2s", "K2S", "K2S", "alkali sulfide", (33.9, 34.7)),
        # ---- Selenides ----
        ("amcsd_0011825_wse2", "WSe2-2H", "WSe2", "transition metal selenide", (13.3, 38.2)),
        ("amcsd_0011582_sederholmite", "NiSe (Sederholmite)", "NiSe", "transition metal selenide", (32.5, 33.3)),
        ("amcsd_0011916_penroseite", "NiSe2 (Penroseite)", "NiSe2", "transition metal selenide", (33.2, 34.0)),
        ("amcsd_0014699_wilkmanite", "Ni3Se4 (Wilkmanite)", "Ni3Se4", "transition metal selenide", (33.0, 33.8)),
        ("amcsd_0010196_ruse2", "RuSe2", "RuSe2", "transition metal selenide", (33.4, 51.4)),
        ("amcsd_0011564_freboldite", "CoSe (Freboldite)", "CoSe", "transition metal selenide", (32.8, 33.6)),
        ("amcsd_0011915_trogtalite", "CoSe2 (Trogtalite)", "CoSe2", "transition metal selenide", (33.8, 34.6)),
        ("amcsd_0015522_co3se4", "Co3Se4", "Co3Se4", "transition metal selenide", (33.3, 34.1)),
        ("amcsd_0011573_achavalite", "FeSe (Achavalite)", "FeSe", "transition metal selenide", (31.8, 32.6)),
        ("rruff_ferroselite_r070461_9_powder_dif_file_7bcef8b42ef651944ca165ea39f1", "FeSe2 (Ferroselite)", "FeSe2", "transition metal selenide", (34.5, 35.3)),
        ("amcsd_0000066_klockmannite", "CuSe (Klockmannite)", "CuSe", "transition metal selenide", (27.8, 28.6)),
        ("rruff_berzelianite_r060260_9_powder_dif_file_ef3ba5155f0ca47c5b91e3d14552", "Cu2Se (Berzelianite)", "Cu2Se", "transition metal selenide", (44.0, 45.2)),
        ("amcsd_0011939_cuse2", "CuSe2", "CuSe2", "transition metal selenide", (29.4, 30.2)),
        ("amcsd_0010838_snse", "SnSe", "SnSe", "transition metal selenide", (29.9, 30.8)),
        ("amcsd_0008969_guanajuatite", "Bi2Se3 (Guanajuatite)", "Bi2Se3", "transition metal selenide", (27.4, 31.2)),
        ("amcsd_0008967_antimonselite", "Sb2Se3 (Antimonselite)", "Sb2Se3", "transition metal selenide", (30.8, 31.6)),
        ("amcsd_0011535_stilleite", "ZnSe (Stilleite)", "ZnSe", "transition metal selenide", (26.9, 27.6)),
        ("amcsd_0011354_mnse", "MnSe", "MnSe", "transition metal selenide", (32.5, 33.3)),
        ("amcsd_0017202_se2_ti", "TiSe2", "TiSe2", "transition metal selenide", (32.4, 33.2)),
        ("amcsd_0011740_li2se", "Li2Se", "Li2Se", "alkali selenide", (25.3, 26.1)),
        ("amcsd_0011744_na2se", "Na2Se", "Na2Se", "alkali selenide", (37.0, 37.8)),
        ("rruff_selenium_r060137_1_powder_dif_file_815222dcc6d48925241497e0efe2", "Se (Selenium)", "Se", "chalcogen element", (29.3, 30.1)),
        # ---- Oxides, Oxyhydroxides & Catalyst Metals ----
        ("rruff_tugarinovite_r100218_1_powder_dif_file_81c1153efea60a1992f9e6ceb7d1", "MoO2 (Tugarinovite)", "MoO2", "transition metal oxide", (25.6, 26.4)),
        ("rruff_molybdite_r100217_1_powder_dif_file_9c959249927a9648a8b415bdaabc", "MoO3 (Molybdite)", "MoO3", "transition metal oxide", (27.0, 27.7)),
        ("amcsd_0009414_ruo2", "RuO2", "RuO2", "transition metal oxide", (27.7, 28.5)),
        ("amcsd_0011191_ruthenium", "Ru (Ruthenium)", "Ru", "catalyst metal", (43.7, 44.4)),
        ("amcsd_0018812_tenorite", "CuO (Tenorite)", "CuO", "transition metal oxide", (35.3, 39.2)),
        ("rruff_hausmannite_r040090_1_powder_dif_file_3ef5862c09ad0b61bed89ebf39c4", "Mn3O4 (Hausmannite)", "Mn3O4", "transition metal oxide", (35.8, 36.6)),
        ("amcsd_0017467_bixbyite_mn", "Mn2O3 (Bixbyite)", "Mn2O3", "transition metal oxide", (32.6, 33.4)),
        ("amcsd_0013890_shcherbinaite", "V2O5 (Shcherbinaite)", "V2O5", "transition metal oxide", (19.9, 20.6)),
        ("amcsd_0011768_vo2", "VO2 (Rutile)", "VO2", "transition metal oxide", (27.5, 28.3)),
        ("amcsd_0017741_karelianite", "V2O3 (Karelianite)", "V2O3", "transition metal oxide", (32.7, 33.5)),
        ("amcsd_0021075_liguowuite", "WO3", "WO3", "transition metal oxide", (22.9, 24.7)),
        ("amcsd_0011314_wustite", "FeO (Wustite)", "FeO", "transition metal oxide", (41.5, 42.3)),
        ("amcsd_0009724_romarchite", "SnO (Romarchite)", "SnO", "transition metal oxide", (29.5, 30.3)),
        ("amcsd_0011925_bismite", "Bi2O3 (Bismite)", "Bi2O3", "transition metal oxide", (27.1, 28.2)),
        ("amcsd_0017469_in2o3", "In2O3", "In2O3", "transition metal oxide", (30.2, 31.0)),
        ("rruff_senarmontite_r060002_1_powder_dif_file_1dd82403bf6635f1799d3edf73e4", "Sb2O3 (Senarmontite)", "Sb2O3", "transition metal oxide", (27.4, 28.2)),
        ("rruff_quartz_r040031_1_powder_dif_file_fbc232f5ecc5254e36fb5b97bd05", "SiO2-quartz", "SiO2", "oxide substrate / impurity", (26.3, 27.0)),
        ("rruff_franklinite_r070137_1_powder_dif_file_8e3257a768a7c2e07eb6868ea64a", "ZnFe2O4 (Franklinite)", "ZnFe2O4", "spinel oxide", (34.8, 35.6)),
        ("amcsd_0007349_spinel", "MgAl2O4 (Spinel)", "MgAl2O4", "spinel oxide", (36.5, 37.3)),
        ("amcsd_0011742_na2o", "Na2O", "Na2O", "alkali oxide", (45.9, 46.7)),
        ("amcsd_0004538_goethite", "FeOOH (Goethite)", "FeOOH", "oxyhydroxide", (20.9, 21.6)),
        ("amcsd_0013941_groutite", "MnOOH (Groutite)", "MnOOH", "oxyhydroxide", (20.9, 21.6)),
        ("amcsd_0015761_jamborite", "NiOOH (Jamborite)", "NiOOH", "oxyhydroxide", (12.5, 13.3)),
        ("amcsd_0012991_heterogenite", "CoOOH (Heterogenite)", "CoOOH", "oxyhydroxide", (19.9, 20.6)),
    ]

    synthetic_specs = [
        {
            "name": "MoSe2-2H",
            "formula": "MoSe2",
            "category": "transition metal selenide",
            "spacegroup": "P6_3/mmc",
            "lattice_params": (3.289, 3.289, 12.927, 90.0, 90.0, 120.0),
            "species": ["Mo", "Se"],
            "coords": [[1 / 3, 2 / 3, 0.25], [1 / 3, 2 / 3, 0.621]],
            "notes": "2H-MoSe2 standard hexagonal structure (P6_3/mmc, a=3.289, c=12.927 A).",
            "expected_main_range": (37.4, 38.3),
        },
        {
            "name": "VS2",
            "formula": "VS2",
            "category": "transition metal sulfide",
            "spacegroup": "P-3m1",
            "lattice_params": (3.218, 3.218, 5.755, 90.0, 90.0, 120.0),
            "species": ["V", "S"],
            "coords": [[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.25]],
            "notes": "1T-VS2 trigonal layered sulfide (P-3m1, a=3.218, c=5.755 A).",
            "expected_main_range": (15.0, 36.2),
        },
        {
            "name": "SnSe2",
            "formula": "SnSe2",
            "category": "transition metal selenide",
            "spacegroup": "P-3m1",
            "lattice_params": (3.811, 3.811, 6.137, 90.0, 90.0, 120.0),
            "species": ["Sn", "Se"],
            "coords": [[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.25]],
            "notes": "1T-SnSe2 layered CdI2-type selenide (P-3m1, a=3.811, c=6.137 A).",
            "expected_main_range": (14.1, 31.2),
        },
        {
            "name": "VSe2",
            "formula": "VSe2",
            "category": "transition metal selenide",
            "spacegroup": "P-3m1",
            "lattice_params": (3.356, 3.356, 6.104, 90.0, 90.0, 120.0),
            "species": ["V", "Se"],
            "coords": [[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.25]],
            "notes": "1T-VSe2 layered dichalcogenide (P-3m1, a=3.356, c=6.104 A).",
            "expected_main_range": (14.2, 34.4),
        },
        {
            "name": "NbSe2-2H",
            "formula": "NbSe2",
            "category": "transition metal selenide",
            "spacegroup": "P6_3/mmc",
            "lattice_params": (3.442, 3.442, 12.550, 90.0, 90.0, 120.0),
            "species": ["Nb", "Se"],
            "coords": [[1 / 3, 2 / 3, 0.25], [1 / 3, 2 / 3, 0.625]],
            "notes": "2H-NbSe2 hexagonal layered selenide (P6_3/mmc, a=3.442, c=12.550 A).",
            "expected_main_range": (13.8, 38.0),
        },
        {
            "name": "Ni3Se2",
            "formula": "Ni3Se2",
            "category": "transition metal selenide",
            "spacegroup": "R32",
            "lattice_params": (6.0305, 6.0305, 7.2489, 90.0, 90.0, 120.0),
            "species": ["Ni", "Se"],
            "coords": [[0.5, 0.0, 0.0], [0.0, 0.0, 0.25]],
            "notes": "Heazlewoodite-type Ni3Se2 (R32 hexagonal setting, a=6.0305, c=7.2489 A).",
            "expected_main_range": (29.5, 30.5),
        },
        {
            "name": "NiFe2O4",
            "formula": "NiFe2O4",
            "category": "spinel oxide",
            "spacegroup": "Fd-3m",
            "lattice_params": (8.339, 8.339, 8.339, 90.0, 90.0, 90.0),
            "species": ["Ni", "Fe", "O"],
            "coords": [[0.0, 0.0, 0.0], [0.625, 0.625, 0.625], [0.381, 0.381, 0.381]],
            "notes": "Cubic spinel NiFe2O4 (Fd-3m origin 1, a=8.339 A).",
            "expected_main_range": (35.2, 36.1),
        },
        {
            "name": "CoFe2O4",
            "formula": "CoFe2O4",
            "category": "spinel oxide",
            "spacegroup": "Fd-3m",
            "lattice_params": (8.392, 8.392, 8.392, 90.0, 90.0, 90.0),
            "species": ["Co", "Fe", "O"],
            "coords": [[0.0, 0.0, 0.0], [0.625, 0.625, 0.625], [0.381, 0.381, 0.381]],
            "notes": "Cubic spinel CoFe2O4 (Fd-3m origin 1, a=8.392 A).",
            "expected_main_range": (35.0, 35.9),
        },
        {
            "name": "NiCo2O4",
            "formula": "NiCo2O4",
            "category": "spinel oxide",
            "spacegroup": "Fd-3m",
            "lattice_params": (8.114, 8.114, 8.114, 90.0, 90.0, 90.0),
            "species": ["Ni", "Co", "O"],
            "coords": [[0.0, 0.0, 0.0], [0.625, 0.625, 0.625], [0.381, 0.381, 0.381]],
            "notes": "Cubic spinel NiCo2O4 (Fd-3m origin 1, a=8.114 A).",
            "expected_main_range": (36.3, 37.2),
        },
    ]

    phases: list[dict[str, Any]] = []
    seen_names: set[str] = set()
    for src_id, name, formula, category, rng in open_specs:
        assert name.strip().lower() not in existing_names, f"Duplicate existing curated name: {name}"
        assert name.strip().lower() not in seen_names, f"Duplicate spec name: {name}"
        ph = _from_open(lookup, src_id, name, formula, category, expected_main_range=rng)
        assert ph["phase_id"] not in existing_ids, f"Duplicate phase_id: {ph['phase_id']}"
        seen_names.add(name.strip().lower())
        phases.append(ph)

    for spec in synthetic_specs:
        name = spec["name"]
        assert name.strip().lower() not in existing_names, f"Duplicate existing curated name: {name}"
        assert name.strip().lower() not in seen_names, f"Duplicate spec name: {name}"
        ph = _from_spacegroup(**spec)
        assert ph["phase_id"] not in existing_ids, f"Duplicate phase_id: {ph['phase_id']}"
        seen_names.add(name.strip().lower())
        phases.append(ph)

    return sorted(phases, key=lambda ph: ph["name"].lower())


def main() -> None:
    phases = build_phases()
    library = {
        "metadata": {
            "name": "Chalcogenide (Sulfide / Selenide) & Oxide Curated Library",
            "phase_count": len(phases),
            "notes": "Ambient polymorphs curated from AMCSD, RRUFF, and standard crystallographic spacegroups.",
        },
        "phases": phases,
    }
    OUTPUT_PATH.write_text(json.dumps(library, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(phases)} curated phases to {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
