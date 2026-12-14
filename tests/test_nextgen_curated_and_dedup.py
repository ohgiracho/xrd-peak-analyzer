"""Next-gen curated battery / SSE / SIB library, polymorph-safe open-DB de-duplication and the SSE/SIB presets."""
from __future__ import annotations

import ast
import copy
import importlib.util
import json
import math
import re
from pathlib import Path
import unittest

import numpy as np

from xrd_analyzer.analysis import run_analysis_from_text
from xrd_analyzer.periodic_table import FILTERABLE_ELEMENTS
from xrd_analyzer.reference_db import CURATED_LIBRARY_FILENAMES, extract_elements, load_reference_library
from xrd_analyzer.web_i18n import TRANSLATIONS


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
NEXTGEN_PATH = DATA_DIR / "reference_library.nextgen_battery_curated.json"
DEDUP_SCRIPT = PROJECT_ROOT / "scripts" / "deduplicate_open_dbs.py"
APP_PATH = PROJECT_ROOT / "app.py"
CU = 1.5406
MERGE_WINDOW = 0.10  # generate_nextgen_battery_curated_library.MERGE_WINDOW
BRAGG_D_TOL = 0.025  # Angstrom


import sys

def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


dedup = _load_module("deduplicate_open_dbs_under_test", DEDUP_SCRIPT)


def _app_element_presets() -> dict[str, list[str] | None]:
    """Read ``app.ELEMENT_PRESETS`` statically (importing app.py would launch the Streamlit UI)."""
    tree = ast.parse(APP_PATH.read_text(encoding="utf-8"))
    for node in tree.body:
        target = None
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            target, value = node.target.id, node.value
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            target, value = node.targets[0].id, node.value
        if target == "ELEMENT_PRESETS" and value is not None:
            return ast.literal_eval(value)
    raise AssertionError("ELEMENT_PRESETS not found in app.py")


ELEMENT_PRESETS = _app_element_presets()
SSE = set(ELEMENT_PRESETS["sse"] or [])
SIB = set(ELEMENT_PRESETS["sib"] or [])
NCM = set(ELEMENT_PRESETS["ncm"] or [])
LMFP_ELEMENTS = {"Li", "Mn", "Fe", "P", "O"}

EXPECTED_IDS = {
    "sib_p2_nnm", "sib_o3_nfm111", "sib_p2_nfm", "sib_nvp_nasicon", "sib_nvpf", "sib_nfpp", "sib_na2fep2o7",
    "sib_pw_fe", "sib_na044mno2", "sse_llzo_cubic", "sse_lpscl_argyrodite", "sse_lpsbr_argyrodite",
    "sse_latp_nasicon", "sse_lagp_nasicon", "sse_lgps", "sse_beta_li3ps4", "sse_li3incl6", "sse_nzsp_nasicon",
    "ncm90_layered", "lnmo_disordered_fd3m", "lmfp64_olivine", "drx_lmto_rocksalt", "precursor_ncm_oh2",
    "lioh_monohydrate", "anode_tno_tinb2o7", "catalyst_nife_ldh", "catalyst_1t_mos2", "binder_ptfe",
}

# phase_id -> (allowed elements, expected element set of the card)
MATCH_CASES: dict[str, tuple[set[str], set[str]]] = {
    "sse_llzo_cubic": (SSE, {"Li", "Ga", "La", "Zr", "O"}),
    "sse_lpscl_argyrodite": (SSE, {"Li", "P", "S", "Cl"}),
    "sib_p2_nnm": (SIB, {"Na", "Ni", "Mn", "O"}),
    "sib_o3_nfm111": (SIB, {"Na", "Ni", "Fe", "Mn", "O"}),
    "sib_nvp_nasicon": (SIB, {"Na", "V", "P", "O"}),
    "ncm90_layered": (NCM, {"Li", "Ni", "Co", "Mn", "O"}),
    "lnmo_disordered_fd3m": (NCM, {"Li", "Ni", "Mn", "O"}),
    "lmfp64_olivine": (LMFP_ELEMENTS, {"Li", "Mn", "Fe", "P", "O"}),
}

_LATTICE_TEXT_RE = re.compile(r"Lattice:\s*(cubic|tetragonal|orthorhombic|hexagonal|trigonal|monoclinic|triclinic)\b(.*?)\.\s")
_LATTICE_PARAM_RE = re.compile(r"\b(a|b|c|alpha|beta|gamma)=([0-9]+(?:\.[0-9]+)?)")
_OVERLAP_RE = re.compile(r"Unresolved overlap with (.*?)\.\s*$")
_PAREN_HKL_RE = re.compile(r"\(([-0-9 ]+)\)")


# ----------------------------------------------------------------------------- helpers
def _nextgen_raw() -> dict:
    return json.loads(NEXTGEN_PATH.read_text(encoding="utf-8"))


def _raw_phase(phase_id: str) -> dict:
    return next(p for p in _nextgen_raw()["phases"] if p["phase_id"] == phase_id)


def _lattice_from_notes(notes: str) -> dict:
    """Parse ``Lattice: <system> <space group> (a=..., [b=...,] [c=...] A[, beta=... deg])`` from card notes."""
    m = _LATTICE_TEXT_RE.search(notes)
    if not m:
        raise AssertionError(f"no 'Lattice:' block in notes: {notes[-200:]!r}")
    system, body = m.group(1), m.group(2)
    params = {k: float(v) for k, v in _LATTICE_PARAM_RE.findall(body)}
    a = params["a"]
    lat = {"system": system, "a": a, "b": params.get("b"), "c": params.get("c"),
           "alpha": params.get("alpha", 90.0), "beta": params.get("beta", 90.0), "gamma": params.get("gamma", 90.0)}
    if system == "cubic":
        lat["b"] = lat["c"] = a
    elif system in ("hexagonal", "trigonal"):
        lat["b"] = a
        lat["gamma"] = 120.0
    elif system == "tetragonal":
        lat["b"] = a
    if lat["b"] is None or lat["c"] is None:
        raise AssertionError(f"incomplete lattice in notes: {m.group(0)!r}")
    return lat


def _d_hkl(hkl: tuple[int, int, int], lat: dict) -> float:
    """Exact d-spacing for any crystal system via the reciprocal metric tensor."""
    al, be, ga = (math.radians(lat[k]) for k in ("alpha", "beta", "gamma"))
    a, b, c = lat["a"], lat["b"], lat["c"]
    g = np.array([
        [a * a, a * b * math.cos(ga), a * c * math.cos(be)],
        [a * b * math.cos(ga), b * b, b * c * math.cos(al)],
        [a * c * math.cos(be), b * c * math.cos(al), c * c],
    ])
    h = np.array(hkl, dtype=float)
    return 1.0 / math.sqrt(float(h @ np.linalg.inv(g) @ h))


def _bragg_d(two_theta: float, wavelength: float = CU) -> float:
    return wavelength / (2.0 * math.sin(math.radians(two_theta / 2.0)))


def _two_theta(d: float, wavelength: float = CU) -> float:
    return 2.0 * math.degrees(math.asin(wavelength / (2.0 * d)))


def _parse_hkl_triple(text: str) -> tuple[int, int, int]:
    vals = tuple(int(tok) for tok in text.split())
    if len(vals) != 3:
        raise AssertionError(f"bad hkl {text!r}")
    return vals  # type: ignore[return-value]


def _listed_hkls(hkl_field: str) -> list[tuple[int, int, int]]:
    """``"2 0 0"`` -> [(2,0,0)]; defensive for merged ``"2 0 0 / 1 1 1"`` -> [(2,0,0), (1,1,1)]."""
    return [_parse_hkl_triple(part) for part in hkl_field.split("/") if part.strip()]


def _overlap_hkls(meaning: str | None) -> list[tuple[int, int, int]]:
    """Coincident reflections recorded by the generator: ``... Unresolved overlap with (0 2 0), (1 1 1).``"""
    m = _OVERLAP_RE.search(meaning or "")
    if not m:
        return []
    return [_parse_hkl_triple(t) for t in _PAREN_HKL_RE.findall(m.group(1))]


def _peak_list_text(phase_id: str) -> str:
    rows = sorted((float(p["two_theta"]), float(p["relative_intensity"])) for p in _raw_phase(phase_id)["peaks"])
    top = max(rel for _, rel in rows)
    return f"# synthetic {phase_id} peak list\n" + "".join(f"{tt:.4f} {100.0 * rel / top:.2f}\n" for tt, rel in rows)


def _run_peak_list(phase_id: str, allowed: set[str], scope: str = "battery_curated", **kwargs):
    options = dict(
        source_name=f"synthetic_{phase_id}.txt", reference_path=DATA_DIR, input_kind="peak-list",
        library_scope=scope, allowed_elements=allowed, max_peak_count=40,
    )
    options.update(kwargs)
    return run_analysis_from_text(text=_peak_list_text(phase_id), **options)


def _card(phase_id: str, name: str, formula: str | None, peaks: list[tuple[float, float]], notes: str = "") -> dict:
    return {
        "phase_id": phase_id, "name": name, "formula": formula, "notes": notes,
        "peaks": [{"two_theta": tt, "relative_intensity": rel} for tt, rel in peaks],
    }


def _ids(phases: list[dict]) -> list[str]:
    return [p["phase_id"] for p in phases]


# Synthetic open-DB cards (ids are deliberately unlike any real COD/AMCSD/RRUFF id).
ANATASE = [(25.28, 100.0), (37.80, 20.0), (48.05, 35.0), (53.89, 20.0), (55.06, 19.0), (62.69, 14.0)]
RUTILE = [(27.45, 100.0), (36.09, 50.0), (41.25, 25.0), (54.32, 60.0), (56.64, 20.0)]
LLZO_CUBIC = [(16.88, 55.0), (25.79, 30.0), (27.81, 45.0), (30.83, 100.0), (34.42, 40.0), (35.24, 35.0)]
LLZO_TETRA = [(16.62, 30.0), (17.17, 45.0), (25.48, 35.0), (30.56, 100.0), (31.05, 70.0), (34.13, 30.0)]
LIOH = [(20.53, 60.0), (32.55, 100.0), (35.63, 40.0), (51.64, 30.0), (56.23, 25.0)]
LIOH_H2O = [(14.88, 60.0), (30.06, 100.0), (33.61, 45.0), (36.91, 30.0), (40.03, 20.0)]


# ----------------------------------------------------------------------------- 1. curated cards
class NextgenCuratedLibraryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.raw = _nextgen_raw()
        cls.raw_by_id = {p["phase_id"]: p for p in cls.raw["phases"]}
        phases, cls.sources = load_reference_library(DATA_DIR, CU, scope="battery_curated", exclude_jade_exports=True)
        cls.loaded = {p.phase_id: p for p in phases}

    def test_metadata_and_ids(self) -> None:
        ids = [p["phase_id"] for p in self.raw["phases"]]
        self.assertEqual(self.raw["metadata"]["phase_count"], 28)
        self.assertEqual(len(ids), 28)
        self.assertEqual(len(set(ids)), 28)
        self.assertEqual(set(ids), EXPECTED_IDS)
        self.assertIn("reference_library.nextgen_battery_curated.json", CURATED_LIBRARY_FILENAMES)
        self.assertIn(NEXTGEN_PATH.name, {Path(p).name.removesuffix(".gz") for p in self.sources})

    def test_all_phases_load_with_elements_and_normalised_intensity(self) -> None:
        for phase_id, raw in self.raw_by_id.items():
            with self.subTest(phase=phase_id):
                self.assertIn(phase_id, self.loaded)
                phase = self.loaded[phase_id]
                expected = extract_elements(raw["formula"], raw["name"])
                self.assertTrue(expected, msg=f"extract_elements({raw['formula']!r}) is empty")
                self.assertEqual(set(phase.elements), expected)
                self.assertTrue(set(phase.elements) <= set(FILTERABLE_ELEMENTS),
                                msg=sorted(set(phase.elements) - set(FILTERABLE_ELEMENTS)))
                self.assertGreaterEqual(len(phase.peaks), 5)
                self.assertEqual(len(phase.peaks), len(raw["peaks"]))
                self.assertEqual(max(p.relative_intensity for p in phase.peaks), 100.0)
                self.assertEqual(max(float(p["relative_intensity"]) for p in raw["peaks"]), 100.0)
                self.assertTrue(all(0.0 < p.relative_intensity <= 100.0 for p in phase.peaks))
                self.assertTrue(all(p.hkl for p in phase.peaks))
                tts = [float(p["two_theta"]) for p in raw["peaks"]]
                self.assertEqual(tts, sorted(tts))
                self.assertEqual(len({p["hkl"] for p in raw["peaks"]}), len(raw["peaks"]), msg="duplicate hkl")

    def test_match_case_element_sets(self) -> None:
        for phase_id, (allowed, expected) in MATCH_CASES.items():
            with self.subTest(phase=phase_id):
                self.assertEqual(set(self.loaded[phase_id].elements), expected)
                self.assertTrue(expected <= allowed, msg=sorted(expected - allowed))

    def test_notes_lattice_agrees_with_lattice_field(self) -> None:
        for phase_id, raw in self.raw_by_id.items():
            with self.subTest(phase=phase_id):
                lat = _lattice_from_notes(raw["notes"])
                stored = raw["lattice"]
                self.assertEqual(lat["system"], stored["system"])
                for key in ("a", "b", "c"):
                    self.assertAlmostEqual(lat[key], float(stored[key]), delta=6e-4, msg=key)
                for key in ("alpha", "beta", "gamma"):
                    self.assertAlmostEqual(lat[key], float(stored[key]), delta=6e-3, msg=key)

    def test_bragg_law_against_notes_lattice(self) -> None:
        for phase_id, raw in self.raw_by_id.items():
            lat = _lattice_from_notes(raw["notes"])
            for peak in raw["peaks"]:
                two_theta = float(peak["two_theta"])
                d_obs = _bragg_d(two_theta)
                listed = _listed_hkls(peak["hkl"])
                with self.subTest(phase=phase_id, two_theta=two_theta, hkl=peak["hkl"]):
                    self.assertTrue(listed)
                    # Every listed hkl (lead reflection; or each part of a merged "h k l / h k l" label).
                    for hkl in listed:
                        self.assertLessEqual(abs(d_obs - _d_hkl(hkl, lat)), BRAGG_D_TOL, msg=str(hkl))
                    # The lead reflection is Bragg-exact to the 4-d.p. rounding of two_theta.
                    self.assertLess(abs(_two_theta(_d_hkl(listed[0], lat)) - two_theta), 2e-3)
                    if peak.get("d_spacing") is not None:
                        self.assertAlmostEqual(float(peak["d_spacing"]), d_obs, delta=1e-3)
                    # Coincident reflections folded into this line (MERGE_WINDOW) must be genuinely close.
                    for hkl in _overlap_hkls(peak.get("meaning")):
                        self.assertLessEqual(abs(d_obs - _d_hkl(hkl, lat)), BRAGG_D_TOL, msg=f"overlap {hkl}")
                        self.assertLess(abs(_two_theta(_d_hkl(hkl, lat)) - two_theta), 2.0 * MERGE_WINDOW,
                                        msg=f"overlap {hkl}")

    def test_loaded_d_spacing_matches_bragg(self) -> None:
        for phase_id in EXPECTED_IDS:
            for peak in self.loaded[phase_id].peaks:
                with self.subTest(phase=phase_id, two_theta=peak.two_theta):
                    self.assertIsNotNone(peak.d_spacing)
                    self.assertAlmostEqual(peak.d_spacing, _bragg_d(peak.two_theta), delta=1e-4)


# ----------------------------------------------------------------------------- 2. no curated duplicates
class CuratedCrossKeyUniquenessTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        # Unique curated phases: one card per phase_id (richest wins, mirroring load_reference_library).
        by_id: dict[str, tuple[dict, str]] = {}
        for name in CURATED_LIBRARY_FILENAMES:
            path = DATA_DIR / name
            if not path.exists():
                continue
            for phase in json.loads(path.read_text(encoding="utf-8")).get("phases", []):
                prev = by_id.get(phase["phase_id"])
                if prev is None or len(phase.get("peaks") or []) >= len(prev[0].get("peaks") or []):
                    by_id[phase["phase_id"]] = (phase, name)
        cls.by_id = by_id

    def test_quartz_duplicate_removed(self) -> None:
        self.assertNotIn("curated_sio2_quartz", self.by_id)
        data = json.loads((DATA_DIR / "reference_library.chalcogenide_oxide_curated.json").read_text(encoding="utf-8"))
        ids = [p["phase_id"] for p in data["phases"]]
        self.assertNotIn("curated_sio2_quartz", ids)
        self.assertEqual(data["metadata"]["phase_count"], 81)
        self.assertEqual(len(ids), 81)

    def test_no_duplicate_cross_db_key_in_curated_set(self) -> None:
        seen: dict[tuple, str] = {}
        collisions: list[str] = []
        for phase_id, (phase, fname) in sorted(self.by_id.items()):
            key = dedup.cross_db_key(phase)
            if key is None:
                continue
            if key in seen:
                collisions.append(f"{seen[key]} <-> {phase_id} ({fname})")
            else:
                seen[key] = phase_id
        self.assertEqual(collisions, [])

    def test_nextgen_cards_have_unique_cross_keys(self) -> None:
        keys = [dedup.cross_db_key(p) for p in _nextgen_raw()["phases"]]
        self.assertTrue(all(k is not None for k in keys))
        self.assertEqual(len(keys), len(set(keys)))

    def test_curated_polymorphs_stay_distinct(self) -> None:
        for first, second in (("zro2_monoclinic", "zro2_tetragonal"), ("tio2_anatase", "tio2_rutile")):
            with self.subTest(pair=(first, second)):
                self.assertIn(first, self.by_id)
                self.assertIn(second, self.by_id)
                a, b = self.by_id[first][0], self.by_id[second][0]
                self.assertEqual(dedup.normalize_formula(a["formula"]), dedup.normalize_formula(b["formula"]))
                self.assertIsNotNone(dedup.cross_db_key(a))
                self.assertNotEqual(dedup.cross_db_key(a), dedup.cross_db_key(b))
                self.assertNotEqual(dedup.intra_file_key(a), dedup.intra_file_key(b))


# ----------------------------------------------------------------------------- 3. synthetic matching
class NextgenMatchingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.reports = {phase_id: _run_peak_list(phase_id, allowed) for phase_id, (allowed, _) in MATCH_CASES.items()}

    def test_rank_one_phase(self) -> None:
        for phase_id, report in self.reports.items():
            with self.subTest(phase=phase_id):
                ids = [pm.phase.phase_id for pm in report.phase_matches]
                self.assertTrue(ids, msg=f"{phase_id}: no candidates")
                self.assertEqual(ids[0], phase_id, msg=ids[:5])
                top = report.phase_matches[0]
                self.assertTrue(top.strongest_ref_matched)
                self.assertGreater(top.coverage, 0.8)
                allowed = MATCH_CASES[phase_id][0]
                for pm in report.phase_matches:
                    self.assertTrue(set(pm.phase.elements) <= allowed, msg=pm.phase.phase_id)

    def test_argyrodite_halide_and_p2_variants_rank_below(self) -> None:
        lpscl = [pm.phase.phase_id for pm in self.reports["sse_lpscl_argyrodite"].phase_matches]
        if "sse_lpsbr_argyrodite" in lpscl:
            self.assertGreater(lpscl.index("sse_lpsbr_argyrodite"), 0)
        p2 = [pm.phase.phase_id for pm in self.reports["sib_p2_nnm"].phase_matches]
        if "sib_p2_nfm" in p2:
            self.assertGreater(p2.index("sib_p2_nfm"), 0)

    def test_lmfp_olivine_diagnostics(self) -> None:
        report = self.reports["lmfp64_olivine"]
        lfp = report.metadata["battery_diagnostics"]["lfp"]
        self.assertIs(lfp["detected"], True)
        self.assertEqual(lfp["phase_state"], "olivine_lmfp")
        self.assertIs(lfp["is_lmfp"], True)
        self.assertEqual(lfp["source"], "primary")
        self.assertIs(lfp["two_phase_fp_detected"], False)
        lat = lfp["lattice"]
        self.assertIsNotNone(lat)
        self.assertAlmostEqual(lat["a_angstrom"], 10.402, delta=0.03)
        self.assertAlmostEqual(lat["b_angstrom"], 6.062, delta=0.03)
        self.assertAlmostEqual(lat["c_angstrom"], 4.723, delta=0.03)
        json.dumps(report.metadata["battery_diagnostics"])

    def test_non_olivine_primaries_have_no_lfp_state(self) -> None:
        for phase_id in ("ncm90_layered", "sib_nvp_nasicon", "sse_llzo_cubic"):
            with self.subTest(phase=phase_id):
                lfp = self.reports[phase_id].metadata["battery_diagnostics"]["lfp"]
                self.assertIs(lfp["detected"], False)


class NextgenMatchingAllScopeTest(unittest.TestCase):
    """Same synthetic lists against the full open library (MP + COD + AMCSD + RRUFF) with the UI presets."""

    def test_rank_one_in_all_scope(self) -> None:
        for phase_id, allowed in (("sse_llzo_cubic", SSE), ("sib_nvp_nasicon", SIB)):
            with self.subTest(phase=phase_id):
                report = _run_peak_list(phase_id, allowed, scope="all")
                ids = [pm.phase.phase_id for pm in report.phase_matches]
                self.assertTrue(ids)
                self.assertEqual(ids[0], phase_id, msg=ids[:5])


# ----------------------------------------------------------------------------- 4. de-duplication script
class NormalizeFormulaTest(unittest.TestCase):
    def test_order_and_z_independent(self) -> None:
        self.assertEqual(dedup.normalize_formula("SiO2"), dedup.normalize_formula("O2 Si"))
        self.assertEqual(dedup.normalize_formula("SiO2"), dedup.normalize_formula("Si2O4"))
        self.assertEqual(dedup.normalize_formula("TiO2"), dedup.normalize_formula("O2Ti"))
        self.assertEqual(dedup.normalize_formula("Na3V2(PO4)3"), dedup.normalize_formula("Na3V2P3O12"))

    def test_distinct_compositions(self) -> None:
        self.assertNotEqual(dedup.normalize_formula("LiOH"), dedup.normalize_formula("LiOH·H2O"))
        self.assertNotEqual(dedup.normalize_formula("Fe2O3"), dedup.normalize_formula("Fe3O4"))
        self.assertEqual(dedup.normalize_formula("LiOH·H2O"), dedup.normalize_formula("LiOH*H2O"))
        self.assertEqual(dedup.normalize_formula("CuSO4*5H2O"), dedup.normalize_formula("CuS O9 H10"))

    def test_empty_and_unparseable(self) -> None:
        self.assertEqual(dedup.normalize_formula(None), "")
        self.assertEqual(dedup.normalize_formula("   "), "")
        self.assertEqual(dedup.normalize_formula("Foo bar-1"), "Foobar-1")


class CrossKeyTest(unittest.TestCase):
    def test_polymorphs_do_not_collide(self) -> None:
        pairs = (
            (_card("zz_synth_a", "Anatase", "TiO2", ANATASE), _card("zz_synth_r", "Rutile", "TiO2", RUTILE)),
            (_card("zz_synth_lc", "LLZO cubic", "Li7La3Zr2O12", LLZO_CUBIC),
             _card("zz_synth_lt", "LLZO tetragonal", "Li7La3Zr2O12", LLZO_TETRA)),
            (_card("zz_synth_h", "Lithium hydroxide", "LiOH", LIOH),
             _card("zz_synth_hh", "Lithium hydroxide", "LiOH·H2O", LIOH_H2O)),
        )
        for first, second in pairs:
            with self.subTest(pair=(first["name"], second["name"])):
                self.assertIsNotNone(dedup.cross_db_key(first))
                self.assertNotEqual(dedup.cross_db_key(first), dedup.cross_db_key(second))
                self.assertNotEqual(dedup.intra_file_key(first), dedup.intra_file_key(second))
                keys = dedup.collect_cross_keys([first, second])
                self.assertEqual(len(keys), 2)

    def test_key_requires_formula_and_three_peaks(self) -> None:
        self.assertIsNone(dedup.cross_db_key(_card("zz_synth_nf", "Anatase", "", ANATASE)))
        self.assertIsNone(dedup.cross_db_key(_card("zz_synth_nn", "Anatase", None, ANATASE)))
        self.assertIsNone(dedup.cross_db_key(_card("zz_synth_sp", "Anatase", "TiO2", ANATASE[:2])))
        self.assertEqual(dedup.collect_cross_keys([_card("zz_synth_nf", "Anatase", "", ANATASE)]), set())

    def test_key_is_robust_to_formula_order_and_weak_lines(self) -> None:
        base = _card("zz_synth_1", "Anatase", "TiO2", ANATASE)
        reordered = _card("zz_synth_2", "TiO2 anatase", "O2 Ti", ANATASE + [(70.3, 3.0), (75.0, 2.0)])
        self.assertEqual(dedup.cross_db_key(base), dedup.cross_db_key(reordered))


class CleanFileEntriesTest(unittest.TestCase):
    def test_polymorphs_all_kept(self) -> None:
        phases = [
            _card("zz_synth_a", "Anatase", "TiO2", ANATASE),
            _card("zz_synth_r", "Rutile", "TiO2", RUTILE),
            _card("zz_synth_lc", "LLZO", "Li7La3Zr2O12", LLZO_CUBIC),
            _card("zz_synth_lt", "LLZO", "Li7La3Zr2O12", LLZO_TETRA),
            _card("zz_synth_h", "Lithium hydroxide", "LiOH", LIOH),
            _card("zz_synth_hh", "Lithium hydroxide", "LiOH·H2O", LIOH_H2O),
        ]
        result = dedup.clean_file_entries(phases)
        self.assertEqual(_ids(result.kept), _ids(phases))
        self.assertEqual(result.dropped, [])
        # Higher-priority anatase only removes the anatase copy, never its polymorph.
        higher = dedup.collect_cross_keys([_card("cur_a", "Anatase (curated)", "TiO2", ANATASE)])
        result = dedup.clean_file_entries(phases, higher)
        self.assertEqual(_ids(result.dropped), ["zz_synth_a"])
        self.assertEqual(result.dropped[0]["reason"], "cross-db")
        self.assertIn("zz_synth_r", _ids(result.kept))

    def test_intra_file_repeats_collapse_to_richest(self) -> None:
        phases = [
            _card("zz_synth_q1", "Rutile", "TiO2", RUTILE[:4]),
            _card("zz_synth_other", "Anatase", "TiO2", ANATASE),
            _card("zz_synth_q2", "Rutile", "TiO2", RUTILE + [(62.75, 9.0), (69.0, 8.0)]),
            _card("zz_synth_q3", "Rutile", "TiO2", RUTILE),
        ]
        snapshot = copy.deepcopy(phases)
        result = dedup.clean_file_entries(phases)
        self.assertEqual(phases, snapshot, msg="input must not be mutated")
        self.assertEqual(_ids(result.kept), ["zz_synth_other", "zz_synth_q2"])
        self.assertEqual(result.dropped_intra, 2)
        self.assertEqual(result.dropped_cross, 0)
        self.assertEqual({d["phase_id"] for d in result.dropped}, {"zz_synth_q1", "zz_synth_q3"})
        self.assertTrue(all(d["kept_by"] == "zz_synth_q2" and d["reason"] == "intra-file" for d in result.dropped))

    def test_richness_tie_break_notes_then_phase_id(self) -> None:
        phases = [
            _card("zz_synth_b", "Rutile", "TiO2", RUTILE, notes="short"),
            _card("zz_synth_c", "Rutile", "TiO2", RUTILE, notes="a much longer descriptive note"),
            _card("zz_synth_a", "Rutile", "TiO2", RUTILE, notes="short"),
        ]
        self.assertEqual(_ids(dedup.clean_file_entries(phases).kept), ["zz_synth_c"])
        same = [_card("zz_synth_y", "Rutile", "TiO2", RUTILE), _card("zz_synth_x", "Rutile", "TiO2", RUTILE)]
        self.assertEqual(_ids(dedup.clean_file_entries(same).kept), ["zz_synth_x"])

    def test_protected_ids_never_dropped(self) -> None:
        phases = [
            _card("zz_synth_rich", "Rutile", "TiO2", RUTILE + [(62.75, 9.0)]),
            _card("zz_synth_keepme", "Rutile", "TiO2", RUTILE[:4]),
            _card("zz_synth_poor", "Rutile", "TiO2", RUTILE[:4]),
        ]
        result = dedup.clean_file_entries(phases, protected_ids={"zz_synth_keepme"})
        self.assertEqual(_ids(result.kept), ["zz_synth_rich", "zz_synth_keepme"])
        self.assertEqual(_ids(result.dropped), ["zz_synth_poor"])
        # Protected entries also survive a cross-DB hit.
        higher = dedup.collect_cross_keys([_card("cur_r", "Rutile (curated)", "TiO2", RUTILE)])
        result = dedup.clean_file_entries(phases, higher, protected_ids={"zz_synth_keepme"})
        self.assertIn("zz_synth_keepme", _ids(result.kept))
        self.assertNotIn("zz_synth_rich", _ids(result.kept))
        self.assertNotIn("zz_synth_poor", _ids(result.kept))

    def test_cross_db_priority(self) -> None:
        curated = [
            _card("cur_anatase", "Anatase", "TiO2", ANATASE),
            _card("cur_llzo_c", "Cubic LLZO", "Li7La3Zr2O12", LLZO_CUBIC),
            _card("cur_lioh_h2o", "LiOH monohydrate", "LiOH·H2O", LIOH_H2O),
        ]
        higher = dedup.collect_cross_keys(curated)
        self.assertEqual(len(higher), 3)
        lower = [
            _card("zz_synth_ana", "TiO2 (anatase, COD)", "O2 Ti", [(tt, rel * 0.9) for tt, rel in ANATASE]),
            _card("zz_synth_rut", "TiO2 (rutile, COD)", "TiO2", RUTILE),
            _card("zz_synth_llzo_c", "Li7La3Zr2O12", "Li7La3Zr2O12", LLZO_CUBIC),
            _card("zz_synth_llzo_t", "Li7La3Zr2O12", "Li7La3Zr2O12", LLZO_TETRA),
            _card("zz_synth_lioh", "LiOH", "LiOH", LIOH),
            _card("zz_synth_noformula", "Anatase", "", ANATASE),
            _card("zz_synth_sparse", "Anatase", "TiO2", ANATASE[:2]),
        ]
        result = dedup.clean_file_entries(lower, higher)
        self.assertEqual(sorted(_ids(result.dropped)), ["zz_synth_ana", "zz_synth_llzo_c"])
        self.assertTrue(all(d["reason"] == "cross-db" for d in result.dropped))
        self.assertEqual(result.dropped_cross, 2)
        self.assertEqual(result.dropped_intra, 0)
        self.assertEqual(
            _ids(result.kept),
            ["zz_synth_rut", "zz_synth_llzo_t", "zz_synth_lioh", "zz_synth_noformula", "zz_synth_sparse"],
        )
        # Cascading priority: keys of the surviving file feed the next (lower) file.
        higher |= dedup.collect_cross_keys(result.kept)
        rruff = [_card("zz_synth_rruff_rut", "Rutile", "TiO2", RUTILE),
                 _card("zz_synth_rruff_lioh", "Lithium hydroxide", "LiOH", LIOH)]
        self.assertEqual(dedup.clean_file_entries(rruff, higher).kept, [])

    def test_sparse_cards_only_collapse_on_exact_repeat(self) -> None:
        phases = [
            _card("zz_synth_s1", "Mystery", "XYZ", [(30.0, 100.0), (40.0, 50.0)]),
            _card("zz_synth_s2", "Mystery", "XYZ", [(30.0, 100.0), (40.0, 50.0)], notes="longer"),
            _card("zz_synth_s3", "Mystery", "XYZ", [(30.0, 100.0), (40.1, 50.0)]),
        ]
        result = dedup.clean_file_entries(phases)
        self.assertEqual(_ids(result.kept), ["zz_synth_s2", "zz_synth_s3"])
        self.assertEqual(_ids(result.dropped), ["zz_synth_s1"])


# ----------------------------------------------------------------------------- 5. presets / i18n
class PresetAndI18nTest(unittest.TestCase):
    def test_sse_sib_presets(self) -> None:
        self.assertIn("sse", ELEMENT_PRESETS)
        self.assertIn("sib", ELEMENT_PRESETS)
        for key in ("sse", "sib"):
            with self.subTest(preset=key):
                values = ELEMENT_PRESETS[key]
                self.assertIsInstance(values, list)
                self.assertTrue(values)
                self.assertEqual(len(values), len(set(values)), msg="duplicate elements")
                self.assertTrue(set(values) <= set(FILTERABLE_ELEMENTS), msg=sorted(set(values) - set(FILTERABLE_ELEMENTS)))
        self.assertEqual(list(ELEMENT_PRESETS)[-1], "custom")
        self.assertIsNone(ELEMENT_PRESETS["custom"])

    def test_preset_covers_nextgen_family(self) -> None:
        cards = {p["phase_id"]: extract_elements(p["formula"], p["name"]) for p in _nextgen_raw()["phases"]}
        # NZSP (Na3Zr2Si2PO12) needs Si, which the SSE preset does not offer; it is reachable via "custom".
        for phase_id, els in cards.items():
            if phase_id.startswith("sse_") and phase_id != "sse_nzsp_nasicon":
                with self.subTest(phase=phase_id, preset="sse"):
                    self.assertTrue(els <= SSE, msg=sorted(els - SSE))
            if phase_id.startswith("sib_"):
                with self.subTest(phase=phase_id, preset="sib"):
                    self.assertTrue(els <= SIB, msg=sorted(els - SIB))

    def test_ko_en_parity_and_chem_labels(self) -> None:
        self.assertEqual(set(TRANSLATIONS["ko"]), set(TRANSLATIONS["en"]))
        for lang in ("ko", "en"):
            for key in ("chem_sse", "chem_sib"):
                with self.subTest(lang=lang, key=key):
                    self.assertIn(key, TRANSLATIONS[lang])
                    self.assertTrue(str(TRANSLATIONS[lang][key]).strip())
            for preset in ELEMENT_PRESETS:
                with self.subTest(lang=lang, preset=preset):
                    self.assertIn(f"chem_{preset}", TRANSLATIONS[lang])
        self.assertIn("SSE", TRANSLATIONS["en"]["chem_sse"])
        self.assertIn("SIB", TRANSLATIONS["en"]["chem_sib"])

    def test_app_cache_schema_bumped(self) -> None:
        self.assertIn('_schema: str = "v10"', APP_PATH.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
