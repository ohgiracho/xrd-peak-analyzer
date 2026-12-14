"""LMR honeycomb superlattice + olivine LFP / FePO4 / LMFP diagnostics, reports and i18n wiring."""
from __future__ import annotations

import json
import math
from pathlib import Path
import unittest

import numpy as np

from xrd_analyzer.analysis import run_analysis_from_text
from xrd_analyzer.battery_metrics import analyze_layered_oxide
from xrd_analyzer.reference_db import load_reference_library
from xrd_analyzer.reporting import format_report
from xrd_analyzer.view_model import build_dashboard_view_model, export_html_report
from xrd_analyzer.web_i18n import TRANSLATIONS, t


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
EXAMPLES_DIR = PROJECT_ROOT / "examples"
EXTENDED_PATH = DATA_DIR / "reference_library.battery_extended.json"
CU = 1.5406

NCM_ELEMENTS = {"Li", "Ni", "Co", "Mn", "O"}
LFP_ELEMENTS = {"Li", "Fe", "P", "O"}
GRID = np.round(np.arange(10.0, 90.0 + 1e-9, 0.02), 4)

# Lattice constants quoted in the card notes (hexagonal R-3m host / C2/m superlattice / Pnma).
NEW_PHASES: dict[str, dict[str, tuple[float, ...]]] = {
    "lmr_ncm_olo": {"hex": (2.852, 14.235), "mono": (4.9292, 8.5315, 5.0251, 109.337)},
    "lmr_nm_cofree": {"hex": (2.862, 14.255), "mono": (4.9404, 8.5509, 5.0365, 109.337)},
    "li2mno3_monoclinic": {"mono": (4.929, 8.532, 5.025, 109.34)},
    "fepo4_heterosite": {"orth": (9.814, 5.789, 4.782)},
}

NEW_I18N_KEYS = (
    "ro_superlattice_on", "h_superlattice", "superlattice_metric_label", "superlattice_help",
    "superlattice_detected_note", "superlattice_not_detected_note", "superlattice_src_detected_peak",
    "superlattice_src_profile_window", "ro_lfp_label", "ro_lfp_state_pure_lfp", "ro_lfp_state_two_phase_lfp_fp",
    "ro_lfp_state_delithiated_fp", "ro_lfp_state_olivine_lmfp", "ro_lfp_state_other_olivine", "h_lfp",
    "lfp_ratio_label", "lfp_volume_label", "lfp_phase_state_label", "lfp_help_ratio", "lfp_help_vol",
    "lfp_lattice_bullet", "lfp_peaks_note", "lfp_pure_ok", "lfp_two_phase_warn", "lfp_delithiated_note",
    "lfp_lmfp_note", "lfp_impurity_hints",
)


# ----------------------------------------------------------------------------- helpers
def _card_peaks(phase_id: str) -> list[dict]:
    data = json.loads(EXTENDED_PATH.read_text(encoding="utf-8"))
    phase = next(p for p in data["phases"] if p["phase_id"] == phase_id)
    return phase["peaks"]


def _hkl(text: str) -> tuple[int, int, int]:
    h, k, l = (int(tok) for tok in text.split())
    return h, k, l


def _d_hex(hkl: tuple[int, int, int], a: float, c: float) -> float:
    h, k, l = hkl
    return 1.0 / math.sqrt(4.0 / 3.0 * (h * h + h * k + k * k) / a ** 2 + l * l / c ** 2)


def _d_mono(hkl: tuple[int, int, int], a: float, b: float, c: float, beta_deg: float) -> float:
    h, k, l = hkl
    beta = math.radians(beta_deg)
    s2 = math.sin(beta) ** 2
    inv = (h * h / a ** 2 + k * k * s2 / b ** 2 + l * l / c ** 2 - 2.0 * h * l * math.cos(beta) / (a * c)) / s2
    return 1.0 / math.sqrt(inv)


def _d_orth(hkl: tuple[int, int, int], a: float, b: float, c: float) -> float:
    h, k, l = hkl
    return 1.0 / math.sqrt((h / a) ** 2 + (k / b) ** 2 + (l / c) ** 2)


def _bragg_d(two_theta: float, wavelength: float = CU) -> float:
    return wavelength / (2.0 * math.sin(math.radians(two_theta / 2.0)))


def _gauss(x: np.ndarray, center: float, fwhm: float) -> np.ndarray:
    return np.exp(-4.0 * np.log(2.0) * (x - center) ** 2 / fwhm ** 2)


def _lmr_host_peaks() -> list[tuple[float, float]]:
    """LMR-NCM R-3m host reflections (the 20-25 deg C2/m superlattice lines are added separately)."""
    return [
        (float(p["two_theta"]), float(p["relative_intensity"]))
        for p in _card_peaks("lmr_ncm_olo")
        if not 20.0 <= float(p["two_theta"]) <= 25.0
    ]


def _lmr_profile(
    superlattice: tuple[tuple[float, float], ...],
    seed: int,
    background: float = 200.0,
    amplitude: float = 20000.0,
    fwhm: float = 0.12,
    sl_fwhm: float = 0.35,
) -> np.ndarray:
    lam = np.full_like(GRID, background, dtype=float)
    for two_theta, rel in _lmr_host_peaks():
        lam += amplitude * rel / 100.0 * _gauss(GRID, two_theta, fwhm)
    for two_theta, rel in superlattice:
        lam += amplitude * rel / 100.0 * _gauss(GRID, two_theta, sl_fwhm)
    return np.random.default_rng(seed).poisson(lam).astype(float)


def _profile_text(y: np.ndarray) -> str:
    return "# synthetic LMR profile\n" + "".join(f"{a:.4f} {b:.6g}\n" for a, b in zip(GRID, y))


def _run_profile(y: np.ndarray, **kwargs):
    options = dict(
        source_name="synthetic_lmr.xy", reference_path=DATA_DIR, input_kind="profile",
        library_scope="battery_curated", allowed_elements=NCM_ELEMENTS,
    )
    options.update(kwargs)
    return run_analysis_from_text(text=_profile_text(y), **options)


def _merge_close(peaks: list[tuple[float, float]], window: float = 0.12) -> list[tuple[float, float]]:
    """Merge reflections closer than ``window`` (an instrument would not resolve them)."""
    groups: list[list[tuple[float, float]]] = []
    for two_theta, rel in sorted(peaks):
        if groups and two_theta - groups[-1][-1][0] <= window:
            groups[-1].append((two_theta, rel))
        else:
            groups.append([(two_theta, rel)])
    merged = []
    for group in groups:
        total = sum(rel for _, rel in group)
        merged.append((sum(tt * rel for tt, rel in group) / total, total))
    return merged


def _phase_peaks(phase_id: str, scale: float = 1.0) -> list[tuple[float, float]]:
    return _merge_close([(float(p["two_theta"]), float(p["relative_intensity"]) * scale)
                         for p in _card_peaks(phase_id)])


def _peak_list_text(*components: list[tuple[float, float]]) -> str:
    rows = sorted(peak for comp in components for peak in comp)
    top = max(rel for _, rel in rows)
    return "# synthetic olivine peak list\n" + "".join(f"{tt:.4f} {100.0 * rel / top:.2f}\n" for tt, rel in rows)


def _run_peak_list(text: str, **kwargs):
    options = dict(
        source_name="synthetic_lfp.txt", reference_path=DATA_DIR, input_kind="peak-list",
        library_scope="battery_curated", allowed_elements=LFP_ELEMENTS, max_peak_count=40,
    )
    options.update(kwargs)
    return run_analysis_from_text(text=text, **options)


# Fe2P (P-62m, a = 5.865, c = 3.456 A): (111), (201), (210) Cu Kalpha1 reflections.
FE2P_PEAKS = [(40.35, 15.0), (44.22, 10.0), (47.31, 7.0)]


# ----------------------------------------------------------------------------- 1. new cards
class NewReferencePhasesTest(unittest.TestCase):
    def test_extended_library_metadata(self) -> None:
        data = json.loads(EXTENDED_PATH.read_text(encoding="utf-8"))
        ids = [p["phase_id"] for p in data["phases"]]
        self.assertEqual(data["metadata"]["phase_count"], 16)
        self.assertEqual(len(ids), 16)
        self.assertEqual(len(ids), len(set(ids)))
        for phase_id in NEW_PHASES:
            self.assertIn(phase_id, ids)

    def test_new_phases_load_through_reference_db(self) -> None:
        phases, _ = load_reference_library(DATA_DIR, CU, scope="battery_curated", exclude_jade_exports=True)
        by_id = {p.phase_id: p for p in phases}
        for phase_id in NEW_PHASES:
            with self.subTest(phase=phase_id):
                self.assertIn(phase_id, by_id)
                phase = by_id[phase_id]
                self.assertGreaterEqual(len(phase.peaks), 10)
                self.assertTrue(all(p.hkl for p in phase.peaks))
                self.assertAlmostEqual(max(p.relative_intensity for p in phase.peaks), 100.0)
                for peak in phase.peaks:
                    if peak.d_spacing is not None:
                        self.assertAlmostEqual(peak.d_spacing, _bragg_d(peak.two_theta), delta=0.005)

    def test_bragg_law_against_card_lattices(self) -> None:
        for phase_id, cells in NEW_PHASES.items():
            for peak in _card_peaks(phase_id):
                two_theta = float(peak["two_theta"])
                hkl = _hkl(peak["hkl"])
                if "orth" in cells:
                    d_calc = _d_orth(hkl, *cells["orth"])
                elif "hex" in cells and not 20.0 <= two_theta <= 25.0:
                    d_calc = _d_hex(hkl, *cells["hex"])
                else:
                    d_calc = _d_mono(hkl, *cells["mono"])
                with self.subTest(phase=phase_id, two_theta=two_theta, hkl=peak["hkl"]):
                    self.assertLess(abs(d_calc - _bragg_d(two_theta)), 0.015)

    def test_lmr_cards_keep_superlattice_minor(self) -> None:
        for phase_id in ("lmr_ncm_olo", "lmr_nm_cofree"):
            sl = [p for p in _card_peaks(phase_id) if 20.0 <= p["two_theta"] <= 25.0]
            self.assertEqual(len(sl), 3, msg=phase_id)
            self.assertTrue(all(p["relative_intensity"] < 20.0 for p in sl), msg=phase_id)


# ----------------------------------------------------------------------------- 2. LMR superlattice
class LmrSuperlatticeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.y_lmr = _lmr_profile(((20.80, 4.5), (21.75, 3.0)), seed=21)
        cls.reports = {
            mode: _run_profile(cls.y_lmr, completeness_mode=mode) for mode in ("balanced", "strict")
        }
        cls.y_weak = _lmr_profile(((20.80, 3.5),), seed=22, sl_fwhm=0.40)
        cls.weak = _run_profile(cls.y_weak, completeness_mode="balanced")

    def test_lmr_matched_and_superlattice_detected(self) -> None:
        for mode, report in self.reports.items():
            with self.subTest(mode=mode):
                ids = [pm.phase.phase_id for pm in report.phase_matches]
                self.assertTrue(ids, msg=f"{mode}: no candidates")
                self.assertEqual(ids[0], "lmr_ncm_olo", msg=f"{mode}: {ids}")
                diag = report.metadata["battery_diagnostics"]
                self.assertIs(diag["detected"], True)
                self.assertIs(diag["is_layered_match"], True)
                self.assertIs(diag["is_lmr_match"], True)
                self.assertIs(diag["is_li2mno3"], False)
                sl = diag["superlattice"]
                self.assertIs(sl["detected"], True, msg=sl.get("note"))
                self.assertIn(sl["source"], ("detected_peak", "profile_window"))
                self.assertAlmostEqual(sl["peak_two_theta"], 20.80, delta=0.3)
                self.assertAlmostEqual(sl["d_spacing"], _bragg_d(sl["peak_two_theta"]), delta=0.002)
                self.assertIsNotNone(sl["i_super_over_003_pct"])
                self.assertGreater(sl["i_super_over_003_pct"], 1.5)
                self.assertLess(sl["i_super_over_003_pct"], 10.0)
                # The C2/m lines must not enter the hexagonal host fit.
                lat = diag["lattice"]
                self.assertIsNotNone(lat)
                self.assertAlmostEqual(lat["a_angstrom"], 2.852, delta=0.01)
                self.assertAlmostEqual(lat["c_angstrom"], 14.235, delta=0.05)
                self.assertIs(diag["lfp"]["detected"], False)

    def test_weak_hump_below_peak_threshold_found_on_profile(self) -> None:
        params = self.weak.metadata["analysis_params"]
        self.assertEqual(params["min_relative_intensity"], 5.0)
        in_window = [p for p in self.weak.detected_peaks if 20.0 <= p.two_theta <= 25.5]
        self.assertEqual(in_window, [], msg=f"hump should stay below 5 %: {[p.two_theta for p in in_window]}")
        diag = self.weak.metadata["battery_diagnostics"]
        self.assertIs(diag["detected"], True)
        sl = diag["superlattice"]
        self.assertIs(sl["detected"], True, msg=sl.get("note"))
        self.assertEqual(sl["source"], "profile_window")
        self.assertAlmostEqual(sl["peak_two_theta"], 20.80, delta=0.3)
        self.assertIsNotNone(sl["snr"])
        self.assertGreater(sl["snr"], 3.0)

    def test_ncm622_demo_has_no_false_superlattice(self) -> None:
        report = run_analysis_from_text(
            text=(EXAMPLES_DIR / "demo_ncm622_pristine.txt").read_text(encoding="utf-8"),
            source_name="demo_ncm622_pristine.txt", reference_path=DATA_DIR,
            library_scope="battery_curated", allowed_elements=NCM_ELEMENTS,
        )
        diag = report.metadata["battery_diagnostics"]
        self.assertIs(diag["detected"], True)
        self.assertIs(diag["is_lmr_match"], False)
        self.assertIs(diag["superlattice"]["detected"], False, msg=diag["superlattice"].get("note"))
        self.assertIsNone(diag["superlattice"]["source"])
        self.assertNotIn("LMR honeycomb superlattice", format_report(report))
        self.assertNotIn("LMR honeycomb superlattice", export_html_report(report))

    def test_host_without_superlattice_is_not_flagged(self) -> None:
        report = _run_profile(_lmr_profile((), seed=23), completeness_mode="balanced")
        diag = report.metadata["battery_diagnostics"]
        self.assertIs(diag["superlattice"]["detected"], False, msg=diag["superlattice"].get("note"))
        if diag.get("is_lmr_match"):
            self.assertIn("not resolved", format_report(report))
            self.assertIn("not resolved", export_html_report(report))

    def test_reports_and_json(self) -> None:
        report = self.reports["balanced"]
        text = format_report(report)
        self.assertIn("Battery diagnostics:", text)
        self.assertIn("LMR honeycomb superlattice (20-25 deg): detected at", text)
        self.assertIn("I/I(003) =", text)
        page = export_html_report(report)
        self.assertIn("LMR honeycomb superlattice", page)
        self.assertIn("Layered I(003)/I(104)", page)
        self.assertNotIn("Olivine LFP / LMFP Structural Diagnostics", page)
        for rep in (report, self.reports["strict"], self.weak):
            json.dumps(analyze_layered_oxide(rep))
            json.dumps(rep.metadata["battery_diagnostics"])
        vm = build_dashboard_view_model(report)
        self.assertTrue(vm["battery_diagnostics"]["superlattice"]["detected"])


# ----------------------------------------------------------------------------- 3. olivine LFP
class OlivineLfpTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.lfp_peaks = _phase_peaks("lifepo4_olivine")
        cls.pure = _run_peak_list(_peak_list_text(cls.lfp_peaks))
        cls.two_phase = _run_peak_list(
            _peak_list_text(cls.lfp_peaks, _phase_peaks("fepo4_heterosite", scale=0.45))
        )
        cls.fe2p = _run_peak_list(_peak_list_text(cls.lfp_peaks, FE2P_PEAKS))

    def test_pure_lfp_state_and_lattice(self) -> None:
        self.assertEqual(self.pure.phase_matches[0].phase.phase_id, "lifepo4_olivine",
                         msg=[pm.phase.phase_id for pm in self.pure.phase_matches])
        diag = self.pure.metadata["battery_diagnostics"]
        self.assertIs(diag["detected"], False, msg="olivine primary must not be reported as a layered oxide")
        lfp = diag["lfp"]
        self.assertIs(lfp["detected"], True)
        self.assertEqual(lfp["source"], "primary")
        self.assertEqual(lfp["olivine_phase"], "LiFePO4-olivine")
        self.assertEqual(lfp["phase_state"], "pure_lfp")
        self.assertIs(lfp["two_phase_fp_detected"], False)
        self.assertIs(lfp["is_lmfp"], False)
        lat = lfp["lattice"]
        self.assertIsNotNone(lat)
        self.assertAlmostEqual(lat["a_angstrom"], 10.33, delta=0.03)
        self.assertAlmostEqual(lat["b_angstrom"], 6.01, delta=0.03)
        self.assertAlmostEqual(lat["c_angstrom"], 4.69, delta=0.03)
        self.assertAlmostEqual(lat["volume_a3"], 291.0, delta=2.0)
        self.assertGreaterEqual(lat["reflections_used"], 4)
        self.assertIsNotNone(lfp["i020_i200_ratio"])
        self.assertGreater(lfp["i020_i200_ratio"], 0.0)
        self.assertAlmostEqual(lfp["peak_020_two_theta"], 29.73, delta=0.15)
        self.assertAlmostEqual(lfp["peak_200_two_theta"], 17.16, delta=0.15)
        self.assertNotIn("Fe2P", lfp["impurity_hints"])

    def test_two_phase_lfp_fp(self) -> None:
        self.assertEqual(self.two_phase.phase_matches[0].phase.phase_id, "lifepo4_olivine",
                         msg=[pm.phase.phase_id for pm in self.two_phase.phase_matches])
        imp_ids = [m.phase.phase_id for m in self.two_phase.impurity_phase_matches]
        self.assertIn("fepo4_heterosite", imp_ids)
        lfp = self.two_phase.metadata["battery_diagnostics"]["lfp"]
        self.assertIs(lfp["detected"], True)
        self.assertIs(lfp["two_phase_fp_detected"], True)
        self.assertEqual(lfp["phase_state"], "two_phase_lfp_fp")
        self.assertTrue(lfp["fp_marker_peaks"])
        for marker in lfp["fp_marker_peaks"]:
            self.assertTrue(any(abs(marker - c) <= 0.31 for c in (18.063, 30.868, 36.698)), msg=marker)

    def test_fe2p_impurity_hint(self) -> None:
        self.assertEqual(self.fe2p.phase_matches[0].phase.phase_id, "lifepo4_olivine",
                         msg=[pm.phase.phase_id for pm in self.fe2p.phase_matches])
        lfp = self.fe2p.metadata["battery_diagnostics"]["lfp"]
        self.assertIs(lfp["detected"], True)
        self.assertIn("Fe2P", lfp["impurity_hints"])
        self.assertIn("Fe2P", lfp["note"])

    def test_reports_and_json(self) -> None:
        text = format_report(self.pure)
        self.assertIn("Battery diagnostics:", text)
        self.assertIn("Olivine LFP/LMFP: LiFePO4-olivine (primary) | state pure_lfp", text)
        self.assertIn("I(020)/I(200) =", text)
        self.assertIn("V = ", text)
        page = export_html_report(self.pure)
        self.assertIn("Olivine LFP / LMFP Structural Diagnostics (Pnma)", page)
        self.assertIn("Olivine LFP V (&Aring;&sup3;)", page)
        self.assertNotIn("Layered I(003)/I(104)</div>", page)

        two_text = format_report(self.two_phase)
        self.assertIn("state two_phase_lfp_fp", two_text)
        self.assertIn("LiFePO4/FePO4 two-phase coexistence", two_text)
        self.assertIn("two-phase coexistence", export_html_report(self.two_phase))

        self.assertIn("Possible synthesis impurities: Fe2P", format_report(self.fe2p))
        self.assertIn("Possible synthesis impurities: Fe2P", export_html_report(self.fe2p))

        for rep in (self.pure, self.two_phase, self.fe2p):
            json.dumps(analyze_layered_oxide(rep))
            json.dumps(rep.metadata["battery_diagnostics"])


# ----------------------------------------------------------------------------- 4. i18n
class LmrLfpI18nTest(unittest.TestCase):
    def test_ko_en_key_parity_and_new_keys(self) -> None:
        self.assertEqual(set(TRANSLATIONS["ko"]), set(TRANSLATIONS["en"]))
        for key in NEW_I18N_KEYS:
            self.assertIn(key, TRANSLATIONS["ko"], msg=key)
            self.assertIn(key, TRANSLATIONS["en"], msg=key)

    def test_placeholders_format_in_both_languages(self) -> None:
        for lang in ("ko", "en"):
            with self.subTest(lang=lang):
                self.assertIn("20.80", t(lang, "ro_superlattice_on", pos="20.80", pct="4.5"))
                note = t(lang, "superlattice_detected_note", pos="20.80", d="4.267", pct="4.5", snr="12.0",
                         src=t(lang, "superlattice_src_profile_window"))
                self.assertIn("4.267", note)
                self.assertIn("18.06", t(lang, "lfp_two_phase_warn", peaks="18.06°"))
                self.assertIn("Fe2P", t(lang, "lfp_impurity_hints", hints="Fe2P"))
                self.assertIn("29.73", t(lang, "lfp_peaks_note", p020="29.73°", p200="17.16°"))
                self.assertIn("LiFePO4-olivine", t(lang, "lfp_lattice_bullet", n=8, phase="LiFePO4-olivine"))
                for state in ("pure_lfp", "two_phase_lfp_fp", "delithiated_fp", "olivine_lmfp", "other_olivine"):
                    self.assertNotEqual(t(lang, f"ro_lfp_state_{state}"), f"ro_lfp_state_{state}")


if __name__ == "__main__":
    unittest.main()
