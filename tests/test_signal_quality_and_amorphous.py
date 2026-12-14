"""Noise-aware detection, amorphous / noise-only graceful path, charts and i18n wiring."""
from __future__ import annotations

import json
from pathlib import Path
import unittest

import numpy as np

from xrd_analyzer.analysis import run_analysis_from_text
from xrd_analyzer.peak_detection import detect_peaks_with_diagnostics
from xrd_analyzer.periodic_table import (
    dialog_state_key,
    reset_element_filter_state,
    widget_keys as element_widget_keys,
)
from xrd_analyzer.reporting import format_report
from xrd_analyzer.signal_quality import (
    REGIME_AMORPHOUS,
    REGIME_CRYSTALLINE,
    REGIME_LOW,
    REGIME_NA,
)
from xrd_analyzer.view_model import build_dashboard_view_model, export_html_report, export_peaks_csv
from xrd_analyzer.web_charts import build_diffraction_figure
from xrd_analyzer.web_i18n import TRANSLATIONS, t, translate_warning


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
EXAMPLES_DIR = PROJECT_ROOT / "examples"

NCM622_PEAKS = (
    (18.7072, 91.18), (36.7567, 64.83), (37.9377, 7.67), (38.411, 20.38), (44.5095, 100.0),
    (48.6769, 34.04), (58.3634, 7.31), (58.7064, 9.24), (64.4452, 26.79), (65.092, 27.41),
    (68.3872, 14.47), (77.1531, 6.16), (77.8869, 6.84), (82.282, 12.56), (85.3271, 5.61),
)
NCM_ELEMENTS = {"Li", "Ni", "Co", "Mn", "O"}
GRID = np.round(np.arange(10.0, 90.0 + 1e-9, 0.02), 4)
SCALES = ("linear", "sqrt", "log")

NEW_I18N_KEYS = (
    "scr_low_crystallinity", "p_snr_k", "p_bg_w_half", "force_match_toggle",
    "ro_crystallinity", "regime_crystalline", "regime_low_crystallinity", "regime_amorphous", "regime_na",
    "sq_noise_line", "sq_halo_line", "sq_ci_line", "sq_suppressed", "sq_halo_title",
    "ch_noise_band", "ch_rejected_noise", "ch_amorphous_halo", "noise_band_toggle",
    "amorphous_card_title", "amorphous_card_body", "no_peaks_card_body", "btn_force_match",
    "noise_bar_label", "noise_down_btn", "noise_up_btn", "noise_reset_btn",
    "noise_bar_stat", "el_reset_toast",
)


# ----------------------------------------------------------------------------- synthetic profiles
def _gauss(x: np.ndarray, center: float, fwhm: float) -> np.ndarray:
    return np.exp(-4.0 * np.log(2.0) * (x - center) ** 2 / fwhm ** 2)


def _ncm_lambda(x: np.ndarray, background: float, amplitude: float, fwhm: float) -> np.ndarray:
    lam = np.full_like(x, float(background), dtype=float)
    for two_theta, rel in NCM622_PEAKS:
        lam += amplitude * rel / 100.0 * _gauss(x, two_theta, fwhm)
    return lam


def _poisson(lam: np.ndarray, seed: int) -> np.ndarray:
    return np.random.default_rng(seed).poisson(lam).astype(float)


def _halo_profile(seed: int = 7) -> tuple[np.ndarray, np.ndarray]:
    x = np.round(np.arange(10.0, 80.0 + 1e-9, 0.02), 4)
    return x, _poisson(200.0 + 600.0 * _gauss(x, 22.0, 8.0), seed)


def _text(x: np.ndarray, y: np.ndarray) -> str:
    return "# synthetic profile\n" + "".join(f"{a:.4f} {b:.6g}\n" for a, b in zip(x, y))


def _points(x: np.ndarray, y: np.ndarray) -> list[tuple[float, float]]:
    return [(float(a), float(b)) for a, b in zip(x, y)]


def _run_profile(x: np.ndarray, y: np.ndarray, **kwargs):
    options = dict(
        source_name="synthetic.xy", reference_path=DATA_DIR, input_kind="profile",
        library_scope="battery_curated",
    )
    options.update(kwargs)
    return run_analysis_from_text(text=_text(x, y), **options)


def _has_peak_near(peaks, two_theta: float, tol: float = 0.08) -> bool:
    return any(abs(p.two_theta - two_theta) <= tol for p in peaks)


# ----------------------------------------------------------------------------- 1. amorphous halo
class AmorphousHaloTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.x, cls.y = _halo_profile()
        cls.report = _run_profile(cls.x, cls.y)

    def test_regime_and_no_phase_hits(self) -> None:
        sq = self.report.metadata["signal_quality"]
        self.assertEqual(sq["crystallinity_regime"], REGIME_AMORPHOUS)
        self.assertEqual(self.report.phase_matches, [])
        self.assertEqual(self.report.impurity_phase_matches, [])
        self.assertIn(self.report.metadata["matching_skipped_reason"], ("amorphous", "no_peaks_above_noise"))
        self.assertEqual(self.report.metadata["battery_diagnostics"], {"detected": False})

    def test_halo_center(self) -> None:
        halo = self.report.metadata["signal_quality"]["halo"]
        self.assertIsNotNone(halo)
        self.assertAlmostEqual(halo["center_2theta"], 22.0, delta=1.0)

    def test_warning_translates_to_korean(self) -> None:
        warnings = self.report.metadata["warnings"]
        skipped = [w for w in warnings if w.startswith(("Amorphous or noise-dominated", "No peaks cleared"))]
        self.assertTrue(skipped, msg=f"warnings={warnings}")
        for warning in skipped:
            translated = translate_warning(warning, "ko")
            self.assertNotEqual(translated, warning)
            self.assertTrue("비정질" in translated or "SNR" in translated)

    def test_force_match_runs(self) -> None:
        forced = _run_profile(self.x, self.y, force_match_amorphous=True)
        self.assertTrue(forced.metadata["analysis_params"]["force_match_amorphous"])
        self.assertIn("signal_quality", forced.metadata)

    def test_exports_and_json(self) -> None:
        json.dumps(self.report.to_dict())
        vm = build_dashboard_view_model(self.report)
        self.assertEqual(vm["peak_rows"], [])
        self.assertEqual(vm["signal_quality"]["crystallinity_regime"], REGIME_AMORPHOUS)
        self.assertTrue(vm["matching_skipped_reason"])
        self.assertIn("2theta (deg)", export_peaks_csv(self.report))
        self.assertIn("Signal Quality", export_html_report(self.report))
        text = format_report(self.report)
        self.assertIn("Signal quality:", text)
        self.assertIn("Matching skipped reason", text)


# ----------------------------------------------------------------------------- 2. flat Poisson noise
class FlatNoiseTest(unittest.TestCase):
    def test_flat_poisson_never_yields_mineral_hits(self) -> None:
        for seed in range(10):
            with self.subTest(seed=seed):
                y = _poisson(np.full_like(GRID, 300.0), seed)
                report = _run_profile(GRID, y)
                self.assertLessEqual(len(report.detected_peaks), 1)
                self.assertEqual(report.metadata["signal_quality"]["crystallinity_regime"], REGIME_AMORPHOUS)
                self.assertEqual(report.phase_matches, [])


# ----------------------------------------------------------------------------- 3. low-crystallinity NCM622
class LowCrystallinityNcmTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        background = 1000.0
        cls.sigma = float(np.sqrt(background))
        amplitude = 12.0 * cls.sigma  # strongest (104) reflection at SNR ~ 12
        cls.y = _poisson(_ncm_lambda(GRID, background, amplitude, fwhm=0.20), seed=11)
        cls.report = _run_profile(GRID, cls.y, allowed_elements=NCM_ELEMENTS, completeness_mode="relaxed")

    def test_no_noise_forest(self) -> None:
        peaks = self.report.detected_peaks
        self.assertLessEqual(len(peaks), len(NCM622_PEAKS))
        true_positions = [tt for tt, _ in NCM622_PEAKS]
        for peak in peaks:
            self.assertTrue(
                any(abs(peak.two_theta - tt) <= 0.30 for tt in true_positions),
                msg=f"spurious peak at {peak.two_theta:.3f}",
            )

    def test_keeps_true_strong_peaks(self) -> None:
        # Reflections expected above 5 sigma: rel >= 5/12 of the strongest.
        for two_theta, rel in NCM622_PEAKS:
            if rel * 12.0 / 100.0 >= 5.0:
                self.assertTrue(_has_peak_near(self.report.detected_peaks, two_theta, 0.12),
                                msg=f"missing {two_theta}")

    def test_regime_and_match(self) -> None:
        regime = self.report.metadata["signal_quality"]["crystallinity_regime"]
        self.assertIn(regime, (REGIME_LOW, REGIME_CRYSTALLINE))
        self.assertIsNone(self.report.metadata["matching_skipped_reason"])
        ids = [pm.phase.phase_id for pm in self.report.phase_matches]
        self.assertIn("ncm622_layered", ids)

    def test_snr_aware_completeness_keeps_ncm_under_strict(self) -> None:
        strict_report = _run_profile(GRID, self.y, allowed_elements=NCM_ELEMENTS, completeness_mode="strict")
        strict_ids = [pm.phase.phase_id for pm in strict_report.phase_matches]
        self.assertIn("ncm622_layered", strict_ids)
        ncm_match = next(pm for pm in strict_report.phase_matches if pm.phase.phase_id == "ncm622_layered")
        self.assertGreater(ncm_match.noise_buried_count, 0)


# ----------------------------------------------------------------------------- 4. scale invariance
class ScaleInvarianceTest(unittest.TestCase):
    def test_raw_percent_and_unit_scaling_agree(self) -> None:
        y = _poisson(_ncm_lambda(GRID, 200.0, 5000.0, fwhm=0.14), seed=3)
        variants = {"raw": y, "pct": y / y.max() * 100.0, "unit": y / y.max()}
        results = {
            name: detect_peaks_with_diagnostics(_points(GRID, values), wavelength=1.5406)
            for name, values in variants.items()
        }
        ref_positions = [round(p.two_theta, 3) for p in results["raw"].peaks]
        self.assertTrue(ref_positions)
        ref_pct = results["raw"].quality.to_dict()["noise_sigma_pct_of_ref"]
        for name, result in results.items():
            with self.subTest(variant=name):
                self.assertEqual([round(p.two_theta, 3) for p in result.peaks], ref_positions)
                pct = result.quality.to_dict()["noise_sigma_pct_of_ref"]
                if ref_pct is None:
                    self.assertIsNone(pct)
                else:
                    self.assertAlmostEqual(pct, ref_pct, delta=max(1e-3, 1e-3 * abs(ref_pct)))


# ----------------------------------------------------------------------------- 5. spike rejection
class SpikeRejectionTest(unittest.TestCase):
    def test_single_point_spike_rejected_doublets_resolved(self) -> None:
        background = 200.0
        y = _poisson(_ncm_lambda(GRID, background, 5000.0, fwhm=0.12), seed=5)
        spike_index = int(np.argmin(np.abs(GRID - 30.0)))
        y[spike_index] += 8.0 * np.sqrt(background)
        result = detect_peaks_with_diagnostics(
            _points(GRID, y), wavelength=1.5406, min_relative_intensity=1.0, min_prominence=0.5,
        )
        self.assertFalse(_has_peak_near(result.peaks, 30.0, 0.06), msg="8-sigma single-point spike accepted")
        for two_theta in (37.9377, 38.411, 64.4452, 65.092):
            self.assertTrue(_has_peak_near(result.peaks, two_theta, 0.08), msg=f"doublet member {two_theta} lost")


# ----------------------------------------------------------------------------- 6. coarse grid
class CoarseGridTest(unittest.TestCase):
    def test_graphite_profile_keeps_all_peaks(self) -> None:
        report = run_analysis_from_text(
            text=(EXAMPLES_DIR / "sample_graphite_profile.txt").read_text(encoding="utf-8"),
            source_name="sample_graphite_profile.txt", reference_path=DATA_DIR, library_scope="battery_curated",
        )
        sq = report.metadata["signal_quality"]
        self.assertTrue(sq["coarse_grid"])
        self.assertNotEqual(sq["crystallinity_regime"], REGIME_AMORPHOUS)
        self.assertTrue(_has_peak_near(report.detected_peaks, 26.5, 0.3))
        self.assertTrue(any(42.0 <= p.two_theta <= 45.0 for p in report.detected_peaks))
        self.assertTrue(_has_peak_near(report.detected_peaks, 54.6, 0.4))
        self.assertIn("graphite_2h", [pm.phase.phase_id for pm in report.phase_matches])


# ----------------------------------------------------------------------------- 7. charts + JSON
class DiffractionFigureNoiseOverlayTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        x, y = _halo_profile()
        cls.amorphous = _run_profile(x, y)
        cls.crystalline = run_analysis_from_text(
            text=(EXAMPLES_DIR / "demo_ncm622_pristine.txt").read_text(encoding="utf-8"),
            source_name="demo_ncm622_pristine.txt", reference_path=DATA_DIR, library_scope="battery_curated",
            allowed_elements=NCM_ELEMENTS,
        )
        cls.peak_list = run_analysis_from_text(
            text=(EXAMPLES_DIR / "sample_nacro2_peaklist.txt").read_text(encoding="utf-8"),
            source_name="sample_nacro2_peaklist.txt", reference_path=DATA_DIR, library_scope="battery_curated",
        )

    def _check(self, report, lang: str = "ko") -> None:
        sq = report.metadata["signal_quality"]
        band_name = t(lang, "ch_noise_band")
        rejected_name = t(lang, "ch_rejected_noise")
        selected = [pm.phase.phase_id for pm in report.phase_matches[:2]]
        for scale in SCALES:
            for show_raw in (False, True):
                with self.subTest(report=report.input_path, scale=scale, raw=show_raw):
                    fig = build_diffraction_figure(report, selected, show_raw=show_raw, y_scale=scale, lang=lang)
                    names = [trace.name for trace in fig.data]
                    if report.metadata.get("noise_threshold_points"):
                        self.assertIn(band_name, names)
                        for trace in fig.data:
                            if trace.name == band_name:
                                self.assertTrue(np.all(np.isfinite(np.asarray(trace.y, dtype=float))))
                    if report.metadata.get("rejected_noise_peaks") and not sq.get("coarse_grid"):
                        self.assertIn(rejected_name, names)
                    if sq.get("halo"):
                        self.assertGreaterEqual(len(fig.layout.shapes), 1)
                    hidden = build_diffraction_figure(
                        report, selected, show_raw=show_raw, y_scale=scale, lang=lang,
                        show_noise_band=False, show_rejected=False,
                    )
                    hidden_names = [trace.name for trace in hidden.data]
                    self.assertNotIn(band_name, hidden_names)
                    self.assertNotIn(rejected_name, hidden_names)

    def test_amorphous_figure(self) -> None:
        self.assertTrue(self.amorphous.metadata["noise_threshold_points"])
        self.assertIsNotNone(self.amorphous.metadata["signal_quality"]["halo"])
        self._check(self.amorphous, "ko")
        self._check(self.amorphous, "en")

    def test_crystalline_figure(self) -> None:
        self.assertIsNone(self.crystalline.metadata["matching_skipped_reason"])
        self._check(self.crystalline, "ko")

    def test_peak_list_figure_and_quality(self) -> None:
        sq = self.peak_list.metadata["signal_quality"]
        self.assertEqual(sq["crystallinity_regime"], REGIME_NA)
        self.assertEqual(self.peak_list.metadata["rejected_noise_peaks"], [])
        self.assertEqual(self.peak_list.metadata["noise_threshold_points"], [])
        self._check(self.peak_list, "en")

    def test_reports_json_serializable_without_default(self) -> None:
        for report in (self.amorphous, self.crystalline, self.peak_list):
            with self.subTest(report=report.input_path):
                payload = json.loads(json.dumps(report.to_dict()))
                self.assertIn("signal_quality", payload["metadata"])

    def test_noise_band_threshold_annotation_and_step(self) -> None:
        band_name = t("ko", "ch_noise_band")
        fig_on = build_diffraction_figure(self.amorphous, [], show_raw=False, y_scale="linear", lang="ko", show_noise_band=True)
        ann_texts = [ann.text for ann in fig_on.layout.annotations]
        self.assertIn("3.0σ", ann_texts)

        fig_off = build_diffraction_figure(self.amorphous, [], show_raw=False, y_scale="linear", lang="ko", show_noise_band=False)
        self.assertNotIn("3.0σ", [ann.text for ann in fig_off.layout.annotations])

        x, y = _halo_profile()
        higher = _run_profile(x, y, snr_k=5.0)
        fig_hi = build_diffraction_figure(higher, [], show_raw=False, y_scale="linear", lang="ko", show_noise_band=True)
        self.assertIn("5.0σ", [ann.text for ann in fig_hi.layout.annotations])
        upper_lo = next(tr for tr in fig_on.data if tr.name == band_name and tr.fill == "tonexty")
        upper_hi = next(tr for tr in fig_hi.data if tr.name == band_name and tr.fill == "tonexty")
        self.assertGreater(float(np.max(upper_hi.y)), float(np.max(upper_lo.y)))


class ElementResetTest(unittest.TestCase):
    def test_reset_element_filter_state(self) -> None:
        presets = ("all", "ncm", "custom")
        langs = ("ko", "en")
        state: dict[str, object] = {
            "_chem": "custom",
            "chem_preset_ko": "custom",
            "chem_preset_en": "custom",
            "req_custom": ["Ni", "S"],
            "allow_ncm": ["Li", "O"],
            "excl_all": ["Si"],
            dialog_state_key("custom"): {"required": ["Ni"], "allowed": [], "excluded": []},
            "pt_mode_custom": "required",
        }
        self.assertTrue(reset_element_filter_state(state, presets, langs))
        self.assertEqual(state["_chem"], "all")
        self.assertEqual(state["_el_gen"], 1)
        self.assertNotIn("chem_preset_ko", state)
        self.assertNotIn("chem_preset_en", state)
        for pk in presets:
            for wk in element_widget_keys(pk).values():
                self.assertNotIn(wk, state)
            self.assertNotIn(dialog_state_key(pk), state)
            self.assertNotIn(f"pt_mode_{pk}", state)
        self.assertFalse(reset_element_filter_state(state, presets, langs))
        self.assertEqual(state["_el_gen"], 1)

        gen1_keys = element_widget_keys("all", 1)
        state[gen1_keys["required"]] = ["Fe"]
        self.assertTrue(reset_element_filter_state(state, presets, langs))
        self.assertEqual(state["_el_gen"], 2)
        self.assertNotIn(gen1_keys["required"], state)


# ----------------------------------------------------------------------------- 8. i18n
class I18nParityTest(unittest.TestCase):
    def test_ko_en_key_parity(self) -> None:
        ko, en = set(TRANSLATIONS["ko"]), set(TRANSLATIONS["en"])
        self.assertEqual(ko - en, set())
        self.assertEqual(en - ko, set())

    def test_new_keys_present(self) -> None:
        for key in NEW_I18N_KEYS:
            with self.subTest(key=key):
                self.assertIn(key, TRANSLATIONS["ko"])
                self.assertIn(key, TRANSLATIONS["en"])

    def test_new_warning_patterns_translate(self) -> None:
        samples = (
            "Amorphous or noise-dominated XRD pattern detected (max SNR 2.4, halo ~22.1 deg, 37 noise "
            "fluctuation(s) suppressed). Phase matching skipped to avoid false mineral hits.",
            "Amorphous or noise-dominated XRD pattern detected (max SNR 2.4, 37 noise fluctuation(s) "
            "suppressed). Phase matching skipped to avoid false mineral hits.",
            "No peaks cleared the SNR threshold (3.0 sigma; 12 noise fluctuation(s) suppressed). Lower SNR "
            "threshold or enable force-match to inspect weak features.",
            "Low-crystallinity or noisy XRD pattern (max SNR 9.8). Candidate matches should be treated "
            "cautiously against SNR-limited observability.",
        )
        for sample in samples:
            with self.subTest(sample=sample[:40]):
                self.assertNotEqual(translate_warning(sample, "ko"), sample)
                self.assertEqual(translate_warning(sample, "en"), sample)


if __name__ == "__main__":
    unittest.main()
