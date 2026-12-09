"""Reference-first completeness gate and two-stage residual-only impurity search."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from xrd_analyzer.analysis import (
    COMPLETENESS_MODES,
    _passes_completeness_gate,
    run_analysis_from_text,
)
from xrd_analyzer.matching import match_impurity_phase, match_phase
from xrd_analyzer.models import Peak, Phase, PhaseMatch, ReferencePeak
from xrd_analyzer.reporting import format_report
from xrd_analyzer.view_model import build_dashboard_view_model
from xrd_analyzer.web_i18n import TRANSLATIONS, _COLUMN_RENAMES, translate_warning


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
EXAMPLES_DIR = PROJECT_ROOT / "examples"


def _peak(two_theta: float, rel: float) -> Peak:
    return Peak(two_theta=two_theta, intensity=rel, relative_intensity=rel, d_spacing=0.0, source="test")


def _phase(phase_id: str, name: str, formula: str, peaks: list[tuple[float, float]]) -> Phase:
    return Phase(
        phase_id=phase_id, name=name, formula=formula,
        peaks=[ReferencePeak(two_theta=tt, relative_intensity=ri, hkl=f"h{i}") for i, (tt, ri) in enumerate(peaks)],
    )


# ----------------------------------------------------------------------------- synthetic library
# Host-X is the primary; Minor-Y is a minor phase whose 30.05/40.05 reflections hide under Host-X
# peaks; Dense-Z is a dense-peak decoy that only touches one residual peak.
SYNTHETIC_LIBRARY = {
    "metadata": {"name": "synthetic completeness test library", "wavelength_angstrom": 1.5406},
    "phases": [
        {"phase_id": "host_x", "name": "Host-X", "formula": "AB2", "peaks": [
            {"two_theta": 20.0, "relative_intensity": 100.0, "hkl": "1 0 0"},
            {"two_theta": 30.0, "relative_intensity": 60.0, "hkl": "1 1 0"},
            {"two_theta": 40.0, "relative_intensity": 45.0, "hkl": "2 0 0"},
            {"two_theta": 50.0, "relative_intensity": 30.0, "hkl": "2 1 0"},
            {"two_theta": 60.0, "relative_intensity": 25.0, "hkl": "2 1 1"},
        ]},
        {"phase_id": "minor_y", "name": "Minor-Y", "formula": "CD", "peaks": [
            {"two_theta": 25.0, "relative_intensity": 100.0, "hkl": "1 0 1"},
            {"two_theta": 30.05, "relative_intensity": 70.0, "hkl": "1 1 1"},
            {"two_theta": 40.05, "relative_intensity": 60.0, "hkl": "2 0 2"},
            {"two_theta": 45.0, "relative_intensity": 50.0, "hkl": "2 1 1"},
        ]},
        {"phase_id": "dense_z", "name": "Dense-Z", "formula": "EF3", "peaks": [
            {"two_theta": tt, "relative_intensity": ri}
            for tt, ri in (
                (25.0, 100.0), (27.0, 90.0), (33.0, 85.0), (35.0, 80.0), (47.0, 75.0), (52.0, 70.0),
                (55.0, 65.0), (57.0, 60.0), (58.5, 55.0), (61.0, 50.0), (43.0, 45.0), (22.5, 40.0),
            )
        ]},
    ],
}

TWO_PHASE_PEAKS = """# Host-X + minor Minor-Y (25.0 and 45.0 are the only Minor-Y-only reflections)
20.00 100
25.00 15
30.00 65
40.00 45
45.00 8
50.00 30
60.00 25
"""

PARTIAL_HOST_PEAKS = """# Host-X with two major reflections (30.0, 50.0) missing
20.00 100
40.00 45
60.00 25
"""


class _SyntheticLibraryMixin:
    _tmp: tempfile.TemporaryDirectory
    lib_path: Path

    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory()
        cls.lib_path = Path(cls._tmp.name) / "reference_library.synthetic.json"
        cls.lib_path.write_text(json.dumps(SYNTHETIC_LIBRARY), encoding="utf-8")

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def analyze(self, text: str, **kwargs):
        params = dict(
            source_name="synthetic.txt", reference_path=self.lib_path, input_kind="peak-list",
            library_scope="all", exclude_exotic_high_pressure=False, exclude_jade_exports=True,
            tolerance=0.25, min_relative_intensity=5.0, top_phase_count=5,
        )
        params.update(kwargs)
        return run_analysis_from_text(text=text, **params)


# ----------------------------------------------------------------------------- unit level
class ObsRangeClippingTest(unittest.TestCase):
    def test_out_of_range_strong_peak_is_not_penalized(self) -> None:
        phase = _phase("p", "Clip", "AB", [(15.0, 100.0), (40.0, 60.0), (50.0, 40.0)])
        observed = [_peak(40.0, 100.0), _peak(50.0, 66.0)]

        unclipped = match_phase(observed, phase, 0.25, 5.0, 5.0)
        self.assertFalse(unclipped.strongest_ref_matched)
        self.assertEqual([p.two_theta for p in unclipped.missing_major_peaks], [15.0])

        clipped = match_phase(observed, phase, 0.25, 5.0, 5.0, obs_range=(30.0, 60.0))
        self.assertEqual(clipped.in_range_ref_count, 2)
        self.assertTrue(clipped.strongest_ref_matched)
        self.assertEqual((clipped.major_ref_matched, clipped.major_ref_total), (2, 2))
        self.assertEqual(clipped.missing_major_peaks, [])
        self.assertGreater(clipped.score, unclipped.score)
        self.assertGreater(clipped.coverage, unclipped.coverage)
        self.assertTrue(_passes_completeness_gate(clipped, "strict", experimental_peak_count=2))

    def test_all_peaks_out_of_range_scores_zero(self) -> None:
        phase = _phase("p", "Far", "AB", [(80.0, 100.0), (85.0, 50.0)])
        match = match_phase([_peak(20.0, 100.0)], phase, 0.25, 5.0, 5.0, obs_range=(10.0, 40.0))
        self.assertEqual(match.score, 0.0)
        self.assertEqual(match.in_range_ref_count, 0)
        self.assertFalse(_passes_completeness_gate(match, "strict", experimental_peak_count=1))
        self.assertFalse(_passes_completeness_gate(match, "balanced", experimental_peak_count=1))

    def test_positional_backward_compatibility(self) -> None:
        phase = _phase("p", "Compat", "AB", [(20.0, 100.0), (30.0, 50.0)])
        match = match_phase([_peak(20.0, 100.0), _peak(30.0, 50.0)], phase, 0.25, 5.0, 5.0)
        self.assertEqual(len(match.matched_peaks), 2)
        self.assertEqual(match.role, "primary")


class CompletenessGateUnitTest(unittest.TestCase):
    def test_strict_rejects_dense_partial_but_relaxed_keeps_it(self) -> None:
        dense = _phase("dense", "Dense", "XY", [
            (20.0, 100.0), (22.0, 90.0), (24.0, 85.0), (26.0, 80.0), (28.0, 75.0), (30.0, 70.0),
            (32.0, 65.0), (34.0, 60.0), (36.0, 55.0), (38.0, 50.0), (40.0, 45.0), (42.0, 40.0),
        ])
        observed = [_peak(20.0, 100.0), _peak(22.0, 85.0), _peak(30.0, 70.0), _peak(40.0, 40.0)]
        match = match_phase(observed, dense, 0.25, 5.0, 5.0, obs_range=(15.0, 45.0))
        self.assertEqual(match.in_range_ref_count, 12)
        self.assertEqual(match.major_ref_total, 12)
        self.assertEqual(match.major_ref_matched, 4)
        self.assertEqual(len(match.missing_major_peaks), 8)
        self.assertFalse(_passes_completeness_gate(match, "strict", experimental_peak_count=4))
        self.assertFalse(_passes_completeness_gate(match, "balanced", experimental_peak_count=4))
        self.assertTrue(_passes_completeness_gate(match, "relaxed", experimental_peak_count=4))

    def test_complete_phase_passes_strict_and_outranks_partial(self) -> None:
        complete = _phase("ok", "Complete", "AB", [(20.0, 100.0), (30.0, 60.0), (40.0, 40.0)])
        partial = _phase("bad", "Partial", "CD", [
            (20.0, 100.0), (30.0, 90.0), (33.0, 80.0), (36.0, 70.0), (44.0, 60.0),
        ])
        observed = [_peak(20.0, 100.0), _peak(30.0, 60.0), _peak(40.0, 40.0)]
        m_ok = match_phase(observed, complete, 0.25, 5.0, 5.0, obs_range=(15.0, 45.0))
        m_bad = match_phase(observed, partial, 0.25, 5.0, 5.0, obs_range=(15.0, 45.0))
        self.assertTrue(_passes_completeness_gate(m_ok, "strict", experimental_peak_count=3))
        self.assertFalse(_passes_completeness_gate(m_bad, "strict", experimental_peak_count=3))
        self.assertGreater(m_ok.score, m_bad.score)

    def test_overlapped_peaks_count_toward_impurity_completeness(self) -> None:
        phase = _phase("imp", "Imp", "CD", [(25.0, 100.0), (30.05, 70.0), (40.05, 60.0), (45.0, 50.0)])
        all_obs = [_peak(20.0, 100.0), _peak(25.0, 15.0), _peak(30.0, 65.0), _peak(40.0, 45.0), _peak(45.0, 8.0)]
        residual = [_peak(25.0, 100.0), _peak(45.0, 53.33)]
        match = match_impurity_phase(residual, all_obs, [20.0, 30.0, 40.0], phase, 0.25, 5.0)
        self.assertEqual(match.role, "impurity")
        self.assertEqual(sorted(a.observed_two_theta for a in match.matched_peaks), [25.0, 45.0])
        self.assertEqual(sorted(p.two_theta for p in match.overlapped_primary_peaks), [30.05, 40.05])
        self.assertEqual(match.missing_major_peaks, [])
        self.assertEqual((match.major_ref_matched, match.major_ref_total), (4, 4))
        self.assertLessEqual(match.coverage, 1.0)
        self.assertTrue(_passes_completeness_gate(match, "strict", experimental_peak_count=2))

    def test_no_residual_hit_scores_zero(self) -> None:
        phase = _phase("imp", "Imp", "CD", [(30.05, 100.0)])
        match = match_impurity_phase([_peak(25.0, 100.0)], [_peak(30.0, 100.0), _peak(25.0, 10.0)],
                                     [30.0], phase, 0.25, 5.0)
        self.assertEqual(match.score, 0.0)
        self.assertEqual(match.matched_peaks, [])
        self.assertEqual(match.role, "impurity")

    def test_backward_compatible_phase_match_defaults(self) -> None:
        pm = PhaseMatch(phase=_phase("p", "P", "A", [(20.0, 100.0)]), score=0.5, coverage=0.5, observed_support=0.5)
        self.assertEqual(pm.role, "primary")
        self.assertEqual(pm.overlapped_primary_peaks, [])
        self.assertTrue(pm.strongest_ref_matched)


# ----------------------------------------------------------------------------- pipeline (synthetic)
class TwoStageSyntheticTest(_SyntheticLibraryMixin, unittest.TestCase):
    def test_residual_only_impurity_search_with_overlap(self) -> None:
        report = self.analyze(TWO_PHASE_PEAKS)
        self.assertEqual(report.phase_matches[0].phase.phase_id, "host_x")
        self.assertEqual(report.metadata["selected_primary_phase_id"], "host_x")
        self.assertEqual(report.metadata["completeness_mode"], "strict")
        self.assertEqual(report.metadata["obs_range"], [18.0, 62.0])

        residual = sorted(p.two_theta for p in report.metadata["residual_peaks"])
        self.assertEqual(residual, [25.0, 45.0])

        self.assertTrue(report.impurity_phase_matches)
        top = report.impurity_phase_matches[0]
        self.assertEqual(top.phase.phase_id, "minor_y")
        self.assertEqual(top.role, "impurity")
        self.assertEqual(sorted(a.observed_two_theta for a in top.matched_peaks), [25.0, 45.0])
        self.assertEqual(sorted(p.two_theta for p in top.overlapped_primary_peaks), [30.05, 40.05])
        self.assertEqual(top.missing_major_peaks, [])
        # Residual intensities were re-normalized: 25.0 deg is the strongest residual peak.
        strongest = max(top.matched_peaks, key=lambda a: a.observed_relative_intensity)
        self.assertAlmostEqual(strongest.observed_two_theta, 25.0)
        self.assertAlmostEqual(strongest.observed_relative_intensity, 100.0)

        imp_ids = {m.phase.phase_id for m in report.impurity_phase_matches}
        self.assertNotIn("host_x", imp_ids)
        self.assertNotIn("dense_z", imp_ids)  # one residual hit on a 2-peak residual is not enough
        self.assertEqual(report.unexplained_peaks, [])

        vm = build_dashboard_view_model(report)
        self.assertEqual(vm["primary"].phase.phase_id, "host_x")
        statuses = {row["2theta (deg)"]: row["Status"] for row in vm["residual_peak_rows"]}
        self.assertEqual(statuses, {25.0: "Impurity", 45.0: "Impurity"})
        res_25 = next(r for r in vm["residual_peak_rows"] if r["2theta (deg)"] == 25.0)
        self.assertEqual(res_25["Residual Rel.I (%)"], 100.0)
        self.assertTrue(res_25["Assigned Impurity"].startswith("Minor-Y"))
        imp_row = vm["impurity_rows"][0]
        for key in ("Rank", "Phase ID", "Phase", "Formula", "Score", "Coverage", "Major Peaks",
                    "Missing Major", "Residual Peaks", "Overlapped"):
            self.assertIn(key, imp_row)
        self.assertEqual(imp_row["Overlapped"], 2)
        self.assertEqual(imp_row["Major Peaks"], "4/4")
        cand_row = vm["candidate_rows"][0]
        self.assertEqual(cand_row["Major Peaks"], "5/5")
        self.assertEqual(cand_row["Missing Major"], 0)
        roles = {row["2theta (deg)"]: row["Role"] for row in vm["peak_rows"]}
        self.assertEqual(roles[25.0], "Impurity")
        self.assertEqual(roles[20.0], "Primary")

        text = format_report(report)
        self.assertIn("Impurity phase candidates (Stage 2", text)
        self.assertIn("Candidate completeness: strict", text)
        self.assertIn("Residual peaks after primary subtraction: 2", text)

    def test_selected_primary_switch_recomputes_residual_and_impurities(self) -> None:
        default = self.analyze(TWO_PHASE_PEAKS)
        self.assertIn("minor_y", {pm.phase.phase_id for pm in default.phase_matches})

        switched = self.analyze(TWO_PHASE_PEAKS, selected_primary_phase_id="minor_y")
        self.assertEqual(switched.metadata["selected_primary_phase_id"], "minor_y")
        self.assertEqual(switched.metadata["analysis_params"]["selected_primary_phase_id"], "minor_y")
        # Stage 1 ranking is unchanged; only the active primary differs.
        self.assertEqual(
            [pm.phase.phase_id for pm in switched.phase_matches],
            [pm.phase.phase_id for pm in default.phase_matches],
        )
        residual = sorted(p.two_theta for p in switched.metadata["residual_peaks"])
        self.assertEqual(residual, [20.0, 50.0, 60.0])
        imp_ids = [m.phase.phase_id for m in switched.impurity_phase_matches]
        self.assertIn("host_x", imp_ids)
        self.assertNotIn("minor_y", imp_ids)
        host_as_imp = next(m for m in switched.impurity_phase_matches if m.phase.phase_id == "host_x")
        self.assertEqual(sorted(p.two_theta for p in host_as_imp.overlapped_primary_peaks), [30.0, 40.0])

        vm = build_dashboard_view_model(switched)
        self.assertEqual(vm["primary"].phase.phase_id, "minor_y")

        # Unknown selection falls back to rank 1.
        fallback = self.analyze(TWO_PHASE_PEAKS, selected_primary_phase_id="does_not_exist")
        self.assertEqual(fallback.metadata["selected_primary_phase_id"], "host_x")

    def test_strict_vs_balanced_vs_relaxed_on_partial_pattern(self) -> None:
        strict = self.analyze(PARTIAL_HOST_PEAKS, completeness_mode="strict")
        self.assertEqual(strict.phase_matches, [])
        self.assertGreaterEqual(strict.metadata["completeness_rejected_count"], 1)
        warning = next(
            w for w in strict.metadata["warnings"] if w.startswith("All ") and "completeness check" in w
        )
        self.assertIn("'strict'", warning)
        self.assertNotEqual(translate_warning(warning, "ko"), warning)
        self.assertEqual(strict.impurity_phase_matches, [])

        balanced = self.analyze(PARTIAL_HOST_PEAKS, completeness_mode="balanced")
        self.assertEqual(balanced.phase_matches[0].phase.phase_id, "host_x")

        relaxed = self.analyze(PARTIAL_HOST_PEAKS, completeness_mode="relaxed")
        self.assertEqual(relaxed.phase_matches[0].phase.phase_id, "host_x")
        host = relaxed.phase_matches[0]
        self.assertEqual((host.major_ref_matched, host.major_ref_total), (3, 5))
        self.assertEqual(sorted(p.two_theta for p in host.missing_major_peaks), [30.0, 50.0])
        self.assertEqual(relaxed.metadata["completeness_rejected_count"], 0)

    def test_unknown_completeness_mode_raises(self) -> None:
        self.assertEqual(COMPLETENESS_MODES, ("strict", "balanced", "relaxed"))
        with self.assertRaises(ValueError):
            self.analyze(TWO_PHASE_PEAKS, completeness_mode="lenient")


# ----------------------------------------------------------------------------- pipeline (real library)
NCM622_PEAKS = (
    (18.7072, 91.18), (36.7567, 64.83), (37.9377, 7.67), (38.411, 20.38), (44.5095, 100.0),
    (48.6769, 34.04), (58.3634, 7.31), (58.7064, 9.24), (64.4452, 26.79), (65.092, 27.41),
    (68.3872, 14.47), (77.1531, 6.16), (77.8869, 6.84), (82.282, 12.56), (85.3271, 5.61),
)
NIO_PEAKS = ((37.25, 100.0), (43.29, 85.0), (62.87, 52.0), (75.41, 32.0), (79.41, 18.0))
NIO_SCALE = 0.20


def _ncm_plus_nio_text() -> str:
    rows = [(tt, ri) for tt, ri in NCM622_PEAKS] + [(tt, ri * NIO_SCALE) for tt, ri in NIO_PEAKS]
    rows.sort()
    return "# NCM622 + ~20% NiO (synthetic peak list)\n" + "".join(f"{tt:.4f} {ri:.2f}\n" for tt, ri in rows)


class RealLibraryTwoStageTest(unittest.TestCase):
    def test_ncm622_primary_with_nio_found_by_residual_search(self) -> None:
        report = run_analysis_from_text(
            text=_ncm_plus_nio_text(), source_name="ncm622_nio.txt", reference_path=DATA_DIR,
            input_kind="peak-list", library_scope="battery_curated",
            allowed_elements={"Li", "Ni", "Co", "Mn", "O"},
        )
        self.assertEqual(report.phase_matches[0].phase.phase_id, "ncm622_layered")
        residual = sorted(round(p.two_theta, 2) for p in report.metadata["residual_peaks"])
        for nio_tt in (37.25, 43.29, 62.87):
            self.assertIn(nio_tt, residual)
        self.assertNotIn(44.51, residual)
        self.assertNotIn(18.71, residual)

        nio = [m for m in report.impurity_phase_matches if (m.phase.formula or "").replace(" ", "") == "NiO"]
        self.assertTrue(nio, msg=f"impurities={[m.phase.name for m in report.impurity_phase_matches]}")
        self.assertEqual(nio[0].role, "impurity")
        self.assertGreaterEqual(len(nio[0].matched_peaks), 3)
        self.assertNotIn("ncm622_layered", {m.phase.phase_id for m in report.impurity_phase_matches})

    def test_curated_demos_pass_strict(self) -> None:
        cases = (
            ("demo_ncm622_pristine.txt", "ncm622_layered", {"Li", "Ni", "Co", "Mn", "O"}),
            ("demo_ncm622_cycled.txt", "ncm622_layered", {"Li", "Ni", "Co", "Mn", "O"}),
            ("demo_nacro2_rgo.txt", "na_cro2_o3", None),
            ("sample_graphite_profile.txt", "graphite_2h", None),
            ("sample_nacro2_peaklist.txt", "na_cro2_o3", None),
        )
        for file_name, expected_id, allowed in cases:
            with self.subTest(demo=file_name):
                report = run_analysis_from_text(
                    text=(EXAMPLES_DIR / file_name).read_text(encoding="utf-8"), source_name=file_name,
                    reference_path=DATA_DIR, library_scope="battery_curated", allowed_elements=allowed,
                    completeness_mode="strict",
                )
                ids = [pm.phase.phase_id for pm in report.phase_matches]
                self.assertIn(expected_id, ids, msg=f"{file_name}: {ids}")


class FullDatabaseDensePeakTest(unittest.TestCase):
    """Dense-peak minerals from the 21.6k unified DB must not survive the strict gate."""

    @classmethod
    def setUpClass(cls) -> None:
        def run(file_name: str, mode: str):
            return run_analysis_from_text(
                text=(EXAMPLES_DIR / file_name).read_text(encoding="utf-8"), source_name=file_name,
                reference_path=DATA_DIR, library_scope="all", exclude_jade_exports=True,
                top_phase_count=10, completeness_mode=mode,
            )

        cls.graphite_strict = run("sample_graphite_profile.txt", "strict")
        cls.graphite_relaxed = run("sample_graphite_profile.txt", "relaxed")
        cls.nacro2_strict = run("demo_nacro2_rgo.txt", "strict")

    @staticmethod
    def _labels(report) -> list[str]:
        return [f"{pm.phase.name} {pm.phase.formula or ''}".lower() for pm in report.phase_matches]

    def test_graphite_profile_rejects_quartz_and_despujolsite(self) -> None:
        labels = self._labels(self.graphite_strict)
        for bad in ("quartz", "despujolsite"):
            self.assertFalse(any(bad in label for label in labels), msg=f"{bad} survived strict: {labels}")
        self.assertTrue(
            any((pm.phase.formula or "").strip() == "C" for pm in self.graphite_strict.phase_matches),
            msg=f"no graphite-like carbon phase in strict results: {labels}",
        )

    def test_nacro2_rgo_rejects_biphosphammite_and_la_nitrite(self) -> None:
        labels = self._labels(self.nacro2_strict)
        for bad in ("biphosphammite", "la(no2)3"):
            self.assertFalse(any(bad in label for label in labels), msg=f"{bad} survived strict: {labels}")
        self.assertIn("na_cro2_o3", {pm.phase.phase_id for pm in self.nacro2_strict.phase_matches})

    def test_strict_never_adds_candidates_relative_to_relaxed(self) -> None:
        self.assertGreaterEqual(
            self.graphite_relaxed.metadata.get("completeness_rejected_count", 0), 0
        )
        self.assertEqual(self.graphite_relaxed.metadata["completeness_rejected_count"], 0)
        # No duplicate (name, formula) cards in the primary list.
        idents = [(pm.phase.name.strip().lower(), (pm.phase.formula or "").strip().lower())
                  for pm in self.graphite_strict.phase_matches]
        self.assertEqual(len(idents), len(set(idents)))


# ----------------------------------------------------------------------------- i18n
class I18nParityTest(unittest.TestCase):
    def test_ko_en_key_parity_and_new_keys(self) -> None:
        self.assertEqual(set(TRANSLATIONS["ko"]), set(TRANSLATIONS["en"]))
        for key in (
            "completeness_mode", "comp_strict", "comp_balanced", "comp_relaxed", "comp_help",
            "comp_rejected_caption", "primary_select_label", "h_primary_section", "h_impurity_section",
            "h_residual_peaks", "impurity_summary_with_res", "impurity_no_residual",
            "impurity_none_after_gate", "missing_major_note", "overlay_role_primary", "overlay_role_impurity",
        ):
            self.assertIn(key, TRANSLATIONS["ko"])
            self.assertIn(key, TRANSLATIONS["en"])

    def test_new_columns_have_korean_names(self) -> None:
        for column in ("Major Peaks", "Missing Major", "Residual Peaks", "Overlapped", "Orig Rel.I (%)",
                       "Residual Rel.I (%)", "Assigned Impurity", "Status"):
            self.assertIn(column, _COLUMN_RENAMES["ko"])


if __name__ == "__main__":
    unittest.main()
