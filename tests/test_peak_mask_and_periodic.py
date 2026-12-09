"""Peak masking (substrate / carbon exclusion), element-filter semantics and periodic-table helpers."""
from __future__ import annotations

import math
from pathlib import Path
import unittest

from xrd_analyzer.analysis import _filter_phases, run_analysis, run_analysis_from_text
from xrd_analyzer.models import Phase, ReferencePeak
from xrd_analyzer.periodic_table import (
    ACTINIDE_ROW,
    ATOMIC_NUMBER,
    F_BLOCK_PLACEHOLDERS,
    FILTERABLE_ELEMENTS,
    GRID_COLUMNS,
    GRID_ROWS,
    LANTHANIDE_ROW,
    PERIODIC_TABLE,
    apply_element_selection,
    element_state,
    normalize_element_selection,
    summarize_element_selection,
)
from xrd_analyzer.reference_db import extract_elements, load_reference_library
from xrd_analyzer.web_charts import build_diffraction_figure
from xrd_analyzer.web_i18n import TRANSLATIONS, t, translate_warning


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
EXAMPLES_DIR = PROJECT_ROOT / "examples"

# O3-NaCrO2 peak list (x0.8) plus a dominant graphite (002) reflection from a carbon additive.
NACRO2_WITH_GRAPHITE = """# Synthetic O3-NaCrO2 + graphite (002)
# Columns: 2theta intensity
16.60 75.28
26.52 100.0
33.64 25.68
35.32 19.60
36.56 29.04
41.74 80.00
45.20 13.04
53.70 17.28
58.56 29.84
62.50 27.20
64.96 13.36
70.68 14.56
72.88 17.60
"""
GRAPHITE_2THETA = 26.52
CHEM = {"Na", "Cr", "O", "C"}


def _carbon_phase_ids() -> set[str]:
    phases, _ = load_reference_library(
        DATA_DIR, wavelength=1.5406, scope="battery_curated", exclude_jade_exports=True,
    )
    return {p.phase_id for p in phases if extract_elements(p.formula, p.name) == {"C"}}


def _analyze(**kwargs):
    return run_analysis_from_text(
        text=NACRO2_WITH_GRAPHITE,
        source_name="nacro2_graphite.txt",
        reference_path=DATA_DIR,
        input_kind="peak-list",
        library_scope="battery_curated",
        allowed_elements=CHEM,
        **kwargs,
    )


def _phase(phase_id: str, formula: str) -> Phase:
    return Phase(phase_id=phase_id, name=formula, formula=formula,
                 peaks=[ReferencePeak(two_theta=20.0, relative_intensity=100.0)])


# =============================================================================== peak masking
class PeakMaskingTest(unittest.TestCase):
    def test_mask_removes_peak_renormalizes_and_keeps_detected(self) -> None:
        report = _analyze(excluded_peak_positions=[26.5])

        # detected_peaks is untouched (raw record of the pattern, still includes graphite).
        self.assertEqual(len(report.detected_peaks), 13)
        self.assertTrue(any(abs(p.two_theta - GRAPHITE_2THETA) < 1e-6 for p in report.detected_peaks))

        # The masked peak is recorded in metadata and never reaches the matching pool.
        excluded = report.metadata["excluded_peaks"]
        self.assertEqual(len(excluded), 1)
        self.assertAlmostEqual(excluded[0].two_theta, GRAPHITE_2THETA, places=6)
        self.assertAlmostEqual(excluded[0].relative_intensity, 100.0, places=6)  # original value kept
        self.assertFalse(any(abs(p.two_theta - 26.5) <= 0.30 for p in report.matching_peaks))
        self.assertEqual(len(report.matching_peaks), 12)

        # Strongest remaining sample peak (41.74 deg) is re-normalized cleanly to 100 %.
        strongest = max(report.matching_peaks, key=lambda p: p.relative_intensity)
        self.assertAlmostEqual(strongest.two_theta, 41.74, places=6)
        self.assertEqual(strongest.relative_intensity, 100.0)
        p_16 = next(p for p in report.matching_peaks if abs(p.two_theta - 16.60) < 1e-6)
        self.assertAlmostEqual(p_16.relative_intensity, round(75.28 / 80.0 * 100.0, 2), places=6)
        self.assertAlmostEqual(p_16.intensity, 75.28, places=6)  # raw intensity preserved

        params = report.metadata["analysis_params"]
        self.assertEqual(params["excluded_peak_positions"], [26.5])
        self.assertAlmostEqual(params["excluded_peak_tolerance"], 0.30, places=6)
        self.assertTrue(any(w.startswith("Excluded 1 peak(s)") for w in report.metadata["warnings"]))

    def test_mask_prevents_false_carbon_assignment(self) -> None:
        carbon_ids = _carbon_phase_ids()
        self.assertTrue(carbon_ids, "curated library should contain a carbon-only (graphite) phase")

        # Control: without masking the 26.52 deg peak is explained by graphite.
        unmasked = _analyze()
        self.assertEqual(unmasked.metadata["excluded_peaks"], [])
        self.assertEqual(unmasked.metadata["analysis_params"]["excluded_peak_positions"], [])
        graphite_interp = next(
            pi for pi in unmasked.peak_interpretations
            if abs(pi.observed_peak.two_theta - GRAPHITE_2THETA) < 1e-6
        )
        self.assertTrue(any(c.phase_id in carbon_ids for c in graphite_interp.candidate_matches))

        # Masked: no carbon phase is matched or suggested anywhere, primary phase is unchanged.
        masked = _analyze(excluded_peak_positions=[26.5])
        matched_ids = {pm.phase.phase_id for pm in masked.phase_matches + masked.impurity_phase_matches}
        self.assertFalse(matched_ids & carbon_ids)
        for pi in masked.peak_interpretations:
            self.assertFalse({c.phase_id for c in pi.candidate_matches} & carbon_ids)
        self.assertFalse(any(abs(p.two_theta - GRAPHITE_2THETA) < 0.3 for p in masked.unexplained_peaks))
        self.assertTrue(masked.phase_matches)
        self.assertEqual(masked.phase_matches[0].phase.phase_id, "na_cro2_o3")

    def test_explicit_tolerance_and_position_normalization(self) -> None:
        # 26.40 is 0.12 deg away: masked by the default (>= 0.30) window, kept by a 0.05 window.
        wide = _analyze(excluded_peak_positions=[26.40, 26.40000001])
        self.assertEqual(len(wide.metadata["excluded_peaks"]), 1)
        self.assertEqual(wide.metadata["analysis_params"]["excluded_peak_positions"], [26.4])

        narrow = _analyze(excluded_peak_positions=[26.40], excluded_peak_tolerance=0.05)
        self.assertEqual(narrow.metadata["excluded_peaks"], [])
        self.assertTrue(any(abs(p.two_theta - GRAPHITE_2THETA) < 1e-6 for p in narrow.matching_peaks))

    def test_masking_continuous_profile(self) -> None:
        # Synthetic profile: flat background + sample peaks + a dominant graphite (002) at 26.5 deg.
        sigma = 0.25 / 2.3548
        lines = []
        for i in range(int((70.0 - 12.0) / 0.02) + 1):
            x = 12.0 + i * 0.02
            y = 120.0
            for centre, height in ((16.6, 700.0), (26.5, 1000.0), (41.7, 800.0), (58.5, 300.0)):
                y += height * math.exp(-0.5 * ((x - centre) / sigma) ** 2)
            lines.append(f"{x:.2f} {y:.3f}")
        report = run_analysis_from_text(
            text="\n".join(lines), source_name="profile.xy", reference_path=DATA_DIR,
            input_kind="profile", library_scope="battery_curated", excluded_peak_positions=[26.5],
        )
        self.assertTrue(any(abs(p.two_theta - 26.5) <= 0.1 for p in report.detected_peaks))
        self.assertTrue(report.metadata["excluded_peaks"])
        self.assertTrue(all(abs(p.two_theta - 26.5) <= 0.30 for p in report.metadata["excluded_peaks"]))
        self.assertTrue(all(abs(p.two_theta - 26.5) > 0.30 for p in report.matching_peaks))
        self.assertEqual(max(p.relative_intensity for p in report.matching_peaks), 100.0)

    def test_masking_every_peak_raises(self) -> None:
        text = (EXAMPLES_DIR / "sample_graphite_peaklist.txt").read_text(encoding="utf-8")
        with self.assertRaises(ValueError) as ctx:
            run_analysis_from_text(
                text=text, source_name="graphite.txt", reference_path=DATA_DIR, input_kind="peak-list",
                excluded_peak_positions=[26.52, 42.40, 44.50, 54.60, 77.50],
            )
        self.assertIn("All detected peaks were excluded by peak masking", str(ctx.exception))

    def test_chart_draws_excluded_peaks_as_grey_crosses(self) -> None:
        report = _analyze(excluded_peak_positions=[26.5])
        fig = build_diffraction_figure(report, selected_phase_ids=[], lang="en")
        traces = [tr for tr in fig.data if tr.name == t("en", "ch_excluded_peaks")]
        self.assertEqual(len(traces), 1)
        self.assertEqual(traces[0].marker.symbol, "x")
        self.assertEqual(traces[0].marker.color, "#A1A1AA")
        self.assertAlmostEqual(traces[0].x[0], GRAPHITE_2THETA, places=6)

        plain = build_diffraction_figure(_analyze(), selected_phase_ids=[], lang="ko")
        self.assertFalse([tr for tr in plain.data if tr.name == t("ko", "ch_excluded_peaks")])

    def test_mask_warning_is_translated(self) -> None:
        report = _analyze(excluded_peak_positions=[26.5])
        warning = next(w for w in report.metadata["warnings"] if w.startswith("Excluded"))
        ko = translate_warning(warning, "ko")
        self.assertNotEqual(ko, warning)
        self.assertIn("26.50", ko)


# =============================================================================== element filter
class ElementFilterTest(unittest.TestCase):
    def setUp(self) -> None:
        self.phases = [
            _phase("linio2", "LiNiO2"),
            _phase("licoo2", "LiCoO2"),
            _phase("nio", "NiO"),
            _phase("li2co3", "Li2CO3"),
            _phase("ncm", "LiNi0.6Co0.2Mn0.2O2"),
        ]

    def _ids(self, **kwargs) -> set[str]:
        args = dict(required_elements=set(), allowed_elements=set(), excluded_elements=set(),
                    exclude_exotic_high_pressure=False)
        args.update(kwargs)
        return {p.phase_id for p in _filter_phases(self.phases, **args)}

    def test_required_elements_are_implicitly_allowed(self) -> None:
        kept = self._ids(required_elements={"Li"}, allowed_elements={"Ni", "Co", "Mn", "O"})
        self.assertEqual(kept, {"linio2", "licoo2", "ncm"})  # NiO lacks Li, Li2CO3 has C

    def test_excluded_and_allowed_only_still_apply(self) -> None:
        self.assertEqual(
            self._ids(required_elements={"Li"}, allowed_elements={"Ni", "Co", "Mn", "O"}, excluded_elements={"Co"}),
            {"linio2"},
        )
        self.assertEqual(self._ids(allowed_elements={"Ni", "O"}), {"nio"})
        self.assertEqual(len(self._ids()), len(self.phases))

    def test_pipeline_required_li_with_allowed_tm_oxide(self) -> None:
        report = run_analysis(
            input_path=EXAMPLES_DIR / "demo_ncm622_pristine.txt",
            reference_path=DATA_DIR,
            input_kind="profile",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=5,
            library_scope="battery_curated",
            required_elements={"Li"},
            allowed_elements={"Ni", "Co", "Mn", "O"},
            exclude_jade_exports=True,
        )
        self.assertEqual(report.phase_matches[0].phase.phase_id, "ncm622_layered")


# =============================================================================== periodic table
class PeriodicTableLayoutTest(unittest.TestCase):
    def test_layout_is_complete_and_geometrically_exact(self) -> None:
        self.assertEqual([tile.z for tile in PERIODIC_TABLE], list(range(1, 119)))
        symbols = [tile.sym for tile in PERIODIC_TABLE]
        self.assertEqual(len(symbols), len(set(symbols)))
        coords = [(tile.row, tile.col) for tile in PERIODIC_TABLE]
        self.assertEqual(len(coords), len(set(coords)), "duplicate grid coordinates")
        for tile in PERIODIC_TABLE:
            self.assertIn(tile.row, GRID_ROWS)
            self.assertTrue(1 <= tile.col <= GRID_COLUMNS)
        for slot in F_BLOCK_PLACEHOLDERS:
            self.assertNotIn(slot, coords)

        # H..Lr and the f-block (Ac..U for the filterable actinides) are all present.
        self.assertEqual(ATOMIC_NUMBER["H"], 1)
        self.assertEqual(ATOMIC_NUMBER["Lr"], 103)
        for sym in ("Ac", "Th", "Pa", "U"):
            self.assertIn(sym, ATOMIC_NUMBER)
        for sym in FILTERABLE_ELEMENTS:
            self.assertIn(sym, ATOMIC_NUMBER, msg=f"{sym} missing from periodic layout")

        pos = {tile.sym: (tile.row, tile.col) for tile in PERIODIC_TABLE}
        expected = {
            "H": (1, 1), "He": (1, 18), "Li": (2, 1), "B": (2, 13), "Ne": (2, 18), "Al": (3, 13),
            "K": (4, 1), "Sc": (4, 3), "Kr": (4, 18), "Xe": (5, 18), "Cs": (6, 1), "Ba": (6, 2),
            "Hf": (6, 4), "Rn": (6, 18), "Fr": (7, 1), "Rf": (7, 4), "Og": (7, 18),
            "La": (LANTHANIDE_ROW, 3), "Lu": (LANTHANIDE_ROW, 17),
            "Ac": (ACTINIDE_ROW, 3), "Th": (ACTINIDE_ROW, 4), "U": (ACTINIDE_ROW, 6), "Lr": (ACTINIDE_ROW, 17),
        }
        for sym, coord in expected.items():
            self.assertEqual(pos[sym], coord, msg=sym)

    def test_brush_modes_are_mutually_exclusive_toggles(self) -> None:
        req, allow, excl = set(), set(), set()
        req, allow, excl = apply_element_selection("Li", req, allow, excl, "required")
        self.assertEqual((req, allow, excl), ({"Li"}, set(), set()))
        req, allow, excl = apply_element_selection("Li", req, allow, excl, "allowed")
        self.assertEqual((req, allow, excl), (set(), {"Li"}, set()))
        req, allow, excl = apply_element_selection("Li", req, allow, excl, "excluded")
        self.assertEqual((req, allow, excl), (set(), set(), {"Li"}))
        req, allow, excl = apply_element_selection("Li", req, allow, excl, "excluded")  # toggle off
        self.assertEqual((req, allow, excl), (set(), set(), set()))

        # Inconsistent input (Co in two sets) is repaired by the next click on that element.
        req, allow, excl = apply_element_selection("Co", {"Co"}, {"Co", "O"}, set(), "allowed")
        self.assertEqual((req, allow, excl), (set(), {"O"}, set()))

        # Many clicks never leave an element in more than one group.
        req, allow, excl = set(), set(), set()
        for sym, mode in [("Ni", "required"), ("Ni", "allowed"), ("O", "allowed"), ("C", "excluded"),
                          ("O", "required"), ("C", "cycle"), ("Mn", "cycle"), ("Mn", "cycle")]:
            req, allow, excl = apply_element_selection(sym, req, allow, excl, mode)
            self.assertFalse(req & allow or req & excl or allow & excl)
        self.assertEqual((req, allow, excl), ({"O"}, {"Ni", "Mn"}, set()))

    def test_cycle_transitions_and_inputs_not_mutated(self) -> None:
        req, allow, excl = set(), set(), set()
        seen = []
        for _ in range(5):
            req, allow, excl = apply_element_selection("Fe", req, allow, excl, "cycle")
            seen.append(element_state("Fe", req, allow, excl))
        self.assertEqual(seen, ["required", "allowed", "excluded", "neutral", "required"])

        original = ({"Li"}, {"O"}, {"C"})
        frozen = tuple(set(s) for s in original)
        apply_element_selection("Li", *original, mode="excluded")
        self.assertEqual(original, frozen)
        with self.assertRaises(ValueError):
            apply_element_selection("Li", set(), set(), set(), "bogus")

    def test_summary_and_normalization(self) -> None:
        summary = summarize_element_selection({"Li"}, {"O", "Ni", "Co"}, set())
        self.assertEqual(summary["required"], ["Li"])
        self.assertEqual(summary["allowed"], ["O", "Co", "Ni"])  # atomic-number order
        self.assertEqual(summary["excluded"], [])
        self.assertEqual(summary["counts"], {"required": 1, "allowed": 3, "excluded": 0})
        self.assertEqual(summary["total"], 4)
        self.assertFalse(summary["is_empty"])
        self.assertTrue(summarize_element_selection([], [], [])["is_empty"])

        req, allow, excl = normalize_element_selection(["Li", "O"], ["Li", "Ni", "C"], ["C", "O"])
        self.assertEqual((req, allow, excl), ({"Li", "O"}, {"Ni"}, {"C"}))


class I18nParityTest(unittest.TestCase):
    def test_ko_en_key_parity(self) -> None:
        self.assertEqual(set(TRANSLATIONS["ko"]), set(TRANSLATIONS["en"]))
        for key in ("pt_open", "pt_dialog_title", "mask_title", "mask_restore_all", "ch_excluded_peaks"):
            self.assertIn(key, TRANSLATIONS["ko"])


if __name__ == "__main__":
    unittest.main()
