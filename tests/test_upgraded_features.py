from __future__ import annotations

import gzip
import json
import math
from pathlib import Path
import tempfile
import unittest

from xrd_analyzer.analysis import run_analysis, run_analysis_from_text
from xrd_analyzer.battery_metrics import analyze_layered_oxide, compare_reports
from xrd_analyzer.models import Peak
from xrd_analyzer.parser import parse_txt_content
from xrd_analyzer.peak_detection import (
    _should_use_broad_fallback,
    compute_peak_fwhm_and_scherrer,
    detect_peaks,
    estimate_background,
)
from xrd_analyzer.reference_db import (
    JADE_EXPORT_FILENAME,
    _resolve_source_paths,
    extract_elements,
    load_reference_library,
)
from xrd_analyzer.view_model import build_dashboard_view_model, export_html_report, export_peaks_csv


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
EXAMPLES_DIR = PROJECT_ROOT / "examples"


class UpgradedFeaturesTest(unittest.TestCase):
    def test_strict_parser_rejects_prose_and_out_of_range_rows(self) -> None:
        prose = (
            "Input file: C:/some/path\n"
            "Peaks detected: 10 total\n"
            "Date 2026-12-08\n"
            "- 18.54 deg | rel.I 74.0 | d 4.7819 A\n"
        )
        with self.assertRaises(ValueError):
            parse_txt_content(prose, source_name="prose.txt", input_kind="auto", wavelength=1.5406)

        csv_with_outliers = (
            "two_theta,intensity\n"
            "0.1,500\n"
            "18.70,900\n"
            "36.76,650\n"
            "44.51,1000\n"
            "185.0,300\n"
        )
        meas = parse_txt_content(csv_with_outliers, source_name="peaks.csv", input_kind="auto", wavelength=1.5406)
        self.assertEqual(meas.kind, "peak-list")
        self.assertEqual(len(meas.peaks), 3)
        self.assertEqual(meas.metadata["dropped_out_of_range_rows"], 2)

    def test_extract_elements_handles_standard_and_spaced_formulas(self) -> None:
        self.assertEqual(extract_elements("LiNi0.6Co0.2Mn0.2O2"), {"Li", "Ni", "Co", "Mn", "O"})
        self.assertEqual(extract_elements("Cr Na2 O4"), {"Cr", "Na", "O"})
        self.assertEqual(extract_elements("Mg(OH)2"), {"Mg", "O", "H"})
        self.assertEqual(extract_elements("Na2Cr2O7!2H2O"), {"Na", "Cr", "O", "H"})
        self.assertEqual(extract_elements(None, "KV3P4O17"), {"K", "V", "P", "O"})
        self.assertEqual(extract_elements(None, "Na(NH4)CrO4*2H2O"), {"Na", "N", "H", "Cr", "O"})
        self.assertEqual(extract_elements(None, "Quartz"), set())

    def test_wavelength_conversion_shifts_reference_positions_for_co_ka(self) -> None:
        cu_phases, _ = load_reference_library(DATA_DIR, wavelength=1.5406, scope="battery_curated", exclude_jade_exports=True)
        co_phases, _ = load_reference_library(DATA_DIR, wavelength=1.7889, scope="battery_curated", exclude_jade_exports=True)
        cu_nco = next(p for p in cu_phases if p.phase_id == "na_cro2_o3")
        co_nco = next(p for p in co_phases if p.phase_id == "na_cro2_o3")
        self.assertAlmostEqual(cu_nco.peaks[0].d_spacing or 0.0, co_nco.peaks[0].d_spacing or 0.0, places=3)
        self.assertGreater(co_nco.peaks[0].two_theta, cu_nco.peaks[0].two_theta + 2.0)

    def test_background_and_valley_aware_fwhm_scherrer(self) -> None:
        pts: list[tuple[float, float]] = []
        # Synthesize a sloping background + two close peaks (doublet) + an isolated peak
        for i in range(int((70.0 - 15.0) / 0.02) + 1):
            x = 15.0 + i * 0.02
            bg = 200.0 + 180.0 * math.exp(-(x - 15.0) / 14.0)
            p1 = 1000.0 * math.exp(-0.5 * ((x - 30.0) / (0.28 / 2.3548)) ** 2)
            p2 = 750.0 * math.exp(-0.5 * ((x - 58.36) / (0.28 / 2.3548)) ** 2)
            p3 = 950.0 * math.exp(-0.5 * ((x - 58.72) / (0.28 / 2.3548)) ** 2)
            pts.append((x, bg + p1 + p2 + p3))

        bg_est = estimate_background(pts)
        self.assertEqual(len(bg_est), len(pts))
        peaks = detect_peaks(pts, wavelength=1.5406, min_relative_intensity=5.0, min_prominence=3.0, subtract_background=True)
        self.assertGreaterEqual(len(peaks), 2)
        fwhm_rows = compute_peak_fwhm_and_scherrer(pts, peaks, wavelength=1.5406, background=bg_est)
        self.assertGreaterEqual(len(fwhm_rows), 2)
        for row in fwhm_rows:
            self.assertGreater(row["fwhm_deg"], 0.15)
            self.assertLess(row["fwhm_deg"], 0.55)
            self.assertIsNotNone(row["crystallite_size_nm"])

    def test_demo_ncm622_pristine_and_battery_diagnostics(self) -> None:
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
            allowed_elements={"Li", "Ni", "Co", "Mn", "O"},
            exclude_jade_exports=True,
        )
        self.assertEqual(report.phase_matches[0].phase.phase_id, "ncm622_layered")
        self.assertGreater(report.phase_matches[0].score, 0.85)
        self.assertNotIn("reference_phase_names", report.metadata)

        diag = analyze_layered_oxide(report)
        self.assertTrue(diag["detected"])
        self.assertIsNotNone(diag["i003_i104_ratio"])
        self.assertGreater(diag["i003_i104_ratio"], 1.2)
        self.assertIsNotNone(diag["lattice"])
        self.assertAlmostEqual(diag["lattice"]["a_angstrom"], 2.866, delta=0.03)
        self.assertAlmostEqual(diag["lattice"]["c_angstrom"], 14.23, delta=0.08)

        vm = build_dashboard_view_model(report)
        self.assertEqual(vm["quality_tier"], "strong")
        csv_text = export_peaks_csv(report)
        html_text = export_html_report(report)
        self.assertIn("Scherrer D (nm)", csv_text)
        self.assertIn("NCM622-layered", html_text)

    def test_demo_nacro2_and_multi_pattern_compare(self) -> None:
        r_nco = run_analysis_from_text(
            text=(EXAMPLES_DIR / "demo_nacro2_rgo.txt").read_text(encoding="utf-8"),
            source_name="demo_nacro2_rgo.txt",
            reference_path=DATA_DIR,
            library_scope="battery_curated",
            required_elements={"Na", "Cr"},
        )
        self.assertEqual(r_nco.phase_matches[0].phase.phase_id, "na_cro2_o3")
        self.assertGreater(r_nco.phase_matches[0].score, 0.90)
        nco_lat = (r_nco.metadata.get("battery_diagnostics") or {}).get("lattice")
        self.assertIsNotNone(nco_lat)
        self.assertAlmostEqual(nco_lat["a_angstrom"], 2.975, delta=0.04)
        self.assertAlmostEqual(nco_lat["c_angstrom"], 15.97, delta=0.10)

        r_pristine = run_analysis(
            input_path=EXAMPLES_DIR / "demo_ncm622_pristine.txt",
            reference_path=DATA_DIR,
            input_kind="profile",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=5,
            library_scope="battery_curated",
        )
        r_cycled = run_analysis(
            input_path=EXAMPLES_DIR / "demo_ncm622_cycled.txt",
            reference_path=DATA_DIR,
            input_kind="profile",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=5,
            library_scope="battery_curated",
        )
        cmp_res = compare_reports([r_pristine, r_cycled], ["Pristine", "Cycled"])
        self.assertEqual(len(cmp_res["metric_rows"]), 2)
        self.assertGreaterEqual(len(cmp_res["shift_rows"]), 5)
        self.assertTrue(any(row["Status"] == "Shifted" for row in cmp_res["shift_rows"]))

    def test_curated_library_includes_sulfide_selenide_and_oxide_phases(self) -> None:
        phases, _ = load_reference_library(
            path=DATA_DIR,
            wavelength=1.5406,
            scope="battery_curated",
            exclude_jade_exports=True,
        )
        by_name = {ph.name: ph for ph in phases}
        expected = [
            "MoS2-2H (Molybdenite)",
            "Ni3S2 (Heazlewoodite)",
            "RuS2 (Laurite)",
            "MoSe2-2H",
            "NiSe2 (Penroseite)",
            "MoO2 (Tugarinovite)",
            "MoO3 (Molybdite)",
            "RuO2",
            "CuO (Tenorite)",
            "V2O5 (Shcherbinaite)",
            "Quartz-alpha",
        ]
        for name in expected:
            self.assertIn(name, by_name, msg=f"Missing curated phase: {name}")
            self.assertTrue(by_name[name].formula, msg=f"Missing formula for {name}")
            self.assertGreaterEqual(len(by_name[name].peaks), 4, msg=f"Too few peaks for {name}")

    def test_open_dbs_have_formulas_and_filter_silicates_from_sulfides(self) -> None:
        for fname in ("reference_library.amcsd_amc.json", "reference_library.rruff_dif.json"):
            gz_path = DATA_DIR / f"{fname}.gz"
            self.assertTrue(gz_path.exists(), msg=f"Missing compressed open DB: {gz_path}")
            fpath = gz_path if gz_path.exists() else (DATA_DIR / fname)
            phases, _ = load_reference_library(path=fpath, wavelength=1.5406, exclude_jade_exports=True)
            with_formula = sum(1 for ph in phases if (ph.formula or "").strip())
            self.assertGreater(with_formula / len(phases), 0.98, msg=f"Low formula coverage in {fname}")

        self.assertEqual(extract_elements("Ni3S2", "Heazlewoodite"), {"Ni", "S"})
        self.assertEqual(extract_elements("MoS2", "Molybdenite"), {"Mo", "S"})
        self.assertIn("Si", extract_elements("Al2.11Ca2Si1.11O16.25H16.5", "Stratlingite"))
        self.assertIn("Si", extract_elements("Cr1.68Mg3.16Si3.16O12", "Knorringite"))

    def test_unified_db_prefers_gzip_without_duplication_and_excludes_jade(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            sample_payload = {
                "phases": [
                    {
                        "phase_id": "test_phase",
                        "name": "TestPhase",
                        "formula": "LiFePO4",
                        "peaks": [{"two_theta": 25.0, "relative_intensity": 100.0}],
                    }
                ]
            }
            raw_path = tmp / "sample.json"
            gz_path = tmp / "sample.json.gz"
            raw_path.write_text(json.dumps(sample_payload), encoding="utf-8")
            with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
                json.dump(sample_payload, fh)

            resolved = _resolve_source_paths(tmp, scope="all", exclude_jade_exports=True)
            self.assertEqual(resolved, [gz_path])

        phases, sources = load_reference_library(
            path=DATA_DIR,
            wavelength=1.5406,
            scope="all",
            exclude_jade_exports=True,
        )
        self.assertGreater(len(phases), 40_000)
        names = {ph.name for ph in phases}
        self.assertIn("NCM622-layered", names)
        self.assertIn("MoS2-2H (Molybdenite)", names)
        self.assertNotIn(JADE_EXPORT_FILENAME, {p.name for p in sources})
        # Precomputed element index & JSON-safe serialization via models._json_dict_factory
        self.assertTrue(any(ph.phase_id.startswith("mp_") for ph in phases))
        self.assertTrue(any(ph.phase_id.startswith("cod_") for ph in phases))
        self.assertEqual(json.loads(json.dumps(phases[0].to_dict()))["phase_id"], phases[0].phase_id)

    def test_mp_and_cod_libraries_cover_battery_catalyst_and_hydrates(self) -> None:
        mp_path = DATA_DIR / "reference_library.mp_inorganic.json.gz"
        cod_path = DATA_DIR / "reference_library.cod_inorganic.json.gz"
        self.assertTrue(mp_path.exists(), msg="Missing Materials Project compressed library")
        self.assertTrue(cod_path.exists(), msg="Missing COD compressed library")

        phases, _ = load_reference_library(
            path=DATA_DIR,
            wavelength=1.5406,
            scope="all",
            exclude_jade_exports=True,
        )
        formulas = {(ph.formula or "").replace(" ", "") for ph in phases}
        for target in ("LiFePO4", "LiCoO2", "MoS2", "RuO2", "Ni3S2"):
            self.assertIn(target, formulas, msg=f"Missing key formula {target}")
        self.assertTrue(
            any("H2O" in (ph.formula or "") or ("H" in ph.elements and "O" in ph.elements and "Na" in ph.elements)
                for ph in phases if ph.phase_id.startswith("cod_")),
            msg="Expected hydrated/hydroxide Na-O-H phases from COD",
        )

    def test_broad_fallback_triggers_for_dense_noisy_peaks(self) -> None:
        dense_noisy = [
            Peak(
                two_theta=10.0 + i * 0.6,
                intensity=100.0,
                relative_intensity=50.0,
                d_spacing=2.0,
                source="detected",
            )
            for i in range(50)
        ]
        self.assertTrue(_should_use_broad_fallback(dense_noisy))
        sparse_sharp = [
            Peak(
                two_theta=15.0 + i * 4.0,
                intensity=100.0,
                relative_intensity=50.0,
                d_spacing=2.0,
                source="detected",
            )
            for i in range(10)
        ]
        self.assertFalse(_should_use_broad_fallback(sparse_sharp))


if __name__ == "__main__":
    unittest.main()
