from __future__ import annotations

import json
import math
from pathlib import Path
import tempfile
import unittest

from xrd_analyzer.analysis import run_analysis
from xrd_analyzer.jade_txt import build_reference_library_from_jade_cards
from xrd_analyzer.parser import parse_txt_file
from xrd_analyzer.peak_detection import detect_peaks


PROJECT_ROOT = Path(__file__).resolve().parents[1]


class SmokeTest(unittest.TestCase):
    def test_sample_graphite_profile_matches_graphite(self) -> None:
        report = run_analysis(
            input_path=PROJECT_ROOT / "examples" / "sample_graphite_profile.txt",
            reference_path=PROJECT_ROOT / "data" / "reference_library.sample.json",
            input_kind="profile",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=3,
        )
        self.assertGreaterEqual(len(report.detected_peaks), 3)
        self.assertEqual(report.phase_matches[0].phase.phase_id, "graphite_2h")
        self.assertGreater(report.phase_matches[0].score, 0.7)

    def test_sample_nacro2_peaklist_matches_nacro2(self) -> None:
        report = run_analysis(
            input_path=PROJECT_ROOT / "examples" / "sample_nacro2_peaklist.txt",
            reference_path=PROJECT_ROOT / "data" / "reference_library.na_cro2.json",
            input_kind="peak-list",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=3,
        )
        self.assertEqual(report.phase_matches[0].phase.phase_id, "na_cro2_o3")
        self.assertGreater(report.phase_matches[0].score, 0.75)

    def test_sample_nacro2_peaklist_matches_nacro2_from_data_folder(self) -> None:
        report = run_analysis(
            input_path=PROJECT_ROOT / "examples" / "sample_nacro2_peaklist.txt",
            reference_path=PROJECT_ROOT / "data",
            input_kind="peak-list",
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_separation=0.25,
            tolerance=0.25,
            top_phase_count=5,
        )
        self.assertEqual(report.phase_matches[0].phase.phase_id, "na_cro2_o3")
        self.assertGreaterEqual(report.metadata["reference_phase_count"], 10)

    def test_single_weak_peak_does_not_create_reliable_phase_match(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            input_path = Path(tmp_dir) / "single_peak.txt"
            input_path.write_text("78.56 100\n", encoding="utf-8")

            report = run_analysis(
                input_path=input_path,
                reference_path=PROJECT_ROOT / "data",
                input_kind="peak-list",
                wavelength=1.5406,
                min_relative_intensity=5.0,
                min_separation=0.25,
                tolerance=0.25,
                top_phase_count=5,
            )

        self.assertEqual(len(report.phase_matches), 0)
        warnings = report.metadata.get("warnings") or []
        self.assertTrue(any("No reliable phase candidate" in warning for warning in warnings))

    def test_data_folder_contains_ncm622_reference(self) -> None:
        data_files = sorted((PROJECT_ROOT / "data").glob("*.json"))
        phase_ids: set[str] = set()
        for data_file in data_files:
            payload = json.loads(data_file.read_text(encoding="utf-8"))
            phase_ids.update(phase["phase_id"] for phase in payload.get("phases", []))
        self.assertIn("ncm622_layered", phase_ids)

    def test_sample_jade_measurement_export_is_parsed_as_profile(self) -> None:
        measurement = parse_txt_file(
            PROJECT_ROOT / "examples" / "sample_jade_measurement_export.txt",
            input_kind="auto",
            wavelength=1.5406,
        )
        self.assertEqual(measurement.kind, "profile")
        self.assertGreaterEqual(len(measurement.raw_points), 10)
        self.assertTrue(measurement.metadata.get("jade_export"))

    def test_sample_jade_card_export_builds_reference_phase(self) -> None:
        library, skipped = build_reference_library_from_jade_cards(
            [PROJECT_ROOT / "examples" / "sample_jade_card_export.txt"]
        )
        self.assertEqual(len(skipped), 0)
        self.assertEqual(len(library["phases"]), 1)
        phase = library["phases"][0]
        self.assertEqual(phase["name"], "Lithium Gallium Selenium")
        self.assertEqual(phase["formula"], "LiGaSe2")
        self.assertGreaterEqual(len(phase["peaks"]), 8)

    def test_detect_peaks_finds_broad_profile_peaks(self) -> None:
        raw_points: list[tuple[float, float]] = []
        for step_index in range(int((80.0 - 10.0) / 0.02) + 1):
            two_theta = 10.0 + step_index * 0.02
            intensity = 120.0
            for center, amplitude, sigma in (
                (18.60, 720.0, 0.22),
                (44.40, 1000.0, 0.26),
                (64.40, 520.0, 0.24),
            ):
                exponent = -((two_theta - center) ** 2) / (2.0 * sigma * sigma)
                intensity += amplitude * math.exp(exponent)
            raw_points.append((two_theta, intensity))

        peaks = detect_peaks(
            raw_points=raw_points,
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_prominence=3.0,
        )
        positions = [peak.two_theta for peak in peaks]

        self.assertTrue(any(abs(position - 18.60) <= 0.12 for position in positions))
        self.assertTrue(any(abs(position - 44.40) <= 0.12 for position in positions))
        self.assertTrue(any(abs(position - 64.40) <= 0.12 for position in positions))

    def test_detect_peaks_collapses_dense_low_angle_ripples(self) -> None:
        raw_points: list[tuple[float, float]] = []
        for step_index in range(int((80.0 - 10.0) / 0.02) + 1):
            two_theta = 10.0 + step_index * 0.02
            intensity = 280.0

            # Low-angle ripple region that should not become dozens of fake peaks.
            if 10.0 <= two_theta <= 25.0:
                intensity += 85.0 * (1.0 + math.sin((two_theta - 10.0) * 8.0))

            for center, amplitude, sigma in (
                (26.20, 1500.0, 0.38),
                (44.70, 920.0, 0.30),
                (65.00, 380.0, 0.28),
            ):
                exponent = -((two_theta - center) ** 2) / (2.0 * sigma * sigma)
                intensity += amplitude * math.exp(exponent)
            raw_points.append((two_theta, intensity))

        peaks = detect_peaks(
            raw_points=raw_points,
            wavelength=1.5406,
            min_relative_intensity=5.0,
            min_prominence=3.0,
        )
        positions = [peak.two_theta for peak in peaks]

        self.assertLessEqual(len(peaks), 10)
        self.assertTrue(any(abs(position - 26.20) <= 0.20 for position in positions))
        self.assertTrue(any(abs(position - 44.70) <= 0.20 for position in positions))
        self.assertTrue(any(abs(position - 65.00) <= 0.25 for position in positions))


if __name__ == "__main__":
    unittest.main()
