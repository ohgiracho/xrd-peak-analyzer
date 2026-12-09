from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from xrd_analyzer.open_reference_formats import (
    build_reference_library_from_amc,
    build_reference_library_from_rruff_dif,
)


RRUFF_SAMPLE = """Halite
RRUFF sample import
2-THETA   INTENSITY   D-SPACING   H   K   L
27.36 100.0 3.2580 1 1 1
31.70 55.0 2.8220 2 0 0
45.45 15.0 1.9960 2 2 0
"""


AMC_SAMPLE = """Periclase
MgO
_database_code_amcsd 0000001
4.210 4.210 4.210 90 90 90 Fm3m
atom
Mg1 0 0 0
O1 1/2 1/2 1/2
"""


class OpenReferenceFormatsTest(unittest.TestCase):
    def test_rruff_dif_text_builds_reference_library(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            sample_path = Path(tmp_dir) / "halite.dif"
            sample_path.write_text(RRUFF_SAMPLE, encoding="utf-8")

            library, skipped = build_reference_library_from_rruff_dif([sample_path])

        self.assertEqual(len(skipped), 0)
        self.assertEqual(len(library["phases"]), 1)
        phase = library["phases"][0]
        self.assertEqual(phase["name"], "Halite")
        self.assertGreaterEqual(len(phase["peaks"]), 3)
        self.assertEqual(phase["peaks"][0]["hkl"], "1 1 1")

    def test_amc_text_builds_reference_library_with_space_group_alias(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            sample_path = Path(tmp_dir) / "periclase.amc"
            sample_path.write_text(AMC_SAMPLE, encoding="utf-8")

            library, skipped = build_reference_library_from_amc([sample_path], max_files=1)

        self.assertEqual(len(skipped), 0)
        self.assertEqual(len(library["phases"]), 1)
        phase = library["phases"][0]
        self.assertEqual(phase["name"], "Periclase")
        self.assertTrue(any(42.5 <= peak["two_theta"] <= 43.5 for peak in phase["peaks"]))


if __name__ == "__main__":
    unittest.main()
