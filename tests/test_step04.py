import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "scripts")
)

from step04a2_cross_atlas_development import (
    harmonize,
    log_ratio,
    deletion_range,
)

from step04b1_paired_neuronal_development import (
    group_identity,
)

from step04c2_nurd_ratio_decomposition import (
    decomposition,
)

from step04d1_final_robustness import effect


class TestStage04(unittest.TestCase):

    def test_harmonization(self):
        self.assertEqual(
            harmonize("BrainSpan", "14–26 pcw"),
            "fetal",
        )

        self.assertEqual(
            harmonize("Wang", "Infancy"),
            "infant",
        )

        self.assertEqual(
            harmonize("Velmeshev", "0-1 years"),
            "infant",
        )

        self.assertEqual(
            harmonize("Zhu", "unknown"),
            "other",
        )

    def test_ratio_zero(self):
        self.assertEqual(log_ratio(4, 2), -1)
        self.assertTrue(np.isnan(log_ratio(0, 1)))
        self.assertTrue(np.isnan(log_ratio(1, 0)))

    def test_deletion_stability(self):
        result = deletion_range(
            np.array([3.0, 4.0]),
            np.array([1.0, 2.0]),
        )

        self.assertEqual(
            result["deletion_scenarios"], 8
        )

        self.assertLess(
            result["deletion_delta_max"], 0
        )

    def test_cell_group_identity(self):
        self.assertEqual(group_identity("ExNeu"), "EN")
        self.assertEqual(group_identity("IN_combined"), "IN")
        self.assertIsNone(group_identity("Astrocyte"))

    def test_ratio_decomposition(self):
        a = pd.DataFrame({
            "A": [1.0, 2.0],
            "B": [3.0, 4.0],
        })

        b = pd.DataFrame({
            "A": [2.0, 3.0],
            "B": [2.0, 3.0],
        })

        result = decomposition(a, b, "A", "B")

        self.assertAlmostEqual(result["delta_log2_A"], 1)
        self.assertAlmostEqual(result["delta_log2_B"], -1)
        self.assertAlmostEqual(result["delta_log2_BA"], -2)
        self.assertAlmostEqual(result["identity_residual"], 0)

    def test_coverage_hold(self):
        result = effect(
            np.array([1.0, 2.0]),
            np.array([0.5]),
        )

        self.assertEqual(result["status"], "COVERAGE_HOLD")


if __name__ == "__main__":
    unittest.main()
