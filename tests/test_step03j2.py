import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "scripts")
)

from step03j2a_zhu_replay import normalize_integer
from step03j2b_zhu_aggregation import deletion_range
from step03j2c_zhu_verify import (
    complete_replay,
    compare_tables,
)


def fixture():
    return pd.DataFrame([{
        "cell_type": "IN_combined",
        "gene": "GATAD2B",
        "contrast": "prenatal_vs_postnatal",
        "metric": "distributed_pooled_cpm",
        "min_nuclei": 50,
        "n_a": 2,
        "n_b": 2,
        "mean_a": 3.0,
        "mean_b": 1.0,
        "delta": -2.0,
        "ratio": 1 / 3,
        "deletion_min": -3.0,
        "deletion_max": -1.0,
        "deletion_stable": True,
    }])


class TestZhuReplay(unittest.TestCase):

    def test_integer(self):
        frame = pd.DataFrame({"count": ["0", "1", "12"]})
        result = normalize_integer(frame, ["count"])

        self.assertEqual(result["count"].tolist(), [0, 1, 12])

    def test_invalid_counts(self):
        for value in ["-1", "1.5", "nan", "inf"]:
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    normalize_integer(
                        pd.DataFrame({"count": [value]}),
                        ["count"],
                    )

    def test_deletion_range(self):
        low, high = deletion_range(
            np.array([2.0, 4.0]),
            np.array([0.0, 2.0]),
        )

        self.assertEqual(low, -4.0)
        self.assertEqual(high, 0.0)

    def test_deletion_scenario_count(self):
        table = complete_replay(fixture())

        self.assertEqual(
            int(table.iloc[0]["deletion_scenarios"]), 8
        )

    def test_exact_reconciliation(self):
        table = complete_replay(fixture())

        result = compare_tables(table, table.copy())

        self.assertEqual(result["rows"], 1)
        self.assertEqual(result["deletion_scenarios"], 8)

    def test_numeric_disagreement(self):
        table = complete_replay(fixture())
        reference = table.copy()

        reference["delta_b_minus_a"] = -9.0

        with self.assertRaises(AssertionError):
            compare_tables(table, reference)

    def test_duplicate_key(self):
        table = complete_replay(fixture())

        duplicated = pd.concat([table, table])

        with self.assertRaises(ValueError):
            compare_tables(duplicated, table)

    def test_stability_disagreement(self):
        table = complete_replay(fixture())
        reference = table.copy()

        reference["deletion_sign_stable"] = False

        with self.assertRaises(ValueError):
            compare_tables(table, reference)


if __name__ == "__main__":
    unittest.main()
