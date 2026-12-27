import unittest

import numpy as np
import pandas as pd

from scripts.step03i4_wang_statistics import (
    exact_permutation,
    deletion_range,
    describe,
    bootstrap_two,
    holm,
    stage_contrast
)


class TestWangStatistics(unittest.TestCase):

    def test_exact_permutation(self):

        p,n=exact_permutation(
            np.array([0.,1.]),
            np.array([2.,3.])
        )

        self.assertEqual(n,6)
        self.assertAlmostEqual(p,1/3)

    def test_deletion(self):

        lo,hi=deletion_range(
            np.array([1.,2.]),
            np.array([3.,4.])
        )

        self.assertEqual(lo,1.)
        self.assertEqual(hi,3.)

    def test_direction(self):

        r=describe(
            np.array([4.,5.]),
            np.array([1.,2.])
        )

        self.assertTrue(
            r["deletion_direction_stable"]
        )

        self.assertLess(
            r["delta_b_minus_a"],0
        )

    def test_bootstrap_constant(self):

        lo,hi=bootstrap_two(
            np.array([1.,1.]),
            np.array([3.,3.])
        )

        self.assertEqual(lo,2.)
        self.assertEqual(hi,2.)

    def test_holm(self):

        df=pd.DataFrame({
            "p":[.01,.03,.04]
        })

        holm(df,"p","adjusted")

        np.testing.assert_allclose(
            df["adjusted"],
            [.03,.06,.06]
        )

    def test_family_confounding_hold(self):

        df=pd.DataFrame({

            "donor_id":[
                "ARK1","ARK2",
                "NIH-1","NIH-2"
            ],

            "stage":[
                "Second_trimester",
                "Second_trimester",
                "Infancy","Infancy"
            ],

            "nuclei":[100]*4,

            "matrix_CPM":[10.,11.,3.,4.]
        })

        result=stage_contrast(
            df,"test",
            ["Second_trimester"],
            ["Infancy"],
            "matrix_CPM",50,
            nominal_test=True
        )

        self.assertIsNone(
            result["nominal_p"]
        )

        self.assertEqual(
            result["status"],
            "DESCRIPTIVE_FAMILY_CONFOUNDING_HOLD"
        )


if __name__=="__main__":
    unittest.main()
