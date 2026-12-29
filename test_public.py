import unittest
import numpy as np
import pandas as pd
from public_extension import center, regional, competitive


class PublicTests(unittest.TestCase):
    def test_rank_center(self):
        a = pd.Series([4, 2, 2, 5, 1, 9])
        g = pd.Series([0, 0, 0, 1, 1, 1])
        z = center(a, g)
        self.assertAlmostEqual(z[1], z[2])
        self.assertTrue(np.allclose(z.groupby(g).sum(), 0))

    def test_chromosome_boundary(self):
        f = pd.DataFrame(dict(chrom=["1"]*21+["2"]*21, pos=list(range(21))*2,
                              geo_z=[-1.0]*21+[1.0]*21))
        self.assertEqual(regional(f).notna().sum(), 2)

    def test_stratified_variance(self):
        x = np.array([1., -1., 2., -2.])
        a = np.array([[1, 0, 1, 0], [1, 1, 0, 0]])
        score, se = competitive(a, x, np.array([0, 0, 1, 1]))
        self.assertAlmostEqual(score[0], 1.5)
        self.assertAlmostEqual(se[0], np.sqrt(5)/2)
        self.assertAlmostEqual(se[1], 0)
