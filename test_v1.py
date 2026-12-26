import unittest
import numpy as np
from scipy.stats import linregress
from discovery import ulm
from benchmark import evaluate, sensitizer


class AuditTests(unittest.TestCase):
    def test_direction(self):
        self.assertFalse(sensitizer(-0.5))
        self.assertTrue(sensitizer(-0.501))
        self.assertFalse(sensitizer(1))

    def test_slope(self):
        x = np.array([1., -1., 0., 0., 1.])
        y = np.array([4., -2., 1., 0., 2.])
        ref = linregress(x, y)
        self.assertAlmostEqual(ulm(x, y), ref.slope / ref.stderr)

    def test_empty(self):
        with self.assertRaises(ValueError):
            evaluate([])
