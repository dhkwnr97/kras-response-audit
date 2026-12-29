import unittest
import numpy as np
import pandas as pd
from heterogeneity import decomposition, within, author_frame


class Diagnostics(unittest.TestCase):
    def test_subtraction(self):
        a = np.arange(20.)
        d = a / 2 + np.sin(a)
        drug, vehicle, total = decomposition(a, d, a)
        self.assertAlmostEqual(drug + vehicle, total)
        self.assertLess(total, 0)

    def test_strata(self):
        x = pd.DataFrame({"geo":[1,2,3,4],"diff":[4,3,2,1],"fitness":[1,1,2,2]})
        self.assertAlmostEqual(within(x, 2), -1)

    def test_no_alias_guessing(self):
        a = author_frame([("A",0.1,-2),("B",0.2,-2),("B",0.4,1),(123,0.1,1)])
        self.assertEqual(list(a.index), ["A"])
