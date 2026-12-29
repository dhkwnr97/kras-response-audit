import unittest
import numpy as np
import pandas as pd
from contrast_audit import partition, same_vehicle
from rank_review import ordered


class ContrastTests(unittest.TestCase):
    def test_partition_with_ties_and_missing_fitness(self):
        x = pd.DataFrame({"geo":[7,2,3,4,5,1], "diff":[2,4,4,1,6,7],
                          "fitness":[3,1,1,np.nan,3,1]})
        (n,r,b,w), bins = partition(x,2)
        self.assertEqual(n,5)
        self.assertEqual(bins["size"].sum(),5)
        self.assertAlmostEqual(r,b+w)
        self.assertAlmostEqual(r,x.dropna().geo.corr(x.dropna()["diff"],method="spearman"))

    def test_shared_vehicle(self):
        a = pd.DataFrame({"vehicle":[0,2,8,3],"drug":[1,1,2,3]})
        b = a.assign(drug=[3,2,1,4])
        for arm in (a,b):
            arm["diff"] = arm.drug-arm.vehicle
        values = same_vehicle(a,b.iloc[::-1])
        self.assertAlmostEqual(sum(values[3:7]),values[7])
        self.assertAlmostEqual(values[7],a["diff"].corr(b["diff"]))

    def test_alphabetic_ties(self):
        f = pd.DataFrame({"RNA":[1,1,2]},index=["B","A","C"])
        self.assertEqual(list(ordered(f,"RNA")),["C","A","B"])
