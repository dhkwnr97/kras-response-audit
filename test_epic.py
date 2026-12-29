import unittest
import pandas as pd
from epic_review import unique_genes, pool_lfc


class EpicTests(unittest.TestCase):
    def test_shared_genes_are_removed(self):
        a = pd.Series([1,2,3],index=["A","B","A"])
        self.assertEqual(list(unique_genes(a).index),["B"])

    def test_distinct_pool_depths(self):
        x = pd.DataFrame(dict(POOL_NAME=["A","A","B","B"],SAMPLE_COUNT=[100,200,1,2],
                              CONTROL_SAMPLE_COUNT=[1,2,10,20]))
        self.assertTrue((pool_lfc(x).abs()<1e-12).all())
