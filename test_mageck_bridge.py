import unittest
import pandas as pd
from mageck_bridge import count_frame


class CountInputTests(unittest.TestCase):
    def test_unique_sequences_and_gene_prefix(self):
        d = pd.DataFrame({"a":[3,2,1,1]},index=["A_exon_1_T","B_exon_2_T","C_exon_1_A","unknown"])
        result = count_frame(d)
        self.assertEqual(result.Gene.tolist(),["C"])
        self.assertEqual(result.a.tolist(),[1])
