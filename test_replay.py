"""Regression checks for the release decision."""
import json
from pathlib import Path
import unittest
from replay import evaluate


class ReplayTests(unittest.TestCase):
    def setUp(self):
        self.rows = json.loads((Path(__file__).parent/"data/synthetic.json").read_text())

    def test_duplicate_rank(self):
        self.rows[1]["activity"] = 1
        with self.assertRaises(ValueError):
            evaluate(self.rows)

    def test_unmeasured(self):
        self.rows[1]["hit"] = None
        with self.assertRaises(ValueError):
            evaluate(self.rows)

    def test_sparse(self):
        for row in self.rows:
            row["hit"] = int(row["activity"] < 5)
        result = evaluate(self.rows)
        self.assertTrue(result["descriptive"])
        self.assertEqual(result["preferred"], "expression")

    def test_gain_disappears(self):
        for r in self.rows:
            r.update(hit=int(r["activity"] <= 6), essential=int(r["activity"]<=6))
        result = evaluate(self.rows)
        self.assertGreaterEqual(result["all_20"]["gain"], 2)
        self.assertEqual(result["preferred"], "expression")

    def test_adoption(self):
        for r in self.rows:
            r.update(hit=int(r["activity"] <= 6), essential=0)
        self.assertEqual(evaluate(self.rows)["preferred"], "activity")
