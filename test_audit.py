"""Regression tests for the public design snapshot."""

import json
import unittest
from pathlib import Path

from audit import BULK, SC, SCREEN, audit, read_rows, snapshot


class DesignTests(unittest.TestCase):
    def setUp(self):
        self.rows = read_rows()

    def test_public_snapshot(self):
        expected = Path(__file__).with_name("expected.json")
        self.assertEqual(snapshot(), json.loads(expected.read_text(encoding="utf-8")))

    def test_contrasts(self):
        report = audit(self.rows)
        self.assertEqual(report["samples"], 42)
        self.assertEqual(report[SC]["samples_per_group"], [1])
        self.assertEqual(report[BULK]["samples_per_arm"]["LU65"]["resistant/DMSO"], 3)
        self.assertFalse(report[SCREEN]["state_by_drug_estimable"])
        self.assertEqual(report[SCREEN]["missing_endpoint_arms"],
                         ["parental/sotorasib", "resistant/DMSO"])

    def test_reordered_input(self):
        self.assertEqual(audit(self.rows[::-1]), audit(self.rows))

    def test_duplicate_sample(self):
        with self.assertRaisesRegex(ValueError, "duplicate sample"):
            audit(self.rows + self.rows[:1])

    def test_missing_arm_member(self):
        with self.assertRaisesRegex(ValueError, "Design drift"):
            audit(self.rows[:-1])

    def test_wrong_drug(self):
        self.rows[1]["exposure"] = "sotorasib"
        with self.assertRaisesRegex(ValueError, "Design drift"):
            audit(self.rows)

    def test_duplicate_replicate(self):
        self.rows[-1]["replicate"] = "2"
        with self.assertRaisesRegex(ValueError, "Duplicate design slot"):
            audit(self.rows)

    def test_unknown_series(self):
        self.rows[0]["series"] = "GSE0"
        with self.assertRaisesRegex(ValueError, "Unexpected assay"):
            audit(self.rows)


if __name__ == "__main__":
    unittest.main()
