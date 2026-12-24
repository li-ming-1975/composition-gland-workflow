# -*- coding: utf-8 -*-
"""Reproduction of the five survivor cards in Supplementary Table S19 K."""
import unittest

from survivor_check.checks import Card, CohortResult, assess


def make(gene, ratio, ds, mde):
    c = Card(gene=gene, comp_ratio=ratio, reference_cohort="GSE23117")
    for name, d, m in zip(["GSE23117", "GSE127952", "GSE154926"], ds, mde):
        c.cohorts.append(CohortResult(cohort=name, d=d, mde80=m))
    return assess(c)


class TestFiveCards(unittest.TestCase):
    def test_cpsf2(self):
        c = make("CPSF2", 0.745, [0.079, 1.020, -0.198], [1.66, 1.51, 1.14])
        self.assertEqual(c.comp_status, "FAIL")
        self.assertEqual(c.mde_status, "FAIL")
        self.assertEqual(c.sign_status, "FAIL")
        self.assertEqual(c.verdict, "FAIL")

    def test_xdh_passes_composition_only(self):
        c = make("XDH", 1.191, [0.820, -0.828, -0.238], [1.66, 1.51, 1.14])
        self.assertEqual(c.comp_status, "PASS")
        self.assertEqual(c.verdict, "FAIL")

    def test_band_edges(self):
        c = make("EDGE_LO", 0.80, [0.0], [1.0])
        self.assertEqual(c.comp_status, "PASS")
        c = make("EDGE_HI", 1.25, [0.0], [1.0])
        self.assertEqual(c.comp_status, "PASS")
        c = make("OUT", 1.26, [0.0], [1.0])
        self.assertEqual(c.comp_status, "FAIL")

    def test_no_mde_is_incomplete_not_pass(self):
        c = Card(gene="G", comp_ratio=None)
        c.cohorts.append(CohortResult(cohort="A", d=0.5))
        assess(c)
        self.assertEqual(c.verdict, "INCOMPLETE")

    def test_effect_over_mde_ratio(self):
        c = make("POU6F1", 0.568, [0.395, 0.237, -0.050], [1.66, 1.51, 1.14])
        self.assertAlmostEqual(c.best_ratio, 0.238, places=3)

    def test_interval_inside_band_still_passes(self):
        c = Card(gene="IN", comp_ratio=1.00, comp_lo=0.90, comp_hi=1.10)
        for name, d, m in zip(["A", "B", "C"], [2.0, 2.0, 2.0], [1.0, 1.0, 1.0]):
            c.cohorts.append(CohortResult(cohort=name, d=d, mde80=m))
        assess(c)
        self.assertEqual(c.comp_status, "PASS")
        self.assertEqual(c.verdict, "PASS")

    def test_interval_crossing_band_is_unresolved(self):
        c = Card(gene="UNRES", comp_ratio=1.00, comp_lo=0.53, comp_hi=14.23)
        for name, d, m in zip(["A", "B", "C"], [2.0, 2.0, 2.0], [1.0, 1.0, 1.0]):
            c.cohorts.append(CohortResult(cohort=name, d=d, mde80=m))
        assess(c)
        self.assertEqual(c.comp_status, "UNRESOLVED")
        self.assertEqual(c.verdict, "UNRESOLVED")

    def test_unresolved_composition_still_fails_on_power(self):
        c = Card(gene="UNRES2", comp_ratio=1.00, comp_lo=0.53, comp_hi=14.23)
        for name, d, m in zip(["A", "B", "C"], [0.1, 0.1, 0.1], [1.0, 1.0, 1.0]):
            c.cohorts.append(CohortResult(cohort=name, d=d, mde80=m))
        assess(c)
        self.assertEqual(c.comp_status, "UNRESOLVED")
        self.assertEqual(c.verdict, "FAIL")



if __name__ == "__main__":
    unittest.main()
