# -*- coding: utf-8 -*-
"""The three checks, kept free of file handling so they can be unit tested."""
from dataclasses import dataclass, field
from typing import Optional

COMP_LO, COMP_HI = 0.80, 1.25
MIN_COHORTS_FOR_PORTABILITY = 3


@dataclass
class CohortResult:
    cohort: str
    d: float
    mde80: Optional[float] = None
    p_adj: Optional[float] = None


@dataclass
class Card:
    gene: str
    cohorts: list = field(default_factory=list)
    comp_ratio: Optional[float] = None
    comp_lo: Optional[float] = None
    comp_hi: Optional[float] = None
    reference_cohort: Optional[str] = None

    # results
    comp_status: str = "NA"
    reference_cohort_used: Optional[str] = None
    best_ratio: Optional[float] = None
    best_cohort: Optional[str] = None
    mde_status: str = "NA"
    signs_agree: Optional[int] = None
    sign_status: str = "NA"
    verdict: str = "INCOMPLETE"
    reasons: list = field(default_factory=list)


def check_composition(ratio, lo=COMP_LO, hi=COMP_HI, ci_lo=None, ci_hi=None):
    """PASS when composition alone cannot account for the observed change.

    A point estimate inside the band passes. When an interval is supplied and it
    reaches past either edge of the band, the item is unresolved rather than
    passed or failed, because the band is then narrower than the spread of the
    estimate itself.
    """
    if ratio is None:
        return "NA", "composition_not_assessable"
    if ci_lo is not None and ci_hi is not None:
        if lo <= ci_lo and ci_hi <= hi:
            return "PASS", None
        if ci_hi < lo or ci_lo > hi:
            return "FAIL", "composition_interval_%.2f_to_%.2f" % (ci_lo, ci_hi)
        return "UNRESOLVED", "composition_interval_%.2f_to_%.2f" % (ci_lo, ci_hi)
    if lo <= ratio <= hi:
        return "PASS", None
    return "FAIL", "composition_term_%.2f_fold" % ratio


def check_power(cohorts):
    """Pass when the largest observed effect reaches the minimum detectable effect."""
    usable = [c for c in cohorts if c.mde80 and c.mde80 > 0]
    if not usable:
        return "NA", None, None, "no_mde_supplied"
    ratios = [(abs(c.d) / c.mde80, c.cohort) for c in usable]
    best, cohort = max(ratios)
    if best >= 1.0:
        return "PASS", best, cohort, None
    return "FAIL", best, cohort, "effect_%.2f_of_mde" % best


def check_portability(cohorts, reference=None):
    """Pass when the sign holds in every cohort."""
    if len(cohorts) < MIN_COHORTS_FOR_PORTABILITY:
        return "NA", None, "fewer_than_three_cohorts"
    if reference is None:
        reference = cohorts[0].cohort
    ref = next((c for c in cohorts if c.cohort == reference), None)
    if ref is None:
        reference = cohorts[0].cohort
        ref = cohorts[0]
    agree = sum(1 for c in cohorts if (c.d > 0) == (ref.d > 0))
    if agree == len(cohorts):
        return "PASS", agree, None
    return "FAIL", agree, "sign_in_%d_of_%d_cohorts" % (agree, len(cohorts))


def assess(card: Card) -> Card:
    card.comp_status, r1 = check_composition(card.comp_ratio, ci_lo=card.comp_lo, ci_hi=card.comp_hi)
    card.mde_status, card.best_ratio, card.best_cohort, r2 = check_power(card.cohorts)
    card.sign_status, card.signs_agree, r3 = check_portability(card.cohorts, card.reference_cohort)
    card.reference_cohort_used = card.reference_cohort or (
        card.cohorts[0].cohort if card.cohorts else None)
    reasons = [r for r in (r1, r2, r3) if r]
    card.reasons = reasons
    # a power or a sign failure is decisive on its own: neither depends on deconvolution
    if card.mde_status == "FAIL" or card.sign_status == "FAIL":
        card.verdict = "FAIL"
    elif card.comp_status == "NA" or card.mde_status == "NA":
        card.verdict = "INCOMPLETE"
    elif card.comp_status == "UNRESOLVED":
        card.verdict = "UNRESOLVED"
    elif card.comp_status == "PASS" and card.mde_status == "PASS":
        card.verdict = "PASS"
    else:
        card.verdict = "FAIL"
    return card
