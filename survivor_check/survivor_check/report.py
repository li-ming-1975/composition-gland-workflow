# -*- coding: utf-8 -*-
"""Render a screening card set as text."""
from .checks import Card


def as_markdown(cards, title="screening cards"):
    head = ["gene", "composition", "effect/MDE", "signs", "verdict"]
    lines = ["# " + title, "",
             "| " + " | ".join(head) + " |",
             "|" + "---|" * len(head)]
    for c in cards:
        eff = "n/a" if c.best_ratio is None else "%.2f (%s)" % (c.best_ratio, c.best_cohort)
        sg = "n/a" if c.signs_agree is None else "%d/%d" % (c.signs_agree, len(c.cohorts))
        cr = "n/a" if c.comp_ratio is None else "%.3f" % c.comp_ratio
        if c.comp_lo is not None and c.comp_hi is not None:
            cr += " [%.3f, %.3f]" % (c.comp_lo, c.comp_hi)
        lines.append("| %s | %s %s | %s | %s | %s |" % (
            c.gene, c.comp_status, cr, eff, sg, c.verdict))
    lines.append("")
    lines.append("Checks: composition = composition-only predicted fold change falls inside "
                 "0.80 to 1.25, so composition alone cannot produce the observed change, and "
                 "the item is UNRESOLVED when a supplied interval reaches past either edge of "
                 "the band; effect/MDE = largest observed standardised difference divided by "
                 "the minimum detectable effect of its cohort, pass at 1.00 or above; "
                 "signs = observed coefficient keeps its sign in every cohort. A failure on "
                 "effect/MDE or on signs settles the card, because neither item depends on "
                 "deconvolution.")
    n_pass = sum(1 for c in cards if c.verdict == "PASS")
    n_fail = sum(1 for c in cards if c.verdict == "FAIL")
    n_unres = sum(1 for c in cards if c.verdict == "UNRESOLVED")
    n_inc = sum(1 for c in cards if c.verdict == "INCOMPLETE")
    lines.append("")
    lines.append("%d of %d cards pass all three checks; %d fail, %d are unresolved on "
                 "composition, %d are incomplete." % (n_pass, len(cards), n_fail, n_unres, n_inc))
    for c in cards:
        if c.reasons:
            lines.append("- %s: %s" % (c.gene, "; ".join(c.reasons)))
    return "\n".join(lines)


def as_dict(card: Card):
    return {
        "gene": card.gene,
        "comp_ratio": card.comp_ratio,
        "comp_lo": card.comp_lo,
        "comp_hi": card.comp_hi,
        "comp_status": card.comp_status,
        "effect_over_mde": card.best_ratio,
        "best_cohort": card.best_cohort,
        "signs_agree": card.signs_agree,
        "n_cohorts": len(card.cohorts),
        "verdict": card.verdict,
        "reasons": card.reasons,
    }
