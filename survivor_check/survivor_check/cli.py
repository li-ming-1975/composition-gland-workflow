# -*- coding: utf-8 -*-
"""Command line entry point: read two tables, write cards.

    python -m survivor_check --cards cards.csv --cohorts cohorts.csv --out results

cards.csv   gene,comp_ratio,reference_cohort
cohorts.csv gene,cohort,n,d,mde80,p_adj
"""
import argparse
import csv
import json
import os
import sys

from .checks import Card, CohortResult, assess
from .report import as_dict, as_markdown


def read_cards(path):
    out = []
    def num(v):
        return None if v in (None, "", "NA") else float(v)
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            out.append(Card(gene=row["gene"].strip(),
                            comp_ratio=num(row.get("comp_ratio")),
                            comp_lo=num(row.get("comp_lo")),
                            comp_hi=num(row.get("comp_hi")),
                            reference_cohort=(row.get("reference_cohort") or "").strip() or None))
    return out


def attach_cohorts(cards, path):
    by_gene = {c.gene: c for c in cards}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            gene = row["gene"].strip()
            if gene not in by_gene:
                continue
            mde = row.get("mde80")
            p = row.get("p_adj")
            by_gene[gene].cohorts.append(CohortResult(
                cohort=row["cohort"].strip(),
                d=float(row["d"]),
                mde80=None if mde in (None, "", "NA") else float(mde),
                p_adj=None if p in (None, "", "NA") else float(p)))
    return cards


def main(argv=None):
    ap = argparse.ArgumentParser(prog="survivor_check",
                                 description="Three checks a candidate has to pass before it is worth follow-up.")
    ap.add_argument("--cards", required=True, help="gene,comp_ratio,reference_cohort")
    ap.add_argument("--cohorts", required=True, help="gene,cohort,n,d,mde80,p_adj")
    ap.add_argument("--out", default="results", help="directory for cards.md, cards.json")
    ap.add_argument("--title", default="screening cards")
    args = ap.parse_args(argv)

    cards = attach_cohorts(read_cards(args.cards), args.cohorts)
    for c in cards:
        assess(c)

    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "cards.json"), "w", encoding="utf-8") as f:
        json.dump([as_dict(c) for c in cards], f, ensure_ascii=False, indent=1)
    md = as_markdown(cards, args.title)
    with open(os.path.join(args.out, "cards.md"), "w", encoding="utf-8") as f:
        f.write(md + "\n")
    sys.stdout.write(md + "\n")
    return 0 if any(c.verdict == "PASS" for c in cards) else 1


if __name__ == "__main__":
    raise SystemExit(main())
