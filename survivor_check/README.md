# survivor_check

Three checks a candidate has to pass before it is worth follow-up. The package
takes two small tables and writes one card per gene. It carries no data of its
own beyond the two example files, and it needs nothing outside the standard
library.

## What each card asks

1. **Composition.** The composition-only prediction gives a fold change for the
   gene between cases and controls. A value near one means composition alone
   cannot produce the change, so a direct effect has to be considered. The band
   is 0.80 to 1.25 fold; inside the band the check passes, outside it the gene is
   explained away and the check fails.
2. **Power.** The largest observed standardised difference, divided by the
   minimum detectable effect of the cohort that resolves it. At 1.00 or above the
   study could have seen an effect of that size; below it the observed effect is
   smaller than what the cohort was built to detect.
3. **Portability.** The sign of the coefficient has to hold in every cohort. With
   three cohorts this is the weakest of the three filters, and a gene that fails
   it fails in the direction that matters.

A card passes only when all three pass. `INCOMPLETE` means an input was missing
and is never reported as a pass.

## Run it

```bash
python -m survivor_check --cards data/paper3_cards.csv \
                         --cohorts data/paper3_cohorts.csv \
                         --out results --title "Paper 3 survivor cards"
```

Input format, comma separated with a header row:

```
cards.csv      gene,comp_ratio,comp_lo,comp_hi,reference_cohort
cohorts.csv    gene,cohort,n,d,mde80,p_adj
```

`mde80` and `p_adj` may be empty. `d` is the standardised difference after
adjustment for composition. `reference_cohort` sets which cohort the sign is
compared against; when it is empty the first cohort listed is used. `comp_lo`
and `comp_hi` are optional and carry an interval for the composition term. When
they are supplied, an interval wholly inside the band passes, an interval wholly
outside it fails, and an interval that reaches past either edge returns
`UNRESOLVED`. A failure on power or on signs still settles the card as `FAIL`,
because neither of those items depends on the deconvolution.

Output: `results/cards.md` for reading and `results/cards.json` for downstream
use. The process exits 0 when at least one card passes and 1 otherwise, so it
can gate a pipeline step.

## Reproducing the five cards of Supplementary Table S19 K

```
gene      composition   effect/MDE            signs  verdict
CPSF2     FAIL 0.745    0.68 (GSE127952)      2/3    FAIL
HERPUD1   FAIL 1.457    0.24 (GSE127952)      2/3    FAIL
KLHL9     FAIL 0.632    0.44 (GSE154926)      2/3    FAIL
POU6F1    FAIL 0.568    0.24 (GSE23117)       2/3    FAIL
XDH       PASS 1.191    0.55 (GSE127952)      1/3    FAIL
```

`data/` was generated from `survivor_three_checks.csv` and
`survivor_meta_long.csv` in the manuscript directory by `make_data.py`. The five
tests in `tests/` assert these verdicts, the band edges, the effect to minimum
detectable effect ratio, and that a card without a minimum detectable effect is
reported as incomplete rather than as a pass.

## Limits

The thresholds are conventions of this paper, not constants of nature. A wider
composition band fails fewer genes, and the verdict for these five holds until
the band reaches past 0.57 or 1.46. The power check is only as good as the
minimum detectable effect supplied to it; that number depends on cohort sizes
and on the variance of the phenotype, and it is not estimated here.

The composition term is the least stable input. Under four estimation routes and
500 donor resamplings on the lacrimal signature its 95% interval crosses the band
for every one of the five genes, and 26 of 99 non-survivor transcripts change
band membership between routes (Supplementary Table S21 C and D). Supplying
`comp_lo` and `comp_hi` is the honest way to use the composition item: it then
reports `UNRESOLVED` rather than a pass it cannot defend. The verdict in these
five cards rests on the power item, which has no free parameter.
