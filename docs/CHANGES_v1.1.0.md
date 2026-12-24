# v1.1.0

Adds the material behind sections 3.8 to 3.17 and the reporting rule.

- Supplementary Tables S2 to S9 (eight new workbooks).
- `survivor_check/`: command line package for the three checks, two input tables, 13 files, eight unit tests,
  published verdicts in `results/cards.md`.
- Convention grid: 64 settings of equivalence band, sign rule, power threshold and alpha/power setting, with the
  binding item recorded for each cell.
- Estimator routes: centred and uncentred NNLS, ridge-regularised NNLS and marker scores, plus 500 donor
  resamplings; band membership and intervals per gene.
- External tissue example on GSE16879 with the EPIC reference matrix supplied to our estimator, and the
  published EPIC 1.1.7 implementation run on the same matrix.
- Expression-stratified marker null for the composition R2.
- `docs/TABLE_MAP.md`: manuscript item to file to script, so a reader can check any number without rerunning
  the pipeline.
- README rewritten: layout, requirements, the checks, reproduction order, licence.

No analysis result reported in v1.0.1 changes. The 64-setting grid, the estimator routes and the EPIC run all
leave the verdicts of the five candidates where they were, and that is the point of the release.

## Unreleased: supplementary numbering

The nine workbooks were renumbered from S13 to S21 down to S1 to S9 so that the series has no gap, sheets inside each workbook were renamed to a single A onward convention, and the notes sheet of S5 was moved to the last position. Every citation in the manuscript, the response letter and this repository follows the new numbers. No data changed.
