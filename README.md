# Composition-correction workflow for bulk gland transcriptomes

**A portable composition-correction workflow for bulk gland transcriptomes, validated across human
lacrimal, conjunctival and salivary tissue.**

[![DOI](https://zenodo.org/badge/github/1499302662.svg)](https://doi.org/10.5281/zenodo.25452929)

All versions are archived on Zenodo under the concept DOI [10.5281/zenodo.25452929](https://doi.org/10.5281/zenodo.25452929), which always resolves to the latest archived release. Cite that DOI when referring to the workflow as a whole; use the version DOI of a specific release when reproducing exact numbers.

This repository accompanies the manuscript of the same title. It holds the analysis code, the compartment
marker lists, the derived result tables and the supplementary workbooks that reproduce every number, table
and figure in the paper, together with the command line package that applies the three reporting checks to a
candidate list. Raw expression matrices are not redistributed; they are deposited in GEO under the accessions
listed below.

## What v1.1.0 adds over v1.0.1

- Supplementary Tables S1 to S10, one workbook each, numbered without a gap. S10 records the search of public human lacrimal series that establishes there is no second lacrimal cohort with controls.
- `survivor_check/`, the self-contained package for the three checks of section 3.14, with eight unit tests.
- The convention grid over 64 settings of band, sign rule, power threshold and alpha/power setting, and the
  four estimator routes with 500 donor resamplings (`derived_tables/sensitivity_*.csv`,
  `robust_lambda_*.csv`, `robustness_v72.json`).
- The published EPIC 1.1.7 run on a colon mucosa series, with its own estimator output beside it
  (`code/external/`, `derived_tables/epic_*.json`, `EPIC_*.csv`).
- The stratified marker null for the composition R2 (`derived_tables/stratified_marker_null.json`).
- `docs/TABLE_MAP.md`, which names for every manuscript table, figure and numbered section the file that
  carries the number and the script that writes it.

## Repository layout

```
code/                analysis scripts named in Methods 2.4 to 2.13
  data_prep/         download and inspection of the public GEO series
  figures/           Figures 1 to 3
  builders/          workbooks for Supplementary Tables S2 to S9
  external/          colon example: EPIC reference matrix, run_epic_colon.R, export_colon_matrix.py,
                     ext1.py, strat2.py
survivor_check/      command line package for the three checks, with data, results and tests
marker_lists/        compartment marker gene sets used by the scoring framework
derived_tables/      per-sample scores, per-gene results, convention grid, estimator routes, EPIC outputs
supplementary/       Supplementary Tables S1 to S10
docs/TABLE_MAP.md    manuscript item -> file -> script
```

## Requirements

Python 3.13 with numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib, openpyxl, requests:

```bash
pip install -r requirements.txt
```

The external tissue example of section 3.15 also needs R 4.6.2 with EPIC 1.1.7, limma 4.0.1, nnls 1.6 and
quadprog. Nothing else in the repository needs R.

## Applying the three checks

`survivor_check` takes two small tables and writes one card per candidate. It needs nothing outside the
Python standard library.

```bash
cd survivor_check
python -m survivor_check --cards data/paper3_cards.csv --cohorts data/paper3_cohorts.csv --out results
```

The exit status is 1 when no card passes, which is the expected outcome for this dataset; the reason for each
card is printed and also written to `results/cards.md` and `results/cards.json`. A card whose composition
interval crosses the 0.80 to 1.25 band is returned as UNRESOLVED rather than as a pass. To check the package
itself:

```bash
python -m unittest discover -s tests -t .
```

The eight tests cover the three checks, the interval logic behind UNRESOLVED and the marker-exclusion rule.

## Reproduction order

Input and output paths are resolved from the `DATA_ROOT` environment variable; when it is unset the scripts
default to the repository root. Set it to the directory holding the downloaded GEO series before running.

1. `code/data_prep/` downloads the public series and checks the sample annotations.
2. `code/74_D_cross_gland_scores.py` builds per-sample compartment scores (section 2.2).
3. `code/75_D_axis_framework.py` runs the histology calibration and the compartment contrasts (sections 3.1, 3.2);
   robustness variant in `code/76_D_parotid_robust.py`.
4. `code/79_D_composition_benchmark.py` fits the crude and adjusted per-gene models (sections 2.4, 3.3 to 3.5).
5. `code/86a_D_submandibular_reference.py`, then `code/86_D_cross_gland_matrix.py`, builds the cross-gland
   matrix, the rank shifts and the normal submandibular reference (section 3.6).
6. `code/81_D_panel_table.py` produces the 25-protein panel table (section 3.5).
7. `code/87_D_build_xlsx.py` assembles Supplementary Table S1.
8. `code/99i_supp_tables.py`, `code/99e_review_analyses.py` and `code/99f_revision_numbers.py` produce the
   permutation calibration, the comparator adjustments and Supplementary Table S4.
9. Replication cohorts: `code/99z_replication.py`, `code/99z4_permrep.py`, `code/99zf_gse154926.py`,
   `code/99zg_muscle_sens.py` (section 3.8, Supplementary Table S5).
10. Simulations and mediation: `code/99ak_sim_mediation.py`, `code/99al_nullsim.py` (sections 3.9, 3.13,
    Supplementary Table S6).
11. Reference and single cell: `code/99aq_refdeconv.py`, `code/99ar_survivor_meta.py`, `code/99ay_pss_epi.py`,
    `code/99bb_bydonor.py`, `code/99bc_bydonor_read.py` (sections 3.10 to 3.13, Supplementary Table S7).
12. Conventions, estimator and external tissue: `code/99cn_robust.py`, `code/99cw_epic_compare.py`,
    `code/99cz_epic_band.py`, and in R `code/external/run_epic_colon.R` with `code/external/export_colon_matrix.py`
    (sections 3.15 to 3.17, Supplementary Tables S8 and S9).

`code/figures/` draws Figures 1 to 3 from the tables in `derived_tables/`.

## Public data sources (GEO, no new human or animal material)

| Accession | Tissue | n | Role |
|---|---|---|---|
| GSE105149 | Lacrimal biopsy | 49 | Contrast: Normal 7 / NSOI 27 / Sarcoidosis 8 / GPA 3 / TED 4 |
| GSE40611  | Parotid gland | 49 | Contrast: pSS 31 / control 18 |
| GSE40568  | Labial gland | 13 | Contrast: SS 8 / IgG4-RD 5 |
| GSE311496 | Conjunctival impression | 37 | nCounter panel of 579 immune genes |
| GSE173808 | Parotid pSS | 114 | Histology calibration (%CD45+, focus score); no controls |
| GSE199208 | Submandibular gland | 15 | Normal salivary expression reference |
| GSE23117  | Minor salivary gland | 14 | Replication: 10 Sjogren, 4 non-Sjogren controls |
| GSE127952 | Minor salivary gland | 14 | Replication: 8 pSS, 6 healthy volunteers |
| GSE154926 | Minor salivary gland | 50 | Replication: 43 pSS, 7 healthy volunteers |
| GSE164403 | Lacrimal gland, single cell | 1,536 cells | Signature matrix for the reference-based estimate |
| GSE272409 | Labial gland, single cell | 13 donors | Donor-level compartment composition |
| GSE16879  | Colon mucosa | 36 | External tissue example: 24 ulcerative colitis, 12 control |

GSE173808 deposits 115 columns; one unnamed column and one unnamed row were removed, which is why 114 glands
are analysed.

## Derived tables (`derived_tables/`)

- `D_benchmark_summary.csv` - Table 2: per-gene composition R2, FDR counts, top-N survival, shrinkage.
- `D_rank_shift_summary.csv`, `D_rank_shift_top100.csv` - Table 4: rank agreement, top-50 beyond 500,
  genes significant only after adjustment.
- `D_panel_across_tissues.csv`, `D_panel_rank_change.csv` - Table 3: the 25-protein panel before and after.
- `D_GSE173808_parotid_pSS.csv`, `D_GSE40611_parotid.csv`, `D_GSE40568_labial.csv`,
  `compartment_scores_GSE105149.csv` - per-sample compartment scores (Figure 1).
- `D_cross_gland_matrix_long.csv`, `D_cross_gland_matrix_wide.csv` - crude and adjusted ranks for every gene.
- `D_newly_emerged_targets.csv` - genes reaching significance only after adjustment.
- `D_submandibular_reference.csv`, `D_submandibular_scores.csv`, `D_submandibular_medians.json` - normal SMG reference.
- `sensitivity_conventions.csv` - the 64-cell grid of band, sign rule, power threshold and alpha/power setting
  (Supplementary Table S9 A).
- `sensitivity_binding.csv` - which item binds the verdict in each cell (S9 B).
- `robust_lambda_variants.csv`, `robust_lambda_bootstrap.csv`, `robustness_v72.json` - composition term under
  four estimation routes and 500 donor resamplings (S9 C, D).
- `external_colon_uc.json`, `external_colon_uc_fractions.csv`, `external_colon_uc_top100.csv` - external tissue
  example (S8).
- `epic_original_colon.json`, `epic_lambda_agreement.json`, `EPIC_original_colon_fractions.csv`,
  `EPIC_vs_ours_fractions.csv`, `colon_group.csv` - the EPIC 1.1.7 run and its comparison with our estimator
  (S9 F to H).
- `stratified_marker_null.json` - expression-stratified marker null (section 3.16).

## Supplementary tables (`supplementary/`)

| File | Content | Builder |
|---|---|---|
| S1_cross_gland_matrix | per-gene crude and adjusted statistics, ranks, 9 sheets | `code/87_D_build_xlsx.py` |
| S2_null_calibration | composition R2 against random and stratified marker sets | `code/builders/make_s14_check.py` |
| S3_comparator_adjustment | principal component, surrogate variable and RUV adjustments | `code/builders/99r_s15.py`, `99t_s15_rebuild.py` |
| S4_denominators_and_calibration | denominators, permutation calibration, sensitivity analyses | `code/builders/99i_supp_tables.py` |
| S5_replication | three replication cohorts and the sixth-score sensitivity | `code/builders/99ab_v61.py` |
| S6_simulation_and_mediation | composition-only null, spike-in power, mediation | `code/builders/99am_s18.py` |
| S7_reference_deconvolution_and_survivors | reference estimate, cross-cohort combination, single cell, three checks | `code/builders/99as_s19.py` |
| S8_external_and_calibration | colon example and marker null | `code/builders/99cj_s20.py` |
| S9_conventions_and_estimator | convention grid, estimator routes, bootstrap, EPIC run | `code/builders/99co_s21.py`, `99cy_s21_epic.py` |

`docs/TABLE_MAP.md` gives the same mapping at the level of individual manuscript items.

## Citation

Concept DOI, always resolving to the newest archived version:

```
Mei S, Qin L, Fan Y, et al. A portable composition-correction workflow for bulk gland transcriptomes,
validated across human lacrimal, conjunctival and salivary tissue. Zenodo.
https://doi.org/10.5281/zenodo.25452929
```

The version DOI of this release is recorded in `RELEASE.md` and in `CITATION.cff` once Zenodo has minted it.
`CITATION.cff` can be used directly by GitHub's "Cite this repository" button.

## License

Code: MIT License. Data tables and supplementary workbooks: CC-BY-4.0.
