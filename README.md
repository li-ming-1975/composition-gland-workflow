# Composition-correction workflow for bulk gland transcriptomes

**A portable composition-correction workflow for bulk gland transcriptomes, validated across human
lacrimal, conjunctival and salivary tissue.**

[![DOI](https://zenodo.org/badge/github/1499302662.svg)](https://doi.org/10.5281/zenodo.25452929)

All versions are archived on Zenodo under the concept DOI [10.5281/zenodo.25452929](https://doi.org/10.5281/zenodo.25452929), which always resolves to the latest archived release. Cite that DOI when referring to the workflow as a whole; use the version DOI of a specific release when reproducing exact numbers.

This repository accompanies the manuscript of the same title. It contains the analysis code, compartment
marker lists and derived result tables that reproduce the four contrasts, the composition benchmark, the
target-ranking shift and the 25-protein panel comparison reported in the paper. Raw expression matrices are
not redistributed; they are deposited in GEO under the accessions listed below.

## Repository layout

```
code/
  data_prep/    download and inspection of public GEO series
  *.py          compartment scoring, benchmark model, cross-gland matrix, panel table, S13 workbook
  figures/      scripts that reproduce Figures 1-3
marker_lists/   compartment marker gene sets used by the scoring framework
derived_tables/ per-sample compartment scores, per-gene benchmark/rank-shift/panel result tables
supplementary/ Supplementary Table S13 (cross-gland matrix, 9 sheets)
```

## Requirements

- Python 3.13
- numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, matplotlib, openpyxl, requests

Install:

```bash
pip install -r requirements.txt
```

## Reproduction order

1. `code/data_prep/` — download the public series and verify sample annotations.
2. `code/74_D_cross_gland_scores.py` — per-sample compartment scores.
3. `code/75_D_axis_framework.py` — histology calibration and compartment contrasts; robustness check in `76_D_parotid_robust.py`.
4. `code/79_D_composition_benchmark.py` — crude vs. composition-adjusted per-gene models (R², FDR, effect-size shrinkage).
5. `code/86a_D_submandibular_reference.py` then `code/86_D_cross_gland_matrix.py` — cross-gland matrix and rank shifts.
6. `code/81_D_panel_table.py` — 25-protein panel across tissues.
7. `code/87_D_build_xlsx.py` — assemble Supplementary Table S13.
8. `code/figures/` — Figures 1, 2 and 3.

> Note: input and output paths are resolved from the `DATA_ROOT` environment variable; when it is
> unset the scripts default to the repository root. Set `DATA_ROOT` to your local raw-data
> directory before running the `code/` scripts.

## Public data sources (GEO, no new human or animal material)

| Accession | Tissue | n | Role |
|---|---|---|---|
| GSE105149 | Lacrimal biopsy | 49 | Contrast: Normal 7 / NSOI 27 / Sarcoidosis 8 / GPA 3 / TED 4 |
| GSE40611  | Parotid gland | 49 | Contrast: pSS 31 / control 18 |
| GSE40568  | Labial gland | 13 | Contrast: SS 8 / IgG4-RD 5 |
| GSE311496 | Conjunctival impression | 37 | nCounter, 579 genes |
| GSE173808 | Parotid pSS | 115 | Histology calibration (%CD45+, focus score) only |
| GSE199208 | Submandibular gland | 15 | Normal salivary expression reference |

## Derived tables (`derived_tables/`)

- `D_benchmark_summary.csv` — Table 2: per-gene composition R², FDR counts, top-N survival, shrinkage.
- `D_rank_shift_summary.csv` / `D_rank_shift_top100.csv` — Table 4: rank agreement, top-50 beyond 500, only-after-adjustment counts.
- `D_panel_across_tissues.csv` / `D_panel_rank_change.csv` — Table 3: 25-protein panel before/after adjustment.
- `D_GSE173808_parotid_pSS.csv`, `D_GSE40611_parotid.csv`, `D_GSE40568_labial.csv`, `compartment_scores_GSE105149.csv` — per-sample compartment scores (Fig. 1).
- `D_cross_gland_matrix_long.csv` / `_wide.csv` — full per-gene crude and adjusted ranks for every gene and gland.
- `D_newly_emerged_targets.csv` — genes reaching significance only after adjustment.
- `D_submandibular_reference.csv`, `D_submandibular_scores.csv`, `D_submandibular_medians.json` — normal SMG reference.

## Citation

The archived version is deposited in Zenodo. DOI and citation details are filled in after the Zenodo
record is minted:

```
Mei S, Qin L, Fan Y, et al. <title>. Zenodo, v1.0. https://doi.org/10.5281/zenodo.XXXXXXX
```

## License

Code: MIT License. Data tables: CC-BY-4.0.
