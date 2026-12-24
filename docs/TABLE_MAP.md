# Table and figure map

Every number, table and figure in the manuscript can be traced to one file in this repository and one script
that writes it. Section numbers refer to the manuscript.

| Manuscript item | What it reports | File that carries the numbers | Script |
|---|---|---|---|
| Table 1 | datasets, sample counts, roles | `README.md` data source table | - |
| Figure 1A, 1B | compartment scores against %CD45+ and focus score | `derived_tables/scores_GSE173808_salivary.csv`, `D_GSE173808_parotid_pSS.csv` | `code/75_D_axis_framework.py` |
| Figure 1C, 1D | gene-level and compartment effect sizes, parotid | `derived_tables/D_GSE40611_parotid.csv` | `code/75_D_axis_framework.py` |
| Figure 1E, 1F | acinar and immune scores by diagnosis, lacrimal | `derived_tables/compartment_scores_GSE105149.csv` | `code/74_D_cross_gland_scores.py` |
| Table 2 | median R2, FDR counts, top-N survival, shrinkage | `derived_tables/D_benchmark_summary.csv` | `code/79_D_composition_benchmark.py` |
| Figure 2A to 2D | R2 distribution, FDR counts, survival curves, shrinkage | `derived_tables/D_benchmark_summary.csv`, `D_GSE40611_parotid.csv` | `code/79_D_composition_benchmark.py`, `code/figures/` |
| Table 3 | 25-protein panel before and after adjustment | `derived_tables/D_panel_across_tissues.csv` | `code/81_D_panel_table.py` |
| Table 4 | rank agreement and the two directions of instability | `derived_tables/D_rank_shift_summary.csv`, `D_rank_shift_top100.csv` | `code/86_D_cross_gland_matrix.py` |
| Figure 3A to 3F | crude against adjusted ranks, panel members, instability shares | `derived_tables/D_cross_gland_matrix_long.csv`, `D_panel_rank_change.csv`, `D_newly_emerged_targets.csv` | `code/86_D_cross_gland_matrix.py`, `code/figures/` |
| Supplementary Table S1 | per-gene matrix, all four contrasts | `supplementary/Supplementary_Table_S1_cross_gland_matrix.xlsx` | `code/87_D_build_xlsx.py` |
| S2 | composition R2 against random and stratified marker sets | `supplementary/Supplementary_Table_S2_null_calibration.xlsx` | `code/99_D_null_calibration.py`, `code/99b_D_null_partial.py`, `code/builders/make_s14_check.py` |
| S3 | principal component, surrogate variable and RUV adjustments | `supplementary/Supplementary_Table_S3_comparator_adjustment.xlsx` | `code/99c_D_method_comparison.py`, `code/99d_D_axis_histology.py`, `code/builders/99r_s15.py` |
| S4 | denominators, permutation calibration, moderated t, RUV, NSOI-only contrast | `supplementary/Supplementary_Table_S4_denominators_and_calibration.xlsx` | `code/99e_review_analyses.py`, `code/99f_revision_numbers.py`, `code/99z4_permrep.py`, `code/builders/99i_supp_tables.py` |
| S5 | replication cohorts and the sixth-score sensitivity | `supplementary/Supplementary_Table_S5_replication.xlsx` | `code/99z_replication.py`, `code/99zf_gse154926.py`, `code/99zg_muscle_sens.py`, `code/builders/99ab_v61.py` |
| S6 | composition-only null, spike-in power, mediation | `supplementary/Supplementary_Table_S6_simulation_and_mediation.xlsx` | `code/99ak_sim_mediation.py`, `code/99al_nullsim.py`, `code/builders/99am_s18.py` |
| S7 | reference estimate, cross-cohort combination, single cell, three checks | `supplementary/Supplementary_Table_S7_reference_deconvolution_and_survivors.xlsx` | `code/99aq_refdeconv.py`, `99ar_survivor_meta.py`, `99ay_pss_epi.py`, `99bb_bydonor.py`, `99bc_bydonor_read.py`, `code/builders/99as_s19.py` |
| S8 | colon example and marker null | `supplementary/Supplementary_Table_S8_external_and_calibration.xlsx`, `derived_tables/external_colon_uc*.csv` | `code/external/ext1.py`, `code/external/strat2.py`, `code/builders/99cj_s20.py` |
| S9 A, B | 64-cell convention grid and which item binds | `supplementary/Supplementary_Table_S9_conventions_and_estimator.xlsx`, `derived_tables/sensitivity_conventions.csv`, `sensitivity_binding.csv` | `code/99cn_robust.py` |
| S9 C, D | four estimator routes and 500 donor resamplings | `derived_tables/robust_lambda_variants.csv`, `robust_lambda_bootstrap.csv` | `code/99cn_robust.py` |
| S9 F to H | EPIC 1.1.7 fractions, gene-level comparison, run notes | `derived_tables/epic_original_colon.json`, `epic_lambda_agreement.json`, `EPIC_original_colon_fractions.csv`, `EPIC_vs_ours_fractions.csv` | `code/external/run_epic_colon.R`, `code/external/export_colon_matrix.py`, `code/99cw_epic_compare.py`, `code/99cz_epic_band.py` |
| Section 3.14, equations (1) to (4) | the three checks and the sample-size factor | `survivor_check/results/cards.md`, `cards.json` | `survivor_check/` |
| Section 3.16 | expression-stratified marker null | `derived_tables/stratified_marker_null.json` | `code/external/strat2.py` |

Numbers quoted in the text but not carried by a file above are the direct output of the named script and are
printed to its standard output when it is run.
| S10 | search log and screening of 30 public human lacrimal series | `supplementary/Supplementary_Table_S10_geo_search.xlsx` | `code/99dz_s10.py` |
