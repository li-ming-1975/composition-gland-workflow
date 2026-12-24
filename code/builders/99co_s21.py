# -*- coding: utf-8 -*-
"""Build Supplementary Table S21: conventions grid + estimator robustness."""
import json
import os
import pandas as pd

P3 = r"D:\new-chat\paradol\bioinfo\Paper3"
OUT = os.path.join(P3, "Supplementary_Table_S21_conventions_and_estimator.xlsx")

sens = pd.read_csv(os.path.join(P3, "sensitivity_conventions.csv"))
bind = pd.read_csv(os.path.join(P3, "sensitivity_binding.csv"))
lam = pd.read_csv(os.path.join(P3, "robust_lambda_variants.csv"))
boot = pd.read_csv(os.path.join(P3, "robust_lambda_bootstrap.csv"))
js = json.load(open(os.path.join(P3, "robustness_v72.json"), encoding="utf-8"))

A = sens.rename(columns={"band": "equivalence band", "band_halfwidth": "band half width (fold)",
                         "sign_rule": "sign rule", "power_threshold": "power threshold on effect/MDE",
                         "alpha_power": "alpha and power", "n_pass": "candidates passing",
                         "passed": "which"})
B = bind.rename(columns={"gene": "gene", "composition_term": "composition term (single-cell route)",
                         "logged_halfwidth_needed": "log half width needed to include it",
                         "fold_halfwidth_needed": "fold half width needed",
                         "rho": "effect/MDE (max over cohorts)",
                         "power_threshold_to_pass": "power threshold at which it would pass",
                         "sign_agree": "cohorts with the same sign",
                         "binding_check": "binding check"})

five = ["CPSF2", "HERPUD1", "KLHL9", "POU6F1", "XDH"]
C = lam[lam.gene.isin(five)].set_index("gene")
C.columns = ["centred NNLS", "log-scale NNLS", "ridge NNLS", "marker scores"]
C["relative spread"] = js["estimator"]["relative_spread"]
C["band membership"] = [js["estimator"]["band_membership_by_gene"][g] for g in C.index]
C["bootstrap 2.5%"] = [js["estimator"]["boot_ci"][g][0] for g in C.index]
C["bootstrap 97.5%"] = [js["estimator"]["boot_ci"][g][1] for g in C.index]
C = C.reset_index()

D = boot[boot.gene.isin(five)][["gene", "count", "mean", "std", "2.5%", "50%", "97.5%", "max"]]
D.columns = ["gene", "successful draws", "mean", "sd", "2.5 pct", "median", "97.5 pct", "max"]

notes = pd.DataFrame({"item": [
    "A grid", "A reading", "B binding check", "B strict alpha and power",
    "C routes", "C bootstrap", "C top100", "what this changes",
    "provenance: conventions", "provenance: estimator", "script"],
    "detail": [
        "Equivalence band half width 1.11, 1.25, 1.34 and 1.50 fold, crossed with an unanimous or a majority sign rule, a power threshold of 0.50, 0.68, 0.75 or 1.00 on effect/MDE, and two alpha and power settings, 64 cells in total",
        "Four of the 64 cells return any candidate, and all four require the power threshold at 0.50; at 0.68 or above no candidate passes in any cell",
        "The power check is the one every candidate fails; its inputs are the observed coefficient and the cohort sizes, neither of which depends on deconvolution",
        "Scaling the minimum detectable effect to two-sided alpha 0.01 and power 0.90 multiplies it by 1.303, which lowers the largest effect/MDE from 0.676 to 0.519",
        "Centred NNLS as in the manuscript, uncentred NNLS on the log scale, ridge-regularised NNLS with penalty 0.05, and the marker-score fractions used in the main analysis",
        "Five hundred donor resamplings within group under the centred NNLS route; draws with an undefined ratio are dropped and the count is reported",
        "26 of 99 non-survivor transcripts change equivalence-band membership across the four routes",
        "The composition item cannot be resolved gene by gene at the width of the band, so it is reported as a flag with its spread and the verdict rests on the power and sign items",
        "sensitivity_conventions.csv, sensitivity_binding.csv",
        "robust_lambda_variants.csv, robust_lambda_bootstrap.csv, robustness_v72.json",
        "99cn_robust.py"],
})

with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    A.to_excel(w, sheet_name="A_conventions_grid", index=False)
    B.to_excel(w, sheet_name="B_binding_check", index=False)
    C.to_excel(w, sheet_name="C_estimator_routes", index=False)
    D.to_excel(w, sheet_name="D_bootstrap", index=False)
    notes.to_excel(w, sheet_name="E_notes", index=False)
print("saved", OUT, os.path.getsize(OUT))
print(C.to_string())
