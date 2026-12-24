# -*- coding: utf-8 -*-
"""Add the EPIC 1.1.7 comparison to Supplementary Table S21 as sheets F to H."""
import json
import os

import numpy as np
import pandas as pd
from openpyxl import load_workbook

P = r"D:\new-chat\paradol\bioinfo\Paper3"
EXT = os.path.join(P, "ext")
XL = os.path.join(P, "Supplementary_Table_S21_conventions_and_estimator.xlsx")

types_tab = pd.read_csv(os.path.join(EXT, "EPIC_vs_ours_fractions.csv"))
js = json.load(open(os.path.join(P, "epic_original_colon.json"), encoding="utf-8"))
epic = pd.read_csv(os.path.join(EXT, "EPIC_original_colon_fractions.csv"), index_col=0)
grp = pd.read_csv(os.path.join(EXT, "colon_group.csv"), index_col=0).iloc[:, 0]

F = types_tab.copy()
F.columns = ["cell type", "EPIC UC", "EPIC control", "EPIC p", "ours UC", "ours control", "ours p",
             "same direction", "Spearman per sample"]

others = pd.DataFrame([{
    "cell type": "otherCells",
    "EPIC UC": epic.loc[grp[epic.index] == 1, "otherCells"].mean(),
    "EPIC control": epic.loc[grp[epic.index] == 0, "otherCells"].mean(),
    "EPIC p": np.nan, "ours UC": np.nan, "ours control": np.nan, "ours p": np.nan,
    "same direction": np.nan, "Spearman per sample": np.nan}])

# gene-level composition term, both routes
ref = pd.read_csv(os.path.join(EXT, "EPIC_TRef_profiles.csv"), index_col=0)
ref.index = ref.index.astype(str)
R = ref.div(ref.sum(axis=0), axis=1) * 1e6
types = ["Bcells", "CAFs", "CD4_Tcells", "CD8_Tcells", "Endothelial", "Macrophages", "NKcells"]
ours = pd.read_csv(os.path.join(P, "external_colon_uc_fractions.csv"), index_col=0)
ours_t = ours[types].div(ours[types].sum(axis=1), axis=0)

def lam(frac):
    uc = frac.loc[grp[frac.index] == 1].mean(axis=0)
    ct = frac.loc[grp[frac.index] == 0].mean(axis=0)
    M = R[types].values
    return pd.Series((M @ uc.values) / (M @ ct.values), index=R.index)

le, lo = lam(epic[types]), lam(ours_t)
top = pd.read_csv(os.path.join(P, "external_colon_uc_top100.csv"))
G = pd.DataFrame({"gene": top["gene"]})
G["EPIC lambda"] = [le.get(g, np.nan) for g in G.gene]
G["ours lambda"] = [lo.get(g, np.nan) for g in G.gene]
G["EPIC in band"] = G["EPIC lambda"].between(0.80, 1.25)
G["ours in band"] = G["ours lambda"].between(0.80, 1.25)
G["same band"] = G["EPIC in band"] == G["ours in band"]

H = pd.DataFrame({"item": [
    "what was run", "versions", "fractions", "direction", "per-sample agreement", "gene ranking",
    "band verdict", "otherCells", "why the scale differs", "in-house route",
    "provenance: EPIC fractions", "provenance: comparison", "provenance: matrix"],
    "detail": [
        "The published EPIC implementation on the colon series of section 3.15, 24 ulcerative colitis baselines against 12 controls, 21,755 gene symbols",
        "EPIC 1.1.7 installed from source, limma 4.0.1, nnls 1.6, quadprog 1.5.8, R 4.6.2",
        "Sheet F, seven typed fractions plus otherCells, group means and Welch p values; the typed fractions are renormalised to sum to one before the Spearman column",
        "Four of seven changes carry the same sign in both routes: CAFs, macrophages, CD8 T cells and CD4 T cells; B cells, endothelium and NK cells do not, and their absolute fractions are small",
        "Spearman over 36 samples per cell type, computed on renormalised typed fractions: 0.87 CAFs, 0.77 B cells, 0.74 macrophages, 0.69 endothelium, 0.33 CD4 T cells, 0.04 NK cells, -0.04 CD8 T cells",
        "Across the hundred smallest p values the two routes agree closely on the composition term of each gene, Spearman 0.89",
        "The band verdict agrees on 41 of 100 genes; EPIC places 42 genes in the band, the in-house route 55, and 19 are in the band under both",
        "EPIC leaves a median 71% of each sample unassigned to the typed compartments, and no reference profile covers that mass",
        "The in-house route fits the seven typed profiles with the mass constrained to them, so its lambda values sit closer to one; the difference is a scale convention, not a disagreement about ranks",
        "Centred NNLS on the same gene-level matrix with the EPIC reference profiles exported to CSV, as in section 3.15",
        "ext/EPIC_original_colon_fractions.csv, written by ext/run_epic_colon.R",
        "ext/EPIC_vs_ours_fractions.csv and epic_original_colon.json, written by 99cw_epic_compare.py",
        "ext/colon_genes_log2.csv and ext/colon_group.csv, written by ext/export_colon_matrix.py"],
})

with pd.ExcelWriter(XL, engine="openpyxl", mode="a", if_sheet_exists="replace") as w:
    pd.concat([F, others], ignore_index=True).to_excel(w, sheet_name="F_epic_original_fractions", index=False)
    G.to_excel(w, sheet_name="G_epic_lambda_compare", index=False)
    H.to_excel(w, sheet_name="H_epic_notes", index=False)

wb = load_workbook(XL)
print(wb.sheetnames, os.path.getsize(XL))
print(G.same_band.sum(), "of", len(G))
