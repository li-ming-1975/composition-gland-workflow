# -*- coding: utf-8 -*-
"""Build Supplementary Table S20 (external colon example + marker-null calibration)."""
import json
import os
import pandas as pd

SRC = r"D:\new-chat\paradol\bioinfo\Paper3"
OUT = os.path.join(SRC, "Supplementary_Table_S20_external_and_calibration.xlsx")

ext = json.load(open(os.path.join(SRC, "external_colon_uc.json"), encoding="utf-8"))
top = pd.read_csv(os.path.join(SRC, "external_colon_uc_top100.csv"))
frac = pd.read_csv(os.path.join(SRC, "external_colon_uc_fractions.csv"), index_col=0)
cal = json.load(open(os.path.join(SRC, "stratified_marker_null.json"), encoding="utf-8"))

A = pd.DataFrame(ext["composition"]).rename(
    columns={"cell": "cell type", "case": "UC baseline mean fraction",
             "ctrl": "control mean fraction", "p": "p (Mann-Whitney)"})
A["n case"] = 24
A["n control"] = 12

B = top.rename(columns={"gene": "gene", "obs_log2fc": "observed log2FC",
                        "comp_ratio": "composition-only fold change",
                        "p": "crude p", "comp_log2": "composition-only log2FC",
                        "same_dir": "same direction as observed",
                        "compo_in_band": "inside 0.80-1.25 band",
                        "explained": "composition alone explains >=80%"})

C = pd.DataFrame(cal).T.reset_index().rename(columns={"index": "tissue"})
C = C[["tissue", "samples", "genes", "observed", "null_random_median", "null_random_q95",
       "null_strat_median", "null_strat_q95", "p_vs_random", "p_vs_strat"]]
C.columns = ["tissue", "samples", "transcripts", "observed median R2",
             "null random median R2", "null random 95th pct", "null stratified median R2",
             "null stratified 95th pct", "p vs random", "p vs stratified"]
C["null draws"] = 200

notes = pd.DataFrame({
    "item": [
        "A1 external dataset", "A2 composition fractions", "A3 top table",
        "C1 observed R2", "C2 null random", "C3 null stratified", "C4 p values",
        "C5 labial difference", "provenance: fractions", "provenance: top table",
        "provenance: calibration", "script: external", "script: calibration",
        "software caveat", "panel caveat"],
    "detail": [
        "GSE16879 colon mucosa, GPL570; 24 ulcerative colitis samples at baseline, 12 controls; 133 samples in the series, the remainder untreated Crohn or post-treatment samples",
        "EPIC reference profiles (7 cell types, 23,686 transcripts) applied by non-negative least squares in our own estimator to 18,252 shared transcripts; fractions normalised to sum one, otherCells set to zero",
        "Hundred transcripts with the smallest crude p values; composition-only fold change from equation (2) with the seven estimated fractions",
        "Median over transcripts of the R2 of the composition model, reproduced as 0.378 and 0.404 in lacrimal and parotid, matching Table 2",
        "Marker sets of the same sizes drawn uniformly from all transcripts of the dataset, 200 draws",
        "Each drawn set matched to the expression decile counts of the marker set it replaces, 200 draws",
        "Share of null draws at or above the observed median",
        "Labial recomputed on transcripts retained after dropping rows with missing values gives 0.505 rather than the 0.454 of Table 2, which uses the stricter exclusion",
        "external_colon_uc_fractions.csv",
        "external_colon_uc_top100.csv",
        "stratified_marker_null.json",
        "ext/ext1.py",
        "ext/strat2.py",
        "NNLS with the EPIC reference matrix in our estimator is not a run of the EPIC software",
        "The EPIC panel has no epithelial type; loss of epithelium is the largest composition change in active ulcerative colitis, so Lambda here bounds the composition channel from below"],
})

with pd.ExcelWriter(OUT, engine="openpyxl") as w:
    A.to_excel(w, sheet_name="A_external_composition", index=False)
    B.to_excel(w, sheet_name="B_external_top100", index=False)
    C.to_excel(w, sheet_name="C_calibration_null", index=False)
    notes.to_excel(w, sheet_name="D_notes", index=False)
print("saved", OUT, os.path.getsize(OUT))
print(C.to_string())
print(A.to_string())
