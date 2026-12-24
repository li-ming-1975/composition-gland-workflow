# -*- coding: utf-8 -*-
"""S16（分母/置换/敏感性）+ S13 转 CSV"""
import os, json
import numpy as np, pandas as pd
D = r"D:\new-chat\paradol\abpp\D_pan_gland"
OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
NAMES = ["lacrimal", "parotid", "labial", "conjunctiva"]
FN = json.load(open(os.path.join(OUT, "final_numbers_v6.json"), encoding="utf-8"))
M = json.load(open(os.path.join(OUT, "revision_metrics_v6.json"), encoding="utf-8"))

rows = []
for n in NAMES:
    t = pd.read_pickle(os.path.join(D, "T_%s_v6.pkl" % n)).reset_index()
    t = t.rename(columns={t.columns[0]: "gene"}).sort_values(["p_raw", "gene"]).reset_index(drop=True)
    f = FN[n]
    top = t.head(100); top5 = t.head(500)
    rows.append(dict(dataset=n, genes_on_array=f["n_genes"], genes_tested=f["n_tested"],
                     excluded_marker=f["n_excluded"], excluded_variance_floor=0,
                     top100_survival_full_pct=f["top100"],
                     top100_survival_tested_only_pct=round(float((top.p_adj[~top.ex_v6] < .05).mean() * 100), 1),
                     top500_survival_full_pct=f["top500"],
                     top500_survival_tested_only_pct=round(float((top5.p_adj[~top5.ex_v6] < .05).mean() * 100), 1),
                     rationale="excluded genes are marker genes of the five compartments"))
A = pd.DataFrame(rows)

B = []
for n in NAMES:
    p = M[n]["perm"]; h = np.array(p["hist"]); fr = np.array(p["fdr_hist"])
    obs = FN[n]["p05_adj_pct"] / 100; obsf = FN[n]["fdr_adj"]
    B.append(dict(dataset=n, draws=p["n"], seed=20261224,
                  observed_frac_p05=round(obs, 4),
                  null_median_frac_p05=round(float(np.median(h)), 4),
                  null_p95_frac_p05=round(float(np.percentile(h, 95)), 4),
                  null_max_frac_p05=round(float(h.max()), 4),
                  empirical_p_frac=round(float((1 + (h >= obs).sum()) / (len(h) + 1)), 4),
                  observed_fdr_genes=obsf,
                  null_median_fdr=float(np.median(fr)), null_p95_fdr=float(np.percentile(fr, 95)),
                  null_max_fdr=int(fr.max()),
                  empirical_p_fdr=round(float((1 + (fr >= obsf).sum()) / (len(fr) + 1)), 4)))
B = pd.DataFrame(B)

C = []
for n in NAMES:
    r = M[n].get("ruv") or {}
    C.append(dict(dataset=n, test="empirical Bayes moderated t (limma construction)",
                  fdr_genes=FN[n].get("fdr_adj_mod", M[n]["v6"]["fdr_adj_mod"]), note="prior variance from trigamma fit"))
    for k in ("k1", "k2", "k3"):
        if k in r:
            C.append(dict(dataset=n, test="RUVg marker-as-negative-control, %s factor(s)" % k[-1],
                          fdr_genes=r[k]["fdr_adj"], note="nominal p<0.05 count %d" % r[k]["p05"]))
ns = M["lacrimal_NSOIonly"]["v6"]
C.append(dict(dataset="lacrimal (NSOI vs normal, n=34)", test="main adjusted model",
              fdr_genes=ns["fdr_adj"], note="nominal p<0.05 count %d; top-100 survival %.0f%%; pi0 crude %.3f" % (ns["p05_adj"], ns["top100_full"] * 100, ns["pi0_raw"])))
C = pd.DataFrame(C)

notes = pd.DataFrame({"note": [
    "S16A denominators: survival percentages are computed over the whole top-N list; a gene that was not tested counts as a failure. The 'tested only' column gives the same quantity after removing untested genes from both numerator and denominator, and is the version reported in the previous draft.",
    "S16B permutation: disease labels permuted with the five compartment scores held fixed, full adjusted model refitted for every gene on every draw. Empirical p = (1 + number of draws at least as extreme as the observed value) / (draws + 1).",
    "S16B note: the lacrimal null for FDR-significant gene counts has a heavy right tail (one draw of 200 reached 1202 genes); percentiles, not maxima, carry the comparison.",
    "S16C sensitivity: moderated t uses the limma construction with prior variance and prior degrees of freedom from the observed variance distribution. RUVg factors are estimated from the marker genes after residualising on disease status, so they are orthogonal to the group indicator and can only change standard errors, not coefficients.",
    "S16C note: reference-based deconvolution (CIBERSORTx, EPIC, xCell) was not run; no signature matrix matched to lacrimal or labial tissue was available offline, and this is stated in the Limitations.",
]})

with pd.ExcelWriter(os.path.join(OUT, "Supplementary_Table_S16_denominators_and_calibration.xlsx")) as w:
    A.to_excel(w, sheet_name="S16A_denominators", index=False)
    B.to_excel(w, sheet_name="S16B_permutation", index=False)
    C.to_excel(w, sheet_name="S16C_sensitivity", index=False)
    notes.to_excel(w, sheet_name="S16D_notes", index=False)
print(A.to_string()); print(); print(B.to_string()); print(); print(C.to_string())

# S13 -> CSV
src = os.path.join(OUT, "Supplementary_Table_S13_cross_gland_matrix.xlsx")
if os.path.exists(src):
    xl = pd.ExcelFile(src)
    print("S13 sheets:", xl.sheet_names)
    parts = []
    for s in xl.sheet_names:
        df = xl.parse(s)
        print(s, df.shape)
        df.insert(0, "sheet", s)
        parts.append(df)
    big = pd.concat(parts, ignore_index=True)
    dst = os.path.join(OUT, "Supplementary_Table_S13_cross_gland_matrix.csv")
    big.to_csv(dst, index=False, encoding="utf-8-sig")
    print("csv MB:", round(os.path.getsize(dst) / 1e6, 2))
else:
    print("S13 xlsx not found")
