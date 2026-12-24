# -*- coding: utf-8 -*-
"""GSE154926 敏感性：加入第六条评分（横纹肌转录本），看残留的 24 个基因是否随之下移。"""
import os, gzip, importlib.util, json, urllib.request
import numpy as np, pandas as pd
from scipy import stats

HERE = r"D:\new-chat\paradol\repo\composition-gland-workflow\code"
spec = importlib.util.spec_from_file_location("bench", os.path.join(HERE, "79_D_composition_benchmark.py"))
bench = importlib.util.module_from_spec(spec); spec.loader.exec_module(bench)
ROOT = r"D:\new-chat\paradol\abpp"; OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
REP = os.path.join(ROOT, "D_pan_gland", "replication")
MARK = set()
for g in bench.ACINAR: MARK |= set(bench.ACINAR[g])
MARK |= set(bench.DUCT) | set(bench.MYO) | set(bench.IMM) | set(bench.STR)
MUSCLE = ["TTN", "MYH2", "MYH7", "ACTN2", "TNNI2", "CASQ1", "ATP2A1", "NEB", "TRDN", "TCAP",
          "NRAP", "CSRP3", "ENO3", "CACNA1S"]

MAP = os.path.join(REP, "hgnc_complete_set.txt")
h = pd.read_csv(MAP, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
h["ensembl_gene_id"] = h["ensembl_gene_id"].str.split(".").str[0]
e2s = dict(zip(h["ensembl_gene_id"], h["symbol"]))
cnt = pd.read_csv(os.path.join(REP, "GSE154926_Raw_gene_counts_43pSS+7HVs.csv.gz"), index_col=0)
cnt = cnt.loc[:, [c for c in cnt.columns if not c.startswith("Unnamed")]]
cnt.index = cnt.index.str.split(".").str[0]
cnt["sym"] = cnt.index.map(e2s)
cnt = cnt.dropna(subset=["sym"])
X = cnt.drop(columns="sym")
logcpm = np.log2(X / X.sum(0) * 1e6 + 1)
logcpm["sym"] = cnt["sym"].values
lm = logcpm.groupby("sym").mean()

SMP = os.path.join(REP, "GSE154926_series_matrix.txt.gz")
with gzip.open(SMP, "rt", encoding="utf-8", errors="replace") as fh:
    titles, diag = [], []
    for ln in fh:
        if ln.startswith("!Sample_title"):
            titles = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
        if ln.startswith("!Sample_characteristics_ch1") and "diagnosis" in ln:
            diag = [x.strip('"').split(":", 1)[1].strip() for x in ln.rstrip("\n").split("\t")[1:]]
DMAP = dict(zip(titles, diag))
y = np.array([0.0 if DMAP.get(c, "").startswith("Healthy") else 1.0 for c in lm.columns])

comps = {}
for k, genes in [("acinar", bench.ACINAR["labial"]), ("duct", bench.DUCT), ("myoepi", bench.MYO),
                 ("immune", bench.IMM), ("stroma", bench.STR)]:
    s, _ = bench.zscore(lm, genes); comps[k] = s
sm, n_used = bench.zscore(lm, MUSCLE)
print("muscle markers used", n_used, "of", len(MUSCLE))


def run(use_six):
    cols = [comps[k] for k in ["acinar", "duct", "myoepi", "immune", "stroma"]]
    if use_six:
        cols.append(sm)
    C = pd.DataFrame(np.array(cols).T, columns=[f"c{i}" for i in range(len(cols))])
    n = len(y)
    X0 = np.column_stack([np.ones(n), C.values])
    X2 = np.column_stack([X0, y]); Xg = np.column_stack([np.ones(n), y])
    rows = []
    for g in lm.index:
        v = lm.loc[g].values.astype(float)
        if np.isnan(v).any() or v.std(ddof=1) == 0: continue
        v = (v - v.mean()) / v.std(ddof=1)
        b0, t0, p0 = bench.fit_t(Xg, v, 1)
        b1, t1, p1 = bench.fit_t(X2, v, X2.shape[1] - 1)
        sse = float(((v - X2 @ np.linalg.lstsq(X2, v, rcond=None)[0]) ** 2).sum())
        sst = float(((v - v.mean()) ** 2).sum())
        if sst <= 1e-12: continue
        if (g in MARK) or (g in MUSCLE) or (sse / sst < 0.01):
            b1, p1 = np.nan, np.nan
        rows.append((g, b0, p0, b1, p1))
    T = pd.DataFrame(rows, columns=["gene", "d_raw", "p_raw", "d_adj", "p_adj"]).set_index("gene")
    T = T[np.isfinite(T.p_raw)]
    ok = T.p_adj.notna()
    T.loc[ok, "fdr_adj"] = stats.false_discovery_control(T.loc[ok, "p_adj"].clip(1e-300, 1).values)
    return T


T5 = pd.read_csv(os.path.join(OUT, "T_GSE154926_v61.csv")).set_index("gene")
T6 = run(True)
T6.reset_index().to_csv(os.path.join(OUT, "T_GSE154926_sixscore_v61.csv"), index=False)
hits5 = set(T5.index[T5.fdr_adj < .05])
hits6 = set(T6.index[(T6.fdr_adj < .05).fillna(False)])
print("muscle score rho with immune score:",
      round(float(stats.spearmanr(sm, comps["immune"]).statistic), 3))
print("FDR<0.05  five scores:", len(hits5), " +muscle:", len(hits6))
print("surviving muscle genes of the 24, after adding the score:",
      sorted([g for g in hits5 if g in MUSCLE and g in hits6]))
print("new hits not in the five-score set:", sorted(hits6 - hits5)[:20])
print("p_adj of TTN/MYH2/ACTN2 with six scores:",
      {g: round(float(T6.loc[g, "p_adj"]), 4) for g in ["TTN", "MYH2", "ACTN2", "NEB", "ATP2A1"] if g in T6.index})
json.dump(dict(n_hits_five=sorted(hits5), n_hits_six=sorted(hits6),
               muscle_genes_in_hits5=sorted([g for g in hits5 if g in MUSCLE]),
               rho_muscle_immune=float(stats.spearmanr(sm, comps["immune"]).statistic),
               p_adj_six={g: (float(T6.loc[g, "p_adj"]) if g in T6.index else None) for g in MUSCLE}),
          open(os.path.join(OUT, "muscle_sensitivity_v61.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("saved")
