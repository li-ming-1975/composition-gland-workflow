# -*- coding: utf-8 -*-
"""GSE154926（巴西小唾液腺 bulk RNA-seq，43 pSS + 7 HV）复现：同一模型、同一剔除规则、200 次置换。"""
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
SURV = ["CPSF2", "HERPUD1", "KLHL9", "POU6F1", "XDH"]

# ---- ENSG -> symbol（HGNC 官方表）----
MAP = os.path.join(REP, "hgnc_complete_set.txt")
if not (os.path.exists(MAP) and os.path.getsize(MAP) > 1e6):
    urllib.request.urlretrieve("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt", MAP)
h = pd.read_csv(MAP, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
h["ensembl_gene_id"] = h["ensembl_gene_id"].str.split(".").str[0]
e2s = dict(zip(h["ensembl_gene_id"], h["symbol"]))
print("hgnc map", len(e2s))

cnt = pd.read_csv(os.path.join(REP, "GSE154926_Raw_gene_counts_43pSS+7HVs.csv.gz"), index_col=0)
cnt = cnt.loc[:, [c for c in cnt.columns if not c.startswith("Unnamed")]]
cnt.index = cnt.index.str.split(".").str[0]
cnt["sym"] = cnt.index.map(e2s)
cnt = cnt.dropna(subset=["sym"])
print("counts", cnt.shape, "mapped", cnt.sym.nunique())
X = cnt.drop(columns="sym")
cpm = X / X.sum(0) * 1e6
logcpm = np.log2(cpm + 1)
logcpm["sym"] = cnt["sym"].values
lm = logcpm.groupby("sym").mean()
print("gene-level", lm.shape)

# 分组取自 series matrix 的 diagnosis 字段
import gzip, urllib.request
SMP = os.path.join(REP, "GSE154926_series_matrix.txt.gz")
if not os.path.exists(SMP):
    urllib.request.urlretrieve("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154926/matrix/GSE154926_series_matrix.txt.gz", SMP)
with gzip.open(SMP, "rt", encoding="utf-8", errors="replace") as fh:
    titles, diag = [], []
    for ln in fh:
        if ln.startswith("!Sample_title"):
            titles = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
        if ln.startswith("!Sample_characteristics_ch1") and "diagnosis" in ln:
            diag = [x.strip('"').split(":", 1)[1].strip() for x in ln.rstrip("\n").split("\t")[1:]]
DMAP = dict(zip(titles, diag))
y = np.array([0.0 if DMAP.get(c, "").startswith("Healthy") else 1.0 for c in lm.columns])
print("groups: HV", int((y == 0).sum()), "pSS", int((y == 1).sum()))


def model(logmat, ybin):
    comps = {}
    for k, genes in [("acinar", bench.ACINAR["labial"]), ("duct", bench.DUCT), ("myoepi", bench.MYO),
                     ("immune", bench.IMM), ("stroma", bench.STR)]:
        s, _ = bench.zscore(logmat, genes)
        comps[k] = s
    C = pd.DataFrame(comps)
    n = len(ybin)
    X0 = np.column_stack([np.ones(n), C.values])
    X2 = np.column_stack([X0, ybin]); Xg = np.column_stack([np.ones(n), ybin])
    rows = []
    for g in logmat.index:
        v = logmat.loc[g].values.astype(float)
        if np.isnan(v).any() or v.std(ddof=1) == 0:
            continue
        v = (v - v.mean()) / v.std(ddof=1)
        b0, t0, p0 = bench.fit_t(Xg, v, 1); b1, t1, p1 = bench.fit_t(X2, v, X2.shape[1] - 1)
        sse1 = float(((v - X2 @ np.linalg.lstsq(X2, v, rcond=None)[0]) ** 2).sum())
        sst = float(((v - v.mean()) ** 2).sum())
        if sst <= 1e-12: continue
        if (g in MARK) or (sse1 / sst < 0.01):
            b1, p1 = np.nan, np.nan
        rows.append((g, b0, p0, b1, p1))
    T = pd.DataFrame(rows, columns=["gene", "d_raw", "p_raw", "d_adj", "p_adj"]).set_index("gene")
    T = T[np.isfinite(T.p_raw)]
    T["fdr_raw"] = stats.false_discovery_control(T.p_raw.clip(1e-300, 1).values)
    ok = T.p_adj.notna()
    T.loc[ok, "fdr_adj"] = stats.false_discovery_control(T.loc[ok, "p_adj"].clip(1e-300, 1).values)
    T = T.sort_values("p_raw")
    res = dict(cohort="GSE154926_minor_pSSvsHV", n_sample=n, n_gene=int(len(T)),
               n_tested=int(ok.sum()), n_excluded=int((~ok).sum()),
               fdr_raw=int((T.fdr_raw < .05).sum()), fdr_adj=int((T.loc[ok, "fdr_adj"] < .05).sum()),
               p05_raw=int((T.p_raw < .05).sum()), p05_adj=int((T.loc[ok, "p_adj"] < .05).sum()),
               p05_adj_pct=float((T.loc[ok, "p_adj"] < .05).mean() * 100),
               top100=float(((T.head(100).p_adj.fillna(1)) < .05).sum()) / 100,
               rho_rank=float(stats.spearmanr(T.d_raw.abs(), T.d_adj.abs(), nan_policy="omit").correlation))
    surv = {}
    for g in SURV:
        if g in T.index:
            r = T.loc[g]
            surv[g] = dict(d_raw=float(r.d_raw), p_raw=float(r.p_raw),
                           d_adj=float(r.d_adj) if np.isfinite(r.d_adj) else None,
                           p_adj=float(r.p_adj) if np.isfinite(r.p_adj) else None,
                           fdr_adj=float(r.fdr_adj) if np.isfinite(r.get("fdr_adj", np.nan)) else None,
                           marker=g in MARK)
    res["survivors"] = surv
    return res, T, X0


r, T, X0 = model(lm, y)
T.reset_index().to_csv(os.path.join(OUT, "T_GSE154926_v61.csv"), index=False)
print(json.dumps({k: v for k, v in r.items() if k != "survivors"}, indent=1, ensure_ascii=False))
print(pd.DataFrame(r["survivors"]).T.round(4))

# ---- 置换零分布（检验集与主模型一致）----
tested = T.index[T.p_adj.notna()]
genes = [g for g in tested if g in lm.index]
V = lm.loc[genes].values.astype(float)
okg = np.isfinite(V).all(1) & (V.std(1, ddof=1) > 0)
V = V[okg]
Y = ((V - V.mean(1, keepdims=True)) / V.std(1, ddof=1, keepdims=True)).T
df = X0.shape[0] - (X0.shape[1] + 1)


def draw(yy):
    Xc = np.column_stack([X0, yy])
    A = np.linalg.pinv(Xc.T @ Xc); B = A @ Xc.T @ Y
    sse = ((Y - Xc @ B) ** 2).sum(0)
    se = np.sqrt(sse / df * A[-1, -1])
    t = B[-1] / np.where(se > 0, se, np.nan)
    p = 2 * stats.t.sf(np.abs(t), df)
    q = stats.false_discovery_control(np.clip(p, 1e-300, 1))
    return float((p < .05).mean() * 100), int((q < .05).sum())


obs_nom, obs_fdr = draw(y)
rng = np.random.default_rng(20261224)
sims = np.array([draw(rng.permutation(y)) for _ in range(200)])
s = sims[:, 0]; f = sims[:, 1].astype(int)
cal = dict(label="GSE154926", n_tested=int(len(genes)), n_perm=200, seed=20261224,
           observed_nominal_pct=obs_nom, observed_fdr=obs_fdr,
           null_nominal_median=float(np.median(s)), null_nominal_p95=float(np.percentile(s, 95)),
           null_nominal_max=float(s.max()),
           null_fdr_median=float(np.median(f)), null_fdr_p95=float(np.percentile(f, 95)),
           null_fdr_max=int(f.max()),
           emp_p_nominal=float((1 + (s >= obs_nom).sum()) / 201),
           emp_p_fdr=float((1 + (f >= obs_fdr).sum()) / 201))
print(json.dumps(cal, indent=1, ensure_ascii=False))

old = json.load(open(os.path.join(OUT, "replication_results_v6.json"), encoding="utf-8"))
old["GSE154926"] = r
json.dump(old, open(os.path.join(OUT, "replication_results_v61.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
oc = json.load(open(os.path.join(OUT, "replication_calibration_v6.json"), encoding="utf-8"))
oc["GSE154926"] = cal
json.dump(oc, open(os.path.join(OUT, "replication_calibration_v61.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("saved v61 json")
