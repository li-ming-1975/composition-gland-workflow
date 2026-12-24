# -*- coding: utf-8 -*-
"""M1 对照：同一批数据、同一指标下，把五个标记评分与
   (a) 前 3 主成分、(b) 残差 SVD 替代变量、(c) 仅免疫评分 作为协变量做对照。
   输出：method_comparison.csv、comparator_axis_corr.csv、histology_axis.csv
"""
import os, importlib.util, json
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *[".."]))
ROOT = os.environ.get("DATA_ROOT", r"D:\new-chat\paradol\abpp")
OUT = os.environ.get("OUT_DIR", REPO)

spec = importlib.util.spec_from_file_location("bench", os.path.join(os.path.dirname(__file__), "79_D_composition_benchmark.py"))
bench = importlib.util.module_from_spec(spec); spec.loader.exec_module(bench)

D = os.path.join(ROOT, "D_pan_gland")
H = os.path.join(ROOT, "human_data")
C = os.path.join(ROOT, "C_human_bulk")

def scores_of(logmat, gland):
    comp = {}
    for k, genes in [("acinar", bench.ACINAR[gland]), ("duct", bench.DUCT), ("myoepi", bench.MYO),
                     ("immune", bench.IMM), ("stroma", bench.STR)]:
        s, av = bench.zscore(logmat, genes)
        if s is not None:
            comp[k] = s
    return pd.DataFrame(comp).loc[logmat.columns]

def pcs(logmat, k=3, ntop=2000):
    z = logmat.sub(logmat.mean(axis=1), axis=0).div(logmat.std(axis=1).replace(0, np.nan), axis=0).dropna()
    v = z.var(axis=1).sort_values(ascending=False)
    z = z.loc[v.index[:ntop]]
    u, s, vt = np.linalg.svd(z.values, full_matrices=False)
    return pd.DataFrame(vt[:k].T * s[:k], index=logmat.columns, columns=[f"PC{i+1}" for i in range(k)])

def svs(logmat, ybin, k=3, ntop=5000):
    z = logmat.sub(logmat.mean(axis=1), axis=0).div(logmat.std(axis=1).replace(0, np.nan), axis=0).dropna()
    v = z.var(axis=1).sort_values(ascending=False)
    z = z.loc[v.index[:ntop]]
    Y = z.values
    X = np.column_stack([np.ones(len(ybin)), ybin])
    B = np.linalg.lstsq(X, Y.T, rcond=None)[0]
    R = Y.T - X @ B
    u, s, vt = np.linalg.svd(R, full_matrices=False)
    cand = []
    for i in range(min(15, u.shape[1])):
        vv = u[:, i]
        r = abs(np.corrcoef(vv, ybin)[0, 1])
        if r < 0.2:
            cand.append(vv)          # 不取与分组共线的成分，避免吃掉效应
        if len(cand) == k:
            break
    V = np.column_stack(cand)
    V = V - X @ np.linalg.lstsq(X, V, rcond=None)[0]
    return pd.DataFrame(V, index=logmat.columns, columns=[f"SV{i+1}" for i in range(V.shape[1])])

def run_cov(logmat, ybin, Cov, label):
    n = len(ybin)
    X1 = np.column_stack([np.ones(n), Cov.values])
    X2 = np.column_stack([X1, ybin])
    Xg = np.column_stack([np.ones(n), ybin])
    rows = []
    for g in logmat.index:
        vv = logmat.loc[g].values.astype(float)
        if np.isnan(vv).any() or vv.std(ddof=1) == 0:
            continue
        vv = (vv - vv.mean()) / vv.std(ddof=1)
        b0, t0, p0 = bench.fit_t(Xg, vv, 1)
        b1, t1, p1 = bench.fit_t(X2, vv, X2.shape[1] - 1)
        sse0 = float(((vv - X1 @ np.linalg.lstsq(X1, vv, rcond=None)[0]) ** 2).sum())
        sst = float(((vv - vv.mean()) ** 2).sum())
        if not np.isfinite(sst) or sst <= 1e-12:
            continue
        r2 = 1 - sse0 / sst
        if r2 > 0.8:
            b1, p1 = np.nan, np.nan
        rows.append((g, b0, p0, r2, b1, p1))
    T = pd.DataFrame(rows, columns=["gene", "d_raw", "p_raw", "r2", "d_adj", "p_adj"]).set_index("gene")
    T["fdr_raw"] = stats.false_discovery_control(T.p_raw.clip(1e-300, 1).values)
    ok = T.p_adj.notna()
    T.loc[ok, "fdr_adj"] = stats.false_discovery_control(T.loc[ok, "p_adj"].clip(1e-300, 1).values)
    T = T.sort_values("p_raw")
    sig = T[(T.p_raw < .05).values & ok.values]
    shrink = float((sig.d_raw.abs() / (sig.d_adj.abs() + 1e-6)).median()) if len(sig) > 10 else np.nan
    surv = {}
    for N in (100, 500):
        top = T.head(N); tt = top[top.p_adj.notna()]
        surv[N] = float((tt.p_adj < .05).mean()) if len(tt) else np.nan
    return dict(covariate_set=label, n_cov=Cov.shape[1],
                median_r2=float(T.r2.median()),
                fdr_raw=int((T.fdr_raw < .05).sum()), fdr_adj=int((T.loc[ok, "fdr_adj"] < .05).sum()),
                top100=surv[100], top500=surv[500], shrink=shrink,
                rho_rank=float(stats.spearmanr(T.d_raw.abs(), T.d_adj.abs(), nan_policy="omit").correlation)), T

def one(name, logmat, grp, dis, ctl, gland):
    mask = ((grp == dis) | (grp == ctl)).values
    lm = logmat.loc[:, mask]
    ybin = (grp[mask] == dis).astype(float).values
    S = scores_of(lm, gland)
    P = pcs(lm); V = svs(lm, ybin)
    # 协变量与五个评分的相关（说明 PCA/SV 能否归属到某一室）
    cc = {}
    for c in list(P.columns) + list(V.columns):
        cc[c] = {k: stats.spearmanr(P[c] if c in P else V[c], S[k]).correlation for k in S.columns}
    ccdf = pd.DataFrame(cc).T
    ccdf["n_comp_abs_r_gt_0.4"] = (ccdf.abs() > 0.4).sum(axis=1)
    ccdf["max_abs_r"] = ccdf[S.columns].abs().max(axis=1)
    ccdf["dataset"] = name
    res = []
    for label, Cov in [("five marker scores", S), ("PC1-3", P), ("PC1 only", P[["PC1"]]), ("SV1-3", V), ("SV1 only", V[["SV1"]]), ("immune score only", S[["immune"]])]:
        r, _ = run_cov(lm, ybin, Cov, label); r["dataset"] = name
        res.append(r)
    return pd.DataFrame(res), ccdf, S, P, V, lm, ybin

if __name__ == "__main__":
    allres, allcc = [], []
    # 1 泪腺
    aff, meta = bench.read_sm(os.path.join(H, "GSE105149", "GSE105149_series_matrix.txt.gz"))
    lm = bench.collapse_genes(aff, bench.gpl570())
    diag = [r for r in meta["char"] if r[0].lower().startswith("diagnosis")][0]
    diag = pd.Series([v.split(":", 1)[1].strip() for v in diag], index=lm.columns)
    grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"), index=lm.columns)
    r, cc, *_ = one("lacrimal_GSE105149", lm, grp, "Inflamed", "Normal", "lacrimal")
    allres.append(r); allcc.append(cc)
    # 2 腮腺
    aff, meta = bench.read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    lm = bench.collapse_genes(aff, bench.gpl570())
    grp = pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control"
                     for t in meta["title"]], index=lm.columns)
    r, cc, *_ = one("parotid_GSE40611", lm, grp, "pSS", "Control", "parotid")
    allres.append(r); allcc.append(cc)
    # 3 唇腺
    aff, meta = bench.read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    lm = bench.collapse_genes(aff, bench.gpl570())
    grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]], index=lm.columns)
    r, cc, *_ = one("labial_GSE40568", lm, grp, "IgG4", "SS", "labial")
    allres.append(r); allcc.append(cc)

    R = pd.concat(allres, ignore_index=True)
    R.to_csv(os.path.join(OUT, "method_comparison.csv"), index=False)
    CC = pd.concat(allcc); CC.to_csv(os.path.join(OUT, "comparator_axis_corr.csv"), index=True)
    print(R.round(3).to_string(index=False))
    print()
    print(CC.round(2).to_string())



