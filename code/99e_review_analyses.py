# -*- coding: utf-8 -*-
"""v6：按 Genome Medicine 审稿意见做的重分析
M1 分母        全分母（剔除计为失败）与缩减分母并列
M2 剔除规则    marker-identity + 残差方差<1% 取代 R2>0.8
M3 置换校准    固定协变量、置换分组标签
M4 名义/FDR    同一批基因同时给出两套口径、pi0
M6 对照臂      RUVg（标记基因为阴性对照）+ 调节 t（limma 式）
"""
import os, json
import numpy as np, pandas as pd
from scipy import stats, special
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("DATA_ROOT", r"D:\new-chat\paradol\abpp")
OUT = os.environ.get("OUT_DIR", r"D:\new-chat\paradol\bioinfo\Paper3")
D = os.path.join(ROOT, "D_pan_gland"); HD = os.path.join(ROOT, "human_data")

spec = importlib.util.spec_from_file_location("b79", os.path.join(HERE, "79_D_composition_benchmark.py"))
b79 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b79)
ACINAR, DUCT, MYO, IMM, STR = b79.ACINAR, b79.DUCT, b79.MYO, b79.IMM, b79.STR
read_sm, gpl570, to_log, collapse_genes, zscore = b79.read_sm, b79.gpl570, b79.to_log, b79.collapse_genes, b79.zscore
MARK = set(sum(ACINAR.values(), [])) | set(DUCT) | set(MYO) | set(IMM) | set(STR)

def fit_col(Y, X, j):
    n, k = X.shape
    A = np.linalg.pinv(X.T @ X)
    B = A @ (X.T @ Y.T)
    XtY = X.T @ Y.T
    sst = (Y ** 2).sum(1)
    sse = np.clip(sst - (B * XtY).sum(0), 1e-12, None)
    df = n - k
    s2 = sse / df
    se = np.sqrt(np.clip(np.diag(A)[j], 1e-12, None) * s2)
    t = B[j] / se
    p = 2 * stats.t.sf(np.abs(t), df)
    return B[j], t, p, s2, df

def r2_of(Y, X):
    P = np.linalg.pinv(X.T @ X); B = P @ (X.T @ Y.T)
    sst = (Y ** 2).sum(1); sse = np.clip(sst - (B * (X.T @ Y.T)).sum(0), 0, None)
    return np.clip(1 - sse / sst, 0, 1)

def bh(p):
    return stats.false_discovery_control(np.clip(np.asarray(p, float), 1e-300, 1))

def pi0(p, lam=0.5):
    return float((np.asarray(p) > lam).mean() / (1 - lam))

def inv_trigamma(x, it=80):
    v = 0.5 + 1.0 / x if x < 1 else 1.0 / np.sqrt(x)
    for _ in range(it):
        f = special.polygamma(1, v) - x; f2 = special.polygamma(2, v)
        v -= f / f2
        if abs(f) < 1e-11: break
    return v

def ebayes(s2, df):
    s2 = np.clip(s2, 1e-12, None); z = np.log(s2)
    e = z - special.digamma(df / 2.) + np.log(df / 2.)
    s0sq = float(np.exp(e.mean()))
    tgt = e.var(ddof=1) - special.polygamma(1, df / 2.)
    d0 = 6.0 if tgt <= 0 else float(2 * inv_trigamma(tgt))
    return d0, s0sq

def build(logmat, group, dis, ctl, gland):
    comp = {}
    for k, genes in [("acinar", ACINAR[gland]), ("duct", DUCT), ("myoepi", MYO), ("immune", IMM), ("stroma", STR)]:
        s, av = zscore(logmat, genes)
        if s is not None: comp[k] = s
    Cm = pd.DataFrame(comp).loc[logmat.columns]
    mask = ((group == dis) | (group == ctl)).values
    Cm = Cm[mask]; lm = logmat.loc[:, mask]
    y = (group[mask] == dis).astype(float).values
    cols = [c for c in ["acinar", "duct", "myoepi", "immune", "stroma"] if c in Cm.columns]
    Y = lm.values.astype(float)
    keep = np.isfinite(Y).all(1) & (Y.std(1, ddof=1) > 0)
    Y = Y[keep]; genes = lm.index[keep]
    Y = (Y - Y.mean(1, keepdims=True)) / Y.std(1, ddof=1, keepdims=True)
    Xs = np.column_stack([np.ones(len(y))] + [Cm[c].values for c in cols])
    return dict(genes=genes, Y=Y, y=y, Xs=Xs, Xg=np.column_stack([np.ones(len(y)), y]),
                cols=cols, n=int(mask.sum()), Cm=Cm, is_marker=np.array([g in MARK for g in genes]))

def run(bd, nperm=200, seed=20261224):
    Y, y, Xs, Xg = bd["Y"], bd["y"], bd["Xs"], bd["Xg"]
    b0, t0, p0, s20, df0 = fit_col(Y, Xg, 1)
    r2 = r2_of(Y, Xs)
    Xa = np.column_stack([Xs, y])
    b1, t1, p1, s21, df1 = fit_col(Y, Xa, Xa.shape[1] - 1)
    # 调节 t
    d0, s0sq = ebayes(s21, df1)
    s2p = (d0 * s0sq + df1 * s21) / (d0 + df1)
    P = np.linalg.pinv(Xa.T @ Xa)
    t1m = b1 / np.sqrt(np.clip(np.diag(P)[-1], 1e-12, None) * s2p)
    p1m = 2 * stats.t.sf(np.abs(t1m), df1 + d0)
    d0r, s0r = ebayes(s20, df0)
    Pg = np.linalg.pinv(Xg.T @ Xg); s2pr = (d0r * s0r + df0 * s20) / (d0r + df0)
    t0m = b0 / np.sqrt(np.clip(np.diag(Pg)[1], 1e-12, None) * s2pr); p0m = 2 * stats.t.sf(np.abs(t0m), df0 + d0r)

    T = pd.DataFrame(dict(gene=bd["genes"], d_raw=b0, t_raw=t0, p_raw=p0, r2_comp=r2, d_adj=b1,
                          p_adj=p1, p_raw_mod=p0m, p_adj_mod=p1m, is_marker=bd["is_marker"])).set_index("gene")
    T["ex_v5"] = T.r2_comp > 0.8
    T["ex_v6"] = T.is_marker | ((1 - T.r2_comp) < 0.01)
    T["fdr_raw"] = bh(T.p_raw)
    for tag in ("v5", "v6"):
        ok = ~T["ex_" + tag]
        T["fdr_adj_" + tag] = np.nan
        T.loc[ok, "fdr_adj_" + tag] = bh(T.loc[ok, "p_adj"])
        T["fdr_adj_mod_" + tag] = np.nan
        T.loc[ok, "fdr_adj_mod_" + tag] = bh(T.loc[ok, "p_adj_mod"])
    return T

def metrics(T, tag):
    ex = T["ex_" + tag]; fdr = T["fdr_adj_" + tag]; fdrM = T["fdr_adj_mod_" + tag]
    order = T.p_raw.values.argsort()
    rk = np.empty(len(T), int); rk[order] = np.arange(1, len(T) + 1)
    o = {}
    o["n_genes"] = int(len(T)); o["n_tested"] = int((~ex).sum()); o["n_excluded"] = int(ex.sum())
    o["fdr_raw"] = int((T.fdr_raw < .05).sum()); o["fdr_adj"] = int((fdr < .05).sum())
    o["p05_raw"] = int((T.p_raw < .05).sum()); o["p05_adj"] = int((T.p_adj < .05).sum())
    o["p05_adj_frac"] = float((T.p_adj[~ex] < .05).mean())
    o["fdr_adj_mod"] = int((fdrM < .05).sum())
    for N in (100, 500):
        top = order[:N]
        o["top%d_full" % N] = float((T.p_adj.values[top] < .05).mean())
        red = top[~ex.values[top]]
        o["top%d_red" % N] = float((T.p_adj.values[red] < .05).mean()) if len(red) else float("nan")
        o["top%d_excl" % N] = int(ex.values[top].sum())
        o["top%d_fdrsurv" % N] = float((fdr.values[top] < .05).sum()) / N
    sig = np.where((T.p_raw.values < .05) & (~ex.values))[0]
    o["shrink"] = float(np.median(np.abs(T.d_raw.values[sig]) / (np.abs(T.d_adj.values[sig]) + 1e-6)))
    o["rho_rank"] = float(stats.spearmanr(T.p_raw, T.p_adj.fillna(1)).correlation)
    o["pi0_raw"] = pi0(T.p_raw.values); o["pi0_adj"] = pi0(T.p_adj.values[~ex.values])
    o["top50_beyond500"] = int(((rk[:50] > 500) | ex.values[order[:50]]).sum())
    o["only_after"] = int(((T.p_adj.values < .05) & (rk > 100)).sum())
    o["only_after_fdr"] = int(((fdr.values < .05) & (rk > 100)).sum())
    return o

def perm(T, bd, nperm=200, seed=20261224, tag="v6"):
    Y, Xs, y = bd["Y"], bd["Xs"], bd["y"]
    ex = T["ex_" + tag].values
    order = T.p_raw.values.argsort()
    Yt = Y[order]; ext = ex[order]
    rng = np.random.default_rng(seed)
    fc, fy, ft = [], [], []
    for _ in range(nperm):
        Xp = np.column_stack([Xs, rng.permutation(y)])
        _, _, pp, _, _ = fit_col(Yt, Xp, Xp.shape[1] - 1)
        tt = pp[~ext]
        fc.append(float((tt < .05).mean())); fy.append(int((bh(tt) < .05).sum()))
        ft.append(float((pp[:100][~ext[:100]] < .05).mean()) if (~ext[:100]).any() else np.nan)
    return dict(n=nperm, frac05_mean=float(np.mean(fc)), frac05_p95=float(np.percentile(fc, 95)),
                fdr_mean=float(np.mean(fy)), fdr_p95=float(np.percentile(fy, 95)), fdr_max=int(np.max(fy)),
                top100_mean=float(np.nanmean(ft)), top100_p95=float(np.nanpercentile(ft, 95)),
                hist=list(fc), fdr_hist=list(fy))

def ruvg(T, bd, ks=(1, 2, 3)):
    Y, Xs, y = bd["Y"], bd["Xs"], bd["y"]
    mk = bd["is_marker"]
    Xg = np.column_stack([np.ones(len(y)), y])
    R = Y[mk].T - Xg @ (np.linalg.pinv(Xg) @ Y[mk].T)
    U, S, Vt = np.linalg.svd(R, full_matrices=False)
    out = {}
    ex = T["ex_v6"].values
    for k in ks:
        W = U[:, :k]
        X3 = np.column_stack([Xs, y, W])
        _, _, p, _, _ = fit_col(Y, X3, Xs.shape[1])
        out["k%d" % k] = dict(fdr_adj=int((bh(p[~ex]) < .05).sum()), p05=int((p[~ex] < .05).sum()),
                              corr_group=[round(float(np.corrcoef(W[:, i], y)[0, 1]), 3) for i in range(k)])
    out["sv_share"] = [round(float(S[i] ** 2 / (S ** 2).sum()), 3) for i in range(3)]
    return out

if __name__ == "__main__":
    res = {}
    # 泪腺
    aff, meta = read_sm(os.path.join(HD, "GSE105149", "GSE105149_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    diag = None
    for row in meta["char"]:
        if row[0].lower().startswith("diagnosis"):
            diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
    grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"), index=lm.columns)
    bd = build(lm, grp, "Inflamed", "Normal", "lacrimal")
    T = run(bd); T.to_pickle(os.path.join(D, "T_lacrimal_v6.pkl"))
    res["lacrimal"] = dict(v5=metrics(T, "v5"), v6=metrics(T, "v6"), perm=perm(T, bd), ruv=ruvg(T, bd))
    # 泪腺分层：Normal vs NSOI
    sub = diag[(diag.str.lower().str.contains("normal")) | (diag.str.upper().str.contains("NSOI"))]
    g2 = pd.Series(np.where(sub.str.lower().str.contains("normal"), "Normal", "Inflamed"), index=sub.index)
    bd2 = build(lm[sub.index], g2, "Inflamed", "Normal", "lacrimal")
    T2 = run(bd2)
    res["lacrimal_NSOIonly"] = dict(n=bd2["n"], v6=metrics(T2, "v6"))
    # 分诊断的 compartment 均值
    Cm = bd["Cm"].copy(); Cm["dx"] = diag.reindex(Cm.index).values
    res["lacrimal_by_dx"] = Cm.groupby("dx").mean().round(3).to_dict()
    print("lacrimal done")
    # 腮腺
    aff, meta = read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control" for t in meta["title"]], index=lm.columns)
    bd = build(lm, grp, "pSS", "Control", "parotid")
    T = run(bd); T.to_pickle(os.path.join(D, "T_parotid_v6.pkl"))
    res["parotid"] = dict(v5=metrics(T, "v5"), v6=metrics(T, "v6"), perm=perm(T, bd), ruv=ruvg(T, bd))
    print("parotid done")
    # 唇腺
    aff, meta = read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]], index=lm.columns)
    bd = build(lm, grp, "IgG4", "SS", "labial")
    T = run(bd); T.to_pickle(os.path.join(D, "T_labial_v6.pkl"))
    res["labial"] = dict(v5=metrics(T, "v5"), v6=metrics(T, "v6"), perm=perm(T, bd), ruv=ruvg(T, bd))
    print("labial done")
    # 结膜
    aff, meta = read_sm(os.path.join(HD, "GSE311496_series_matrix.txt.gz"))
    lm = to_log(aff)
    diag = None
    for row in meta["char"]:
        if row[0].lower().startswith("diagnosis"):
            diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
    grp = pd.Series(np.where(diag.str.contains("Control", case=False), "Control", "DED"), index=lm.columns)
    bd = build(lm, grp, "DED", "Control", "conjunctiva")
    T = run(bd); T.to_pickle(os.path.join(D, "T_conjunctiva_v6.pkl"))
    res["conjunctiva"] = dict(v5=metrics(T, "v5"), v6=metrics(T, "v6"), perm=perm(T, bd))
    print("conjunctiva done")
    with open(os.path.join(OUT, "revision_metrics_v6.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    for d in ("lacrimal", "parotid", "labial", "conjunctiva"):
        print("\n===", d)
        print(" v5:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[d]["v5"].items()})
        print(" v6:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[d]["v6"].items()})
        p = res[d]["perm"]; print(" perm: mean05=%.3f p95=%.3f fdrMean=%.1f fdrP95=%.1f topMean=%.3f topP95=%.3f"
                                  % (p["frac05_mean"], p["frac05_p95"], p["fdr_mean"], p["fdr_p95"], p["top100_mean"], p["top100_p95"]))
        if "ruv" in res[d]: print(" ruv:", res[d]["ruv"])


