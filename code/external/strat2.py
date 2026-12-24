# -*- coding: utf-8 -*-
"""步骤2：同一判据下的随机标记集对照，按表达量十分位配比抽样"""
import os, json, importlib.util
import numpy as np
import pandas as pd

ROOT = r"D:\new-chat\paradol\abpp"
D = os.path.join(ROOT, "D_pan_gland")
OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
os.environ["DATA_ROOT"] = ROOT
spec = importlib.util.spec_from_file_location(
    "bm", r"D:\new-chat\paradol\repo\composition-gland-workflow\code\79_D_composition_benchmark.py")
bm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bm)

REPS = 200
rng = np.random.default_rng(20261224)
GPL = bm.gpl570()


def sets_of(gland):
    return [("acinar", bm.ACINAR[gland]), ("duct", bm.DUCT), ("myoepi", bm.MYO),
            ("immune", bm.IMM), ("stroma", bm.STR)]


def score_ok(M, genes):
    av = [g for g in genes if g in M.index]
    if len(av) < 2:
        return None
    s = M.loc[av]
    z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
    v = z.mean(axis=0).values.astype(float)
    return v if np.isfinite(v).all() else None


def r2_med(M, scs):
    X = np.column_stack([np.ones(M.shape[1])] + scs)
    Y = M.values.astype(float).T
    Yc = Y - Y.mean(axis=0, keepdims=True)
    H = X @ np.linalg.pinv(X.T @ X) @ X.T
    HY = H @ Yc
    den = (Yc ** 2).sum(0)
    num = (HY ** 2).sum(0)
    ok = np.isfinite(den) & (den > 1e-12)
    r = num[ok] / den[ok]
    r = r[np.isfinite(r)]
    return float(np.median(r)) if len(r) else np.nan


def load(name):
    H = os.path.join(ROOT, "human_data")
    if name == "lacrimal":
        aff, meta = bm.read_sm(os.path.join(H, "GSE105149", "GSE105149_series_matrix.txt.gz"))
        lm = bm.collapse_genes(aff, GPL)
        diag = None
        for row in meta["char"]:
            if row[0].lower().startswith("diagnosis"):
                diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
        grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"),
                        index=lm.columns)
        keep = (grp == "Inflamed") | (grp == "Normal")
    elif name == "parotid":
        aff, meta = bm.read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
        lm = bm.collapse_genes(aff, GPL)
        grp = pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control"
                         for t in meta["title"]], index=lm.columns)
        keep = pd.Series(True, index=lm.columns)
    elif name == "labial":
        aff, meta = bm.read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
        lm = bm.collapse_genes(aff, GPL)
        grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]],
                        index=lm.columns)
        keep = pd.Series(True, index=lm.columns)
    else:
        aff, meta = bm.read_sm(os.path.join(H, "GSE311496_series_matrix.txt.gz"))
        lm = bm.to_log(aff)
        diag = None
        for row in meta["char"]:
            if row[0].lower().startswith("diagnosis"):
                diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
        grp = pd.Series(np.where(diag.str.contains("Control", case=False), "Control", "DED"),
                        index=lm.columns)
        keep = pd.Series(True, index=lm.columns)
    M = lm.loc[:, keep.values]
    M = M[M.notna().all(axis=1)]
    M = M[M.std(axis=1, ddof=1) > 0]
    return M


res = {}
for name in ["lacrimal", "parotid", "labial", "conjunctiva"]:
    M = load(name)
    sets = sets_of(name)
    sc = [score_ok(M, g) for _, g in sets]
    if any(s is None for s in sc):
        print(name, "marker missing"); continue
    obs = r2_med(M, sc)
    me = M.mean(axis=1)
    bins = pd.qcut(me.rank(method="first"), 10, labels=False).values
    bin_of = pd.Series(bins, index=M.index)
    pool = np.array(M.index)

    def draw(strat):
        out = []
        for _, genes in sets:
            genes = [g for g in genes if g in bin_of.index]
            if strat:
                pick = []
                for b, grp in pd.Series(genes).groupby(bin_of.loc[genes].values):
                    cand = pool[bins == b]
                    k = min(len(grp), len(cand))
                    pick += list(rng.choice(cand, size=k, replace=False))
            else:
                pick = list(rng.choice(pool, size=len(genes), replace=False))
            out.append(score_ok(M, pick))
        if any(s is None for s in out):
            return np.nan
        return r2_med(M, out)

    a = np.array([draw(False) for _ in range(REPS)], dtype=float)
    b = np.array([draw(True) for _ in range(REPS)], dtype=float)
    res[name] = dict(samples=int(M.shape[1]), genes=int(M.shape[0]),
                     n_marker=[len(g) for _, g in sets],
                     observed=round(obs, 3),
                     null_random_median=round(float(np.nanmedian(a)), 3),
                     null_random_q95=round(float(np.nanpercentile(a, 95)), 3),
                     null_strat_median=round(float(np.nanmedian(b)), 3),
                     null_strat_q95=round(float(np.nanpercentile(b, 95)), 3),
                     p_vs_random=round(float(np.nanmean(a >= obs)), 3),
                     p_vs_strat=round(float(np.nanmean(b >= obs)), 3))
    print(name, json.dumps(res[name]), flush=True)

json.dump(res, open(os.path.join(OUT, "stratified_marker_null.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("saved")
