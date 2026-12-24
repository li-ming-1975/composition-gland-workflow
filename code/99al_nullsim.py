# -*- coding: utf-8 -*-
"""仅含组成差异、零直接效应的零模型（wild bootstrap），替代固定标签置换。"""
import os, json, sys, importlib.util
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\new-chat\paradol\repo\composition-gland-workflow\code"
os.environ.setdefault("DATA_ROOT", r"D:\new-chat\paradol\abpp")
DATA = r"D:\new-chat\paradol\abpp"
OUT = r"D:\new-chat\paradol\bioinfo\Paper3"

spec = importlib.util.spec_from_file_location("bench", os.path.join(REPO, "79_D_composition_benchmark.py"))
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)
ACINAR, DUCT, MYO, IMM, STR = bench.ACINAR, bench.DUCT, bench.MYO, bench.IMM, bench.STR
read_sm, gpl570, collapse_genes, zscore = bench.read_sm, bench.gpl570, bench.collapse_genes, bench.zscore
H = os.path.join(DATA, "human_data")
D = os.path.join(DATA, "D_pan_gland")
rng = np.random.default_rng(20261224)


def loader(name):
    if name == "lacrimal":
        aff, meta = read_sm(os.path.join(H, "GSE105149", "GSE105149_series_matrix.txt.gz"))
        lm = collapse_genes(aff, gpl570())
        diag = None
        for row in meta["char"]:
            if row[0].lower().startswith("diagnosis"):
                diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
        grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Control", "Case"), index=lm.columns)
        return lm, grp, "Case", "Control", "lacrimal"
    if name == "parotid":
        aff, meta = read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
        lm = collapse_genes(aff, gpl570())
        grp = pd.Series(["Case" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control"
                         for t in meta["title"]], index=lm.columns)
        return lm, grp, "Case", "Control", "parotid"
    aff, meta = read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["Control" if "igg4" in t.lower() else "Case" for t in meta["title"]], index=lm.columns)
    return lm, grp, "Case", "Control", "labial"


def fit_all(X, Y):
    n, k = X.shape
    pinv = np.linalg.pinv(X)
    B = pinv @ Y.T
    R = Y.T - X @ B
    s2 = (R ** 2).sum(axis=0) / (n - k)
    A = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.outer(np.diag(A), s2))
    with np.errstate(divide="ignore", invalid="ignore"):
        t = B / se
    return B, 2 * stats.t.sf(np.abs(t), n - k), R


out = {}
for name in ["lacrimal", "parotid", "labial"]:
    lm, grp, dis, ctl, gland = loader(name)
    sc = pd.DataFrame({k: zscore(lm, g)[0] for k, g in
                       [("acinar", ACINAR[gland]), ("duct", DUCT), ("myoepi", MYO),
                        ("immune", IMM), ("stroma", STR)] if zscore(lm, g)[0] is not None}).loc[lm.columns]
    mask = ((grp == dis) | (grp == ctl)).values
    lm2, sc = lm.loc[:, mask], sc[mask]
    y = (grp[mask] == dis).astype(float).values
    markers = set(ACINAR[gland]) | set(DUCT) | set(MYO) | set(IMM) | set(STR)
    genes = [g for g in lm2.index if g not in markers]
    Y = lm2.loc[genes].values.astype(float)
    ok = np.isfinite(Y).all(1) & (Y.std(1, ddof=1) > 0)
    genes = [g for g, o in zip(genes, ok) if o]
    Y = Y[ok]
    Y = (Y - Y.mean(1, keepdims=True)) / Y.std(1, ddof=1, keepdims=True)

    X1 = np.column_stack([np.ones(len(y))] + [sc[c].values for c in sc.columns])
    X2 = np.column_stack([X1, y])
    B1, _, R = fit_all(X1, Y)
    Yhat = (X1 @ B1).T
    obs_fdr = None
    B2, p2, _ = fit_all(X2, Y)
    k2 = np.isfinite(p2[-1])
    obs_fdr = int((stats.false_discovery_control(np.clip(p2[-1][k2], 1e-300, 1)) < .05).sum())
    obs_share = float((p2[-1][k2] < .05).mean())

    reps = 120
    fdr_n, share_n = [], []
    for r in range(reps):
        V = rng.choice([-1.0, 1.0], size=Y.shape)
        Yn = Yhat + R.T * V
        _, pn, _ = fit_all(X2, Yn)
        kk = np.isfinite(pn[-1])
        fdr_n.append(int((stats.false_discovery_control(np.clip(pn[-1][kk], 1e-300, 1)) < .05).sum()))
        share_n.append(float((pn[-1][kk] < .05).mean()))
    fdr_n, share_n = np.array(fdr_n), np.array(share_n)
    out[name] = dict(n=int(len(y)), genes=len(genes), reps=reps,
                     obs_fdr=obs_fdr, obs_share=obs_share,
                     null_fdr_med=float(np.median(fdr_n)),
                     null_fdr_lo=float(np.percentile(fdr_n, 2.5)),
                     null_fdr_hi=float(np.percentile(fdr_n, 97.5)),
                     null_share_med=float(np.median(share_n)),
                     null_share_lo=float(np.percentile(share_n, 2.5)),
                     null_share_hi=float(np.percentile(share_n, 97.5)),
                     p_fdr=float((1 + (fdr_n >= obs_fdr).sum()) / (reps + 1)),
                     p_share=float((1 + (share_n >= obs_share).sum()) / (reps + 1)))
    pd.DataFrame({"rep": np.arange(reps), "fdr_adj": fdr_n, "share_adj": share_n}).to_csv(
        os.path.join(OUT, f"nullsim_{gland}.csv"), index=False)
    print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out[name].items()})

json.dump(out, open(os.path.join(OUT, "nullsim_v63.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("saved nullsim_v63.json")
