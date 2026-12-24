# -*- coding: utf-8 -*-
"""v6.3 新增：正对照模拟（spike-in）、中介分析、阈值扫描、最小可检测效应。"""
import os, json, gzip
import numpy as np
import pandas as pd
from scipy import stats

REPO = r"D:\new-chat\paradol\repo\composition-gland-workflow\code"
os.environ.setdefault("DATA_ROOT", r"D:\new-chat\paradol\abpp")
DATA = r"D:\new-chat\paradol\abpp"
OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
import sys
sys.path.insert(0, REPO)
import importlib.util

spec = importlib.util.spec_from_file_location("bench", os.path.join(REPO, "79_D_composition_benchmark.py"))
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)

ACINAR, DUCT, MYO, IMM, STR = bench.ACINAR, bench.DUCT, bench.MYO, bench.IMM, bench.STR
read_sm, gpl570, collapse_genes, zscore = bench.read_sm, bench.gpl570, bench.collapse_genes, bench.zscore
H = os.path.join(DATA, "human_data")
D = os.path.join(DATA, "D_pan_gland")

rng = np.random.default_rng(20261224)


def load_lacrimal():
    aff, meta = read_sm(os.path.join(H, "GSE105149", "GSE105149_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    diag = None
    for row in meta["char"]:
        if row[0].lower().startswith("diagnosis"):
            diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
    grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"), index=lm.columns)
    return lm, grp, "Inflamed", "Normal", "lacrimal"


def load_parotid():
    aff, meta = read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control"
                     for t in meta["title"]], index=lm.columns)
    return lm, grp, "pSS", "Control", "parotid"


def load_labial():
    aff, meta = read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]], index=lm.columns)
    return lm, grp, "SS", "IgG4", "labial"


def scores_of(lm, gland):
    cols = {}
    for k, genes in [("acinar", ACINAR[gland]), ("duct", DUCT), ("myoepi", MYO), ("immune", IMM), ("stroma", STR)]:
        s, av = zscore(lm, genes)
        if s is not None:
            cols[k] = s
    return pd.DataFrame(cols).loc[lm.columns]


def design(scores, y):
    cols = list(scores.columns)
    X1 = np.column_stack([np.ones(len(scores))] + [scores[c].values for c in cols])
    X2 = np.column_stack([X1, y])
    Xg = np.column_stack([np.ones(len(scores)), y])
    keep = [i for i in range(X2.shape[1]) if np.isfinite(X2[:, i]).all()]
    return X1, X2, Xg


def fit_all(X, Y):
    """Y: genes x samples -> beta (k x genes), p for each coef"""
    n, k = X.shape
    pinv = np.linalg.pinv(X)
    B = pinv @ Y.T
    R = Y.T - X @ B
    s2 = (R ** 2).sum(axis=0) / (n - k)
    A = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.outer(np.diag(A), s2))
    with np.errstate(divide="ignore", invalid="ignore"):
        t = B / se
    p = 2 * stats.t.sf(np.abs(t), n - k)
    return B, p, t


def run(dataset):
    lm, grp, dis, ctl, gland = dataset()
    sc = scores_of(lm, gland)
    mask = ((grp == dis) | (grp == ctl)).values
    lm = lm.loc[:, mask]
    sc = sc[mask]
    y = (grp[mask] == dis).astype(float).values
    X1, X2, Xg = design(sc, y)

    # 标记基因剔除
    markers = set()
    for s in [ACINAR[gland], DUCT, MYO, IMM, STR]:
        markers |= set(s)
    genes = [g for g in lm.index if g not in markers]
    Y = lm.loc[genes].values.astype(float)
    ok = np.isfinite(Y).all(axis=1) & (Y.std(axis=1, ddof=1) > 0)
    genes = [g for g, o in zip(genes, ok) if o]
    Y = Y[ok]
    Y = (Y - Y.mean(axis=1, keepdims=True)) / Y.std(axis=1, ddof=1, keepdims=True)

    Bg, pg, _ = fit_all(Xg, Y)
    B2, p2, _ = fit_all(X2, Y)
    keep_g = np.isfinite(pg[1])
    keep_2 = np.isfinite(p2[-1])
    fdr_g = np.full(len(genes), np.nan)
    fdr_g[keep_g] = stats.false_discovery_control(np.clip(pg[1][keep_g], 1e-300, 1))
    fdr_2 = np.full(len(genes), np.nan)
    fdr_2[keep_2] = stats.false_discovery_control(np.clip(p2[-1][keep_2], 1e-300, 1))
    obs = {
        "n": int(len(y)), "genes": len(genes),
        "fdr_raw": int(np.nansum(fdr_g < .05)), "fdr_adj": int(np.nansum(fdr_2 < .05)),
        "nom_raw": int(np.nansum(pg[1] < .05)), "nom_adj": int(np.nansum(p2[-1] < .05)),
        "share_raw": float(np.nanmean(pg[1] < .05)), "share_adj": float(np.nanmean(p2[-1] < .05)),
    }

    # ---------------- 正对照模拟 ----------------
    # 病例样本加一个已知的标准化直接效应 delta，组成差异保持原样
    ncase = int(y.sum())
    case_idx = np.where(y == 1)[0]
    neff = 200
    grid = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    reps = 40
    sim = []
    for delta in grid:
        rows = []
        for r in range(reps):
            eff = rng.choice(len(genes), neff, replace=False)
            Ys = Y.copy()
            Ys[np.ix_(eff, case_idx)] += delta
            B2s, p2s, _ = fit_all(X2, Ys)
            fdr = stats.false_discovery_control(np.clip(p2s[-1], 1e-300, 1))
            sig = fdr < .05
            hit = np.zeros(len(genes), bool)
            hit[eff] = True
            rows.append(dict(delta=delta, rep=r,
                             fdr_adj=int(sig.sum()),
                             share_adj=float((p2s[-1] < .05).mean()),
                             power=float((sig & hit).sum() / neff),
                             fdp=float((sig & ~hit).sum() / max(sig.sum(), 1)),
                             d_adj_med=float(np.median(B2s[-1][eff])),
                             d_adj_true=float(np.median(B2s[-1][hit]))))
        df = pd.DataFrame(rows)
        sim.append(dict(delta=delta,
                        fdr_adj_med=float(df.fdr_adj.median()),
                        fdr_adj_lo=float(df.fdr_adj.quantile(.025)),
                        fdr_adj_hi=float(df.fdr_adj.quantile(.975)),
                        share_med=float(df.share_adj.median()),
                        power_med=float(df.power.median()),
                        fdp_med=float(df.fdp.median()),
                        d_bias=float((df.d_adj_true - df.delta).median())))
        print(f"  sim n={len(y)} delta={delta:.1f} FDR_adj={df.fdr_adj.median():.0f} "
              f"power={df.power.median():.2f} FDP={df.fdp.median():.2f} bias={sim[-1]['d_bias']:+.2f}")

    # ---------------- 中介分析 ----------------
    # 复合中介：五评分的“疾病轴”投影（组间均值差方向），即随疾病移动的组成合成量
    Z = ((sc - sc.mean()) / sc.std()).values
    w = Z[y == 1].mean(0) - Z[y == 0].mean(0)
    M = Z @ w
    M = (M - M.mean()) / M.std()

    def med_stats(Ym, yv, Mv):
        # a: M ~ group ; b: gene ~ M + group ; c: gene ~ group
        Xa = np.column_stack([np.ones(len(yv)), yv])
        a = np.linalg.pinv(Xa) @ Mv
        a1 = a[1]
        Xb = np.column_stack([np.ones(len(yv)), Mv, yv])
        Bb = np.linalg.pinv(Xb) @ Ym.T
        b1 = Bb[1]
        Xc = np.column_stack([np.ones(len(yv)), yv])
        Bc = np.linalg.pinv(Xc) @ Ym.T
        c1 = Bc[1]
        with np.errstate(divide="ignore", invalid="ignore"):
            prop = (a1 * b1) / c1
        return prop, a1 * b1, c1

    prop, nie, tot = med_stats(Y, y, M)
    sel = pg[1] < .05
    med = pd.DataFrame({"gene": genes, "prop_mediated": prop, "nie": nie, "total": tot,
                        "p_raw": pg[1], "fdr_raw": fdr_g, "p_adj": p2[-1], "fdr_adj": fdr_2})
    med.to_csv(os.path.join(OUT, f"mediation_{gland}.csv"), index=False)

    # bootstrap 置信区间（对 FDR 原始显著基因，至多 400 个）
    tgt = np.where(sel)[0]
    if len(tgt) > 400:
        tgt = rng.choice(tgt, 400, replace=False)
    B = 400
    boots = np.zeros((B, len(tgt)))
    n = len(y)
    for bi in range(B):
        idx = rng.integers(0, n, n)
        yv, Mv, Yv = y[idx], M[idx], Y[tgt][:, idx]
        if yv.std() == 0:
            boots[bi] = np.nan
            continue
        pr, _, _ = med_stats(Yv, yv, Mv)
        boots[bi] = pr
    lo = np.nanpercentile(boots, 2.5, axis=0)
    hi = np.nanpercentile(boots, 97.5, axis=0)
    medb = pd.DataFrame({"gene": [genes[i] for i in tgt], "prop": prop[tgt], "lo": lo, "hi": hi})
    medb.to_csv(os.path.join(OUT, f"mediation_boot_{gland}.csv"), index=False)
    med_summary = dict(
        n_boot=int(B),
        median_prop=float(np.nanmedian(prop[sel])) if sel.any() else None,
        iqr_prop=[float(np.nanpercentile(prop[sel], 25)), float(np.nanpercentile(prop[sel], 75))] if sel.any() else None,
        frac_prop_gt_half=float(np.nanmean(np.nan_to_num(prop[sel], nan=0) > .5)) if sel.any() else None,
        frac_ci_excludes_zero=float(np.mean((lo > 0) | (hi < 0))) if len(tgt) else None,
        n_boot_genes=int(len(tgt)),
    )
    print(f"  中介: 中位比例 {med_summary['median_prop']}  IQR {med_summary['iqr_prop']}  "
          f"CI 不含 0 的比例 {med_summary['frac_ci_excludes_zero']}")

    # ---------------- 阈值扫描 ----------------
    sweep = []
    for thr in [0.05, 0.01, 0.001]:
        sweep.append(dict(thr=thr,
                          nom_raw=int((pg[1] < thr).sum()), nom_adj=int((p2[-1] < thr).sum()),
                          fdr_raw=int((fdr_g < thr).sum()), fdr_adj=int((fdr_2 < thr).sum())))
    return dict(gland=gland, obs=obs, sim=sim, mediation=med_summary, sweep=sweep)


res = {}
for name, loader in [("lacrimal", load_lacrimal), ("parotid", load_parotid), ("labial", load_labial)]:
    print(f"[{name}]")
    res[name] = run(loader)

# 最小可检测效应
mde = {}
for name, n1, n0 in [("GSE23117", 10, 4), ("GSE127952", 8, 6), ("GSE154926", 43, 7),
                     ("GSE40611", 31, 18), ("GSE105149", 21, 7), ("GSE40568", 8, 5)]:
    z = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
    mde[name] = dict(n1=n1, n0=n0, d_80=float(z * np.sqrt(1 / n1 + 1 / n0)))

json.dump(dict(datasets=res, mde=mde), open(os.path.join(OUT, "revision_stats_v63.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("saved revision_stats_v63.json")
print(json.dumps(mde, ensure_ascii=False))
