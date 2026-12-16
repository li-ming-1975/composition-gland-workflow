# -*- coding: utf-8 -*-
"""方案D 核心 v2：组成校正基准（用完整模型 group 系数的 t 检验）"""
import gzip, os, json
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
H = os.path.join(ROOT, "human_data")
C = os.path.join(ROOT, "C_human_bulk")

ACINAR = {
    "parotid": ["PRB1", "PRB2", "PRB4", "AMY1A", "AMY1B", "AMY2A", "LTF", "ZG16B",
                "MUC7", "BPIFA2", "DCD", "PIP", "STATH", "HTN1", "HTN3", "ODAM"],
    "labial": ["PRB1", "PRB2", "PRB4", "AMY1A", "LTF", "ZG16B", "MUC7", "BPIFA2", "DCD", "PIP"],
    "lacrimal": ["LCN1", "LACRT", "SCGB1D1", "SCGB2A1", "HTN1", "CST4", "CST1",
                 "PRR4", "PRB4", "ZG16B", "DCD", "LCN2", "LTF"],
    "conjunctiva": ["MUC5AC", "TFF1", "TFF3", "KRT13", "KRT4", "SPDEF", "AGR2", "ITM2A"],
}
DUCT = ["KRT7", "KRT19", "KRT8", "KRT18", "SLPI", "SMR3B", "PIGR", "DMBT1", "SCGB3A1", "CLU"]
MYO = ["ACTA2", "MYH11", "TAGLN", "KRT5", "KRT14", "TP63", "CNN1", "DES"]
IMM = ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "CD19", "CD14", "C1QA",
       "C1QB", "IGKC", "CD52", "LCP1", "CORO1A", "IL7R", "TYROBP"]
STR = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FBLN1", "COL6A1"]

PANEL25 = ["C1QBP", "CD14", "CSTB", "LGALS1", "OTULIN", "PARP2", "CAB39", "CDK18", "MTOR",
           "PIK3R1", "ATP6AP1", "TPX2", "MT-ND5", "ARL8A", "STX18", "VPS18", "VPS25",
           "TMEM206", "CUL4A", "DPY30", "PEAK1", "PPFIBP2", "TTC1", "UBXN6", "DAP1"]


def read_sm(path):
    meta, started, rows = {}, False, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            elif ln.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1"):
                meta.setdefault("char", []).append([x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]])
            elif ln.startswith("!series_matrix_table_begin"):
                started = True
                f.readline(); continue
            elif ln.startswith("!series_matrix_table_end"):
                break
            elif started:
                rows.append(ln.rstrip("\n").split("\t"))
    df = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows],
                      columns=meta["gsm"], dtype=float)
    return df, meta


def gpl570():
    rows, header = [], None
    with gzip.open(os.path.join(C, "GPL570.annot.gz"), "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("^"):
                continue
            if ln.startswith("!platform_table_begin"):
                header = f.readline().rstrip("\n").split("\t"); continue
            if ln.startswith("!platform_table_end"):
                break
            if header:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 3:
                    rows.append((p[0], p[2]))
    return pd.DataFrame(rows, columns=["ID", "Symbol"]).drop_duplicates("ID").set_index("ID")["Symbol"]


def to_log(df):
    return np.log2(df + 1) if df.max().max() > 50 else df


def collapse_genes(df, sym):
    a = df.copy()
    a["Symbol"] = sym.reindex(df.index).values
    a = a[a["Symbol"].notna() & (a["Symbol"] != "")]
    return to_log(a.groupby("Symbol").mean())


def zscore(logmat, genes):
    av = [g for g in genes if g in logmat.index]
    if len(av) < 2:
        return None, av
    s = logmat.loc[av]
    z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), av


def fit_t(X, y, j):
    """OSL，返回第 j 个系数的 t 与 p"""
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    s2 = float(resid @ resid) / (n - k)
    se = np.sqrt(np.diag(XtX_inv) * s2)
    if se[j] <= 0:
        return beta[j], np.nan, 1.0
    t = beta[j] / se[j]
    return beta[j], t, float(2 * stats.t.sf(abs(t), n - k))


def analyse(name, logmat, group, dis, ctl, gland):
    comp = {}
    for k, genes in [("acinar", ACINAR[gland]), ("duct", DUCT), ("myoepi", MYO),
                     ("immune", IMM), ("stroma", STR)]:
        s, av = zscore(logmat, genes)
        if s is not None:
            comp[k] = s
    Cm = pd.DataFrame(comp).loc[logmat.columns]
    mask = ((group == dis) | (group == ctl)).values
    Cm = Cm[mask]
    lm = logmat.loc[:, mask]
    ybin = (group[mask] == dis).astype(float).values

    cols = [c for c in ["acinar", "duct", "myoepi", "immune", "stroma"] if c in Cm.columns]
    X1 = np.column_stack([np.ones(len(Cm))] + [Cm[c].values for c in cols])
    X2 = np.column_stack([X1, ybin])
    Xg = np.column_stack([np.ones(len(Cm)), ybin])

    rows = []
    for g in lm.index:
        v = lm.loc[g].values.astype(float)
        if np.isnan(v).any() or v.std(ddof=1) == 0:
            continue
        v = (v - v.mean()) / v.std(ddof=1)
        b_raw, t_raw, p_raw = fit_t(Xg, v, 1)
        b_adj, t_adj, p_adj = fit_t(X2, v, X2.shape[1] - 1)
        # 组成解释度
        sse0 = float(((v - X1 @ np.linalg.lstsq(X1, v, rcond=None)[0]) ** 2).sum())
        sst = float(((v - v.mean()) ** 2).sum())
        if sst <= 1e-12:
            continue
        r2 = 1 - sse0 / sst
        # 保护：R²>0.8 的基因本质是“组成标记”，残差方差趋零，校正检验不可解释
        if r2 > 0.8:
            b_adj, p_adj = np.nan, np.nan
        rows.append((g, b_raw, p_raw, r2, b_adj, p_adj))
    T = pd.DataFrame(rows, columns=["gene", "d_raw", "p_raw", "r2_comp", "d_adj", "p_adj"]).set_index("gene")
    T["fdr_raw"] = stats.false_discovery_control(T["p_raw"].clip(1e-300, 1).values)
    ok = T["p_adj"].notna()
    T.loc[ok, "fdr_adj"] = stats.false_discovery_control(T.loc[ok, "p_adj"].clip(1e-300, 1).values)
    T = T.sort_values("p_raw")
    T.to_csv(os.path.join(D, f"D_bench_{name}.csv"))

    n5r = int((T.p_raw < .05).sum())
    n5a = int((T.loc[ok, "p_adj"] < .05).sum())
    nfr = int((T.fdr_raw < .05).sum())
    nfa = int((T.loc[ok, "fdr_adj"] < .05).sum())
    n_excl = int((~ok).sum())
    fold_shrink = None
    sig = T[(T.p_raw < .05) & ok]
    if len(sig) > 10:
        fold_shrink = float((sig.d_raw.abs() / (sig.d_adj.abs() + 1e-6)).median())
    survive = {}
    for N in (100, 500, 1000):
        top = T.head(N)
        tt = top[top.p_adj.notna()]
        survive[N] = float((tt.p_adj < .05).mean()) if len(tt) else np.nan
    rho_r2_d = float(stats.spearmanr(T.r2_comp, T.d_raw.abs()).correlation)
    s = dict(dataset=name, n=int(mask.sum()), n_genes=int(len(T)), n_excluded_r2=n_excl,
             median_r2=float(T.r2_comp.median()),
             n_p05_raw=n5r, n_p05_adj=n5a,
             n_fdr_raw=nfr, n_fdr_adj=nfa,
             top100_survive=survive[100], top500_survive=survive[500],
             median_shrink=fold_shrink,
             rho_r2_vs_absd=rho_r2_d,
             rho_absd=float(stats.spearmanr(T.d_raw.abs(), T.d_adj.abs(), nan_policy="omit").correlation))
    print(f"\n[{name}] n={mask.sum()} genes={len(T)} (剔除 R²>0.8: {n_excl}) 组成中位R²={s['median_r2']:.2f}")
    print(f"   p<0.05: {n5r} → {n5a} | FDR<0.05: {nfr} → {nfa} | 效应量收缩中位倍数="
          f"{fold_shrink if fold_shrink is None else round(fold_shrink,2)}")
    print(f"   top100 校正后仍显著: {survive[100]:.0%} | top500: {survive[500]:.0%} | "
          f"R² 与 |d_raw| 秩相关 {rho_r2_d:+.2f}")
    return T, s


if __name__ == "__main__":
    out = {}
    aff, meta = read_sm(os.path.join(H, "GSE105149", "GSE105149_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    diag = None
    for row in meta["char"]:
        if row[0].lower().startswith("diagnosis"):
            diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
    grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"), index=lm.columns)
    T, s = analyse("lacrimal_GSE105149", lm, grp, "Inflamed", "Normal", "lacrimal"); out["lacrimal"] = s
    T.to_pickle(os.path.join(D, "T_lacrimal.pkl"))

    aff, meta = read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control"
                     for t in meta["title"]], index=lm.columns)
    T, s = analyse("parotid_GSE40611", lm, grp, "pSS", "Control", "parotid"); out["parotid"] = s
    T.to_pickle(os.path.join(D, "T_parotid.pkl"))

    aff, meta = read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    lm = collapse_genes(aff, gpl570())
    grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]], index=lm.columns)
    T, s = analyse("labial_GSE40568", lm, grp, "IgG4", "SS", "labial"); out["labial"] = s
    T.to_pickle(os.path.join(D, "T_labial.pkl"))

    aff, meta = read_sm(os.path.join(H, "GSE311496_series_matrix.txt.gz"))
    lm = to_log(aff)
    diag = None
    for row in meta["char"]:
        if row[0].lower().startswith("diagnosis"):
            diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
    grp = pd.Series(np.where(diag.str.contains("Control", case=False), "Control", "DED"), index=lm.columns)
    T, s = analyse("conjunctiva_GSE311496", lm, grp, "DED", "Control", "conjunctiva"); out["conjunctiva"] = s
    T.to_pickle(os.path.join(D, "T_conjunctiva.pkl"))

    pd.DataFrame(out).T.to_csv(os.path.join(D, "D_benchmark_summary.csv"))
    print("\n=== summary ===")
    print(pd.DataFrame(out).T.round(3).to_string())
