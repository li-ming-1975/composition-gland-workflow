# -*- coding: utf-8 -*-
"""两个独立队列的置换零分布，检验集与主模型完全一致（取 T_GSE*.csv 中被检验的基因）。"""
import os, gzip, importlib.util, json
import numpy as np, pandas as pd
from scipy import stats
HERE = r"D:\new-chat\paradol\repo\composition-gland-workflow\code"
spec = importlib.util.spec_from_file_location("bench", os.path.join(HERE, "79_D_composition_benchmark.py"))
bench = importlib.util.module_from_spec(spec); spec.loader.exec_module(bench)
ROOT = r"D:\new-chat\paradol\abpp"; OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
REP = os.path.join(ROOT, "D_pan_gland", "replication")


def scores(logmat):
    comps = {}
    for k, genes in [("acinar", bench.ACINAR["labial"]), ("duct", bench.DUCT), ("myoepi", bench.MYO),
                     ("immune", bench.IMM), ("stroma", bench.STR)]:
        s, _ = bench.zscore(logmat, genes)
        comps[k] = s
    C = pd.DataFrame(comps)
    return np.column_stack([np.ones(len(C)), C.values])


def calib(logmat, y, tfile, label, nperm=200, seed=20261224):
    T = pd.read_csv(os.path.join(OUT, tfile)).set_index("gene")
    tested = T.index[T.p_adj.notna()]
    genes = [g for g in tested if g in logmat.index]
    V = logmat.loc[genes].values.astype(float)
    ok = np.isfinite(V).all(1) & (V.std(1, ddof=1) > 0)
    genes = list(np.array(genes)[ok]); V = V[ok]
    Y = ((V - V.mean(1, keepdims=True)) / V.std(1, ddof=1, keepdims=True)).T
    X0 = scores(logmat)
    n = X0.shape[0]
    df = n - (X0.shape[1] + 1)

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
    rng = np.random.default_rng(seed)
    sims = np.array([draw(rng.permutation(y)) for _ in range(nperm)])
    s = sims[:, 0]; f = sims[:, 1].astype(int)
    return dict(label=label, n_tested=int(len(genes)), n_perm=nperm, seed=seed,
                observed_nominal_pct=obs_nom, observed_fdr=obs_fdr,
                null_nominal_median=float(np.median(s)), null_nominal_p95=float(np.percentile(s, 95)),
                null_nominal_max=float(s.max()),
                null_fdr_median=float(np.median(f)), null_fdr_p95=float(np.percentile(f, 95)),
                null_fdr_max=int(f.max()),
                emp_p_nominal=float((1 + (s >= obs_nom).sum()) / (nperm + 1)),
                emp_p_fdr=float((1 + (f >= obs_fdr).sum()) / (nperm + 1)))


out = {}
aff, meta = bench.read_sm(os.path.join(REP, "GSE23117_series_matrix.txt.gz"))
lm = bench.collapse_genes(aff, bench.gpl570())
ds = [r for r in meta["char"] if r[0].lower().startswith("disease status")][0]
ds = pd.Series([v.split(":", 1)[1].strip() for v in ds], index=lm.columns)
keep = ((ds == "non-SS control") | (ds.str.contains("SS") & ~ds.str.contains("non-SS") & ~ds.str.contains("control gland")))
y = (~(ds[keep] == "non-SS control")).astype(float).values
out["GSE23117"] = calib(lm.loc[:, keep.values], y, "T_GSE23117_v6.csv", "GSE23117")
print("A", json.dumps(out["GSE23117"], ensure_ascii=False))

df, meta = bench.read_sm(os.path.join(REP, "GSE127952_series_matrix.txt.gz"))
rows, header = [], None
with gzip.open(os.path.join(REP, "GPL20995_family.soft.gz"), "rt", encoding="utf-8", errors="replace") as f:
    flag = False
    for ln in f:
        if ln.startswith("!platform_table_begin"):
            header = f.readline().rstrip("\n").split("\t"); flag = True; continue
        if ln.startswith("!platform_table_end"):
            break
        if flag:
            v = ln.rstrip("\n").split("\t")
            if len(v) == len(header):
                rows.append(v)
sym = pd.DataFrame(rows, columns=header).set_index("ID")["GENE_NAME"].astype(str).str.strip()
sym = sym.where(~sym.isin(["", "nan", "---"]))
lmb = bench.collapse_genes(df, sym)
grp = pd.Series(["pSS" if t.lower().startswith("pss") else "HV" for t in meta["title"]], index=lmb.columns)
y2 = (grp == "pSS").astype(float).values
out["GSE127952"] = calib(lmb, y2, "T_GSE127952_v6.csv", "GSE127952")
print("B", json.dumps(out["GSE127952"], ensure_ascii=False))

json.dump(out, open(os.path.join(OUT, "replication_calibration_v6.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("saved")
