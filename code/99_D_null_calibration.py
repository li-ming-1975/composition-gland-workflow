# -*- coding: utf-8 -*-
"""Null calibration for the composition R2 benchmark.
For each dataset: recompute the five compartment scores, the per-gene R2 of the
five-score model, then repeat the whole procedure with randomly drawn marker sets
of identical size (500 draws) to obtain the null distribution of the median R2.
Writes ../../new-chat/paradol/bioinfo/Paper3/permutation_null.csv
"""
import gzip, os, json
import numpy as np, pandas as pd

ROOT = r"D:\new-chat\paradol\abpp"
D = os.path.join(ROOT, "D_pan_gland")
H = os.path.join(ROOT, "human_data")
C = os.path.join(ROOT, "C_human_bulk")

ACINAR = {
 "parotid": ["PRB1","PRB2","PRB4","AMY1A","AMY1B","AMY2A","LTF","ZG16B","MUC7","BPIFA2","DCD","PIP","STATH","HTN1","HTN3","ODAM"],
 "labial": ["PRB1","PRB2","PRB4","AMY1A","LTF","ZG16B","MUC7","BPIFA2","DCD","PIP"],
 "lacrimal": ["LCN1","LACRT","SCGB1D1","SCGB2A1","HTN1","CST4","CST1","PRR4","PRB4","ZG16B","DCD","LCN2","LTF"],
 "conjunctiva": ["MUC5AC","TFF1","TFF3","KRT13","KRT4","SPDEF","AGR2","ITM2A"],
}
DUCT = ["KRT7","KRT19","KRT8","KRT18","SLPI","SMR3B","PIGR","DMBT1","SCGB3A1","CLU"]
MYO  = ["ACTA2","MYH11","TAGLN","KRT5","KRT14","TP63","CNN1","DES"]
IMM  = ["PTPRC","CD3D","CD3E","CD2","MS4A1","CD79A","CD19","CD14","C1QA","C1QB","IGKC","CD52","LCP1","CORO1A","IL7R","TYROBP"]
STR  = ["COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRB","FBLN1","COL6A1"]

def read_sm(path):
    meta, started, rows = {}, False, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            elif ln.startswith("!series_matrix_table_begin"):
                started = True; f.readline(); continue
            elif ln.startswith("!series_matrix_table_end"):
                break
            elif started:
                rows.append(ln.rstrip("\n").split("\t"))
    df = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows],
                      columns=meta["gsm"], dtype=float)
    return df

def gpl570():
    rows, header = [], None
    with gzip.open(os.path.join(C, "GPL570.annot.gz"), "rt", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith("^"): continue
            if ln.startswith("!platform_table_begin"):
                header = f.readline().rstrip("\n").split("\t"); continue
            if ln.startswith("!platform_table_end"): break
            if header:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 3: rows.append((p[0], p[2]))
    return pd.DataFrame(rows, columns=["ID","Symbol"]).drop_duplicates("ID").set_index("ID")["Symbol"]

def collapse(df, sym=None):
    a = df.copy()
    if sym is not None:
        a["Symbol"] = sym.reindex(df.index).values
        a = a[a["Symbol"].notna() & (a["Symbol"] != "")]
        a = a.groupby("Symbol").mean()
    if a.max().max() > 50: a = np.log2(a + 1)
    return a

def zscore(mat, genes):
    av = [g for g in genes if g in mat.index]
    if len(av) < 3: return None
    s = mat.loc[av]
    z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0).values

def r2_all(Y, X):
    X1 = np.column_stack([np.ones(len(Y))] + list(X))
    beta, *_ = np.linalg.lstsq(X1, Y, rcond=None)
    res = Y - X1 @ beta
    ssr = (res ** 2).sum(0); sst = ((Y - Y.mean(0)) ** 2).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        r2 = 1 - ssr / sst
    return r2

def run(name, path, acinar, rng, n_perm=500):
    df = read_sm(path)
    sym = gpl570() if df.shape[0] > 5000 else None
    mat = collapse(df, sym)
    Y = mat.values.T.astype(float)
    keep = np.isfinite(Y).all(0) & (Y.std(0) > 0)
    Y = Y[:, keep]; genes = np.array(mat.index)[keep]
    sets = [acinar, DUCT, MYO, IMM, STR]
    obs_scores = [zscore(mat, s) for s in sets]
    ok = [s for s in obs_scores if s is not None]
    obs_r2 = r2_all(Y, ok)
    obs_med = float(np.nanmedian(obs_r2))
    used = set(g for s in sets for g in s)
    pool = np.array([g for g in genes if g not in used])
    sizes = [len(s) for s in sets]
    null = []
    for _ in range(n_perm):
        sc = []
        for k in sizes:
            pick = rng.choice(pool, size=k, replace=False)
            sc.append(zscore(mat, list(pick)))
        null.append(float(np.nanmedian(r2_all(Y, sc))))
    null = np.array(null)
    p = (1 + (null >= obs_med).sum()) / (1 + n_perm)
    return dict(dataset=name, genes=int(len(genes)), obs_median_r2=round(obs_med, 4),
                null_median=round(float(np.median(null)), 4),
                null_p95=round(float(np.percentile(null, 95)), 4),
                null_max=round(float(null.max()), 4),
                percentile=round(float((null < obs_med).mean() * 100), 1),
                emp_p=p, n_perm=n_perm)

if __name__ == "__main__":
    rng = np.random.default_rng(20261224)
    rows = []
    rows.append(run("Lacrimal GSE105149", os.path.join(C, "GSE105149_series_matrix.txt.gz"), ACINAR["lacrimal"], rng))
    print(rows[-1])
    rows.append(run("Parotid GSE40611", os.path.join(D, "GSE40611_series_matrix.txt.gz"), ACINAR["parotid"], rng))
    print(rows[-1])
    rows.append(run("Labial GSE40568", os.path.join(D, "GSE40568_series_matrix.txt.gz"), ACINAR["labial"], rng))
    print(rows[-1])
    rows.append(run("Conjunctiva GSE311496", os.path.join(H, "GSE311496_series_matrix.txt.gz"), ACINAR["conjunctiva"], rng))
    print(rows[-1])
    out = pd.DataFrame(rows)
    out.to_csv(r"D:\new-chat\paradol\bioinfo\Paper3\permutation_null.csv", index=False)
    print(out.to_string(index=False))
