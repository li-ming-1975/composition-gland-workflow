# -*- coding: utf-8 -*-
"""Specificity check: does the marker-set model add anything beyond a global
expression axis (PC1) and beyond size-matched random marker sets?"""
import os, numpy as np, pandas as pd
import importlib.util
spec = importlib.util.spec_from_file_location("nul", r"D:\new-chat\paradol\repo\composition-gland-workflow\code\99_D_null_calibration.py")
nul = importlib.util.module_from_spec(spec); spec.loader.exec_module(nul)

def r2(Y, Xcols):
    X1 = np.column_stack([np.ones(len(Y))] + [np.asarray(x).ravel() for x in Xcols])
    beta, *_ = np.linalg.lstsq(X1, Y, rcond=None)
    res = Y - X1 @ beta
    ssr = (res**2).sum(0); sst = ((Y - Y.mean(0))**2).sum(0)
    return 1 - ssr/sst

def one(name, path, acinar, rng, n_perm=200):
    df = nul.read_sm(path); sym = nul.gpl570() if df.shape[0] > 5000 else None
    mat = nul.collapse(df, sym)
    Y = mat.values.T.astype(float)
    keep = np.isfinite(Y).all(0) & (Y.std(0) > 0)
    Y = Y[:, keep]; genes = np.array(mat.index)[keep]
    Z = (Y - Y.mean(0)) / Y.std(0)
    u, s, vt = np.linalg.svd(Z, full_matrices=False)
    pc1 = u[:, 0] * s[0]
    sets = [acinar, nul.DUCT, nul.MYO, nul.IMM, nul.STR]
    sc = [nul.zscore(mat, x) for x in sets]
    sc = [x for x in sc if x is not None]
    if len(sc) < 5:
        return dict(dataset=name, medR2_PC1=None, medR2_5scores_only=None, medR2_PC1_plus_scores=None,
                    delta_observed=None, delta_random_median=None, delta_random_p95=None)
    r2_pc1 = float(np.nanmedian(r2(Y, [pc1])))
    r2_full = float(np.nanmedian(r2(Y, [pc1] + sc)))
    r2_only = float(np.nanmedian(r2(Y, sc)))
    used = set(g for x in sets for g in x); pool = np.array([g for g in genes if g not in used])
    sizes = [len(x) for x in sets]; inc = []
    for _ in range(n_perm):
        rs = [nul.zscore(mat, list(rng.choice(pool, size=k, replace=False))) for k in sizes]
        base = r2(Y, [pc1]); fullr = r2(Y, [pc1] + rs)
        inc.append(float(np.nanmedian(fullr - base)))
    inc = np.array(inc)
    return dict(dataset=name, medR2_PC1=round(r2_pc1,4), medR2_5scores_only=round(r2_only,4),
                medR2_PC1_plus_scores=round(r2_full,4),
                delta_observed=round(r2_full - r2_pc1,4),
                delta_random_median=round(float(np.median(inc)),4),
                delta_random_p95=round(float(np.percentile(inc,95)),4))

if __name__ == "__main__":
    rng = np.random.default_rng(7); rows=[]
    for nm, path, ac in [
        ("Lacrimal GSE105149", os.path.join(nul.C,"GSE105149_series_matrix.txt.gz"), nul.ACINAR["lacrimal"]),
        ("Parotid GSE40611", os.path.join(nul.D,"GSE40611_series_matrix.txt.gz"), nul.ACINAR["parotid"]),
        ("Labial GSE40568", os.path.join(nul.D,"GSE40568_series_matrix.txt.gz"), nul.ACINAR["labial"]),
        ("Conjunctiva GSE311496", os.path.join(nul.H,"GSE311496_series_matrix.txt.gz"), nul.ACINAR["conjunctiva"])]:
        rows.append(one(nm, path, ac, rng)); print(rows[-1])
    out = pd.DataFrame(rows); out.to_csv(r"D:\new-chat\paradol\bioinfo\Paper3\specificity_partial_r2.csv", index=False)
    print(out.to_string(index=False))


