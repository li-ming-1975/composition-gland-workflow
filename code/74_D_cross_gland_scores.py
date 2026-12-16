# -*- coding: utf-8 -*-
"""方案D 第一步：跨腺体分泌上皮分区评分（泪腺/腮腺/唇腺/颌下腺）"""
import gzip, os, re
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
C = os.path.join(ROOT, "C_human_bulk")

MARK = {
    "acinar": ["PRB1", "PRB2", "PRB4", "AMY1A", "AMY1B", "AMY2A", "LTF", "LCN2", "ZG16B",
               "STATH", "HTN1", "HTN3", "MUC7", "BPIFA2", "DCD", "PIP",
               "LCN1", "LACRT", "CST4", "CST1", "SCGB2A1", "ODAM"],
    "duct": ["KRT7", "KRT19", "KRT8", "KRT18", "SLPI", "SMR3B", "PIGR", "DMBT1",
             "SCGB3A1", "CLU", "CFTR", "KRT15"],
    "myoepi": ["ACTA2", "MYH11", "TAGLN", "KRT5", "KRT14", "TP63", "CNN1", "DES"],
    "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "CD19", "CD14",
               "C1QA", "C1QB", "IGKC", "CD52", "LCP1", "CORO1A", "IL7R", "TYROBP"],
    "stroma": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FBLN1", "COL6A1"],
    "endo": ["PECAM1", "VWF", "CDH5", "EGFL7"],
}


def load_gpl570():
    p = os.path.join(C, "GPL570.annot.gz")
    rows = []
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        header = None
        for ln in f:
            if ln.startswith("^"):
                continue
            if ln.startswith("!platform_table_begin"):
                header = f.readline().rstrip("\n").split("\t")
                continue
            if ln.startswith("!platform_table_end"):
                break
            if header:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) >= 3:
                    rows.append((parts[0], parts[2]))   # ID, Gene symbol
    return pd.DataFrame(rows, columns=["ID", "Symbol"])


def read_series_matrix(path):
    meta, started = {}, False
    rows = []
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
                f.readline()
                continue
            elif ln.startswith("!series_matrix_table_end"):
                break
            elif started:
                rows.append(ln.rstrip("\n").split("\t"))
    df = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip('"') for r in rows],
                      columns=meta["gsm"], dtype=float)
    return df, meta


def zscore_scores(logmat, genes):
    """每基因 z 标准化后按分区取均值"""
    avail = [g for g in genes if g in logmat.index]
    if len(avail) < 3:
        return None, avail
    sub = logmat.loc[avail]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), avail


def run_block(name, logmat, groups):
    out = {}
    for k, genes in MARK.items():
        sc, avail = zscore_scores(logmat, genes)
        if sc is None:
            continue
        out[k] = sc
        out[k + "_n"] = len(avail)
    S = pd.DataFrame(out)
    S["group"] = groups.reindex(S.index)
    return S


if __name__ == "__main__":
    res = {}

    # ---- GSE173808: 颌下腺/唇腺 RNA-seq, pSS vs control ----
    p = os.path.join(D, "GSE173808_gene_counts.csv.gz")
    counts = pd.read_csv(p, compression="gzip", low_memory=False)
    counts = counts.iloc[1:].copy()          # 第一行是 Id 行
    counts.columns = ["Gene", "LocusLink", "Symbol"] + list(counts.columns[3:])
    counts = counts[counts["Symbol"].notna() & (counts["Symbol"] != "")]
    mat = counts.drop(columns=["Gene", "LocusLink"]).set_index("Symbol")
    mat = mat.apply(pd.to_numeric, errors="coerce").fillna(0)
    mat = mat.groupby(level=0).sum()
    cpm = mat / mat.sum(axis=0) * 1e6
    logm = np.log2(cpm + 1)
    grp = pd.Series(["pSS"] * logm.shape[1], index=logm.columns)   # GSE173808 全为 pSS，无对照
    print("GSE173808:", logm.shape, grp.value_counts().to_dict(), "| prefix sample:", list(logm.columns)[:2])
    S = run_block("GSE173808", logm, grp)
    # 连续变量：腮腺 focus score、%CD45
    _, meta173 = read_series_matrix(os.path.join(D, "GSE173808_series_matrix.txt.gz"))
    fs, cd45 = {}, {}
    for row in meta173["char"]:
        key = row[0].split(":")[0].lower()
        if "focus score" in row[0].lower() and row[0].lower().startswith("parotid"):
            fs = {g: v.split(":")[1].strip() for g, v in zip(meta173["gsm"], row)}
        if "parotid %cd45" in row[0].lower():
            cd45 = {g: v.split(":")[1].strip() for g, v in zip(meta173["gsm"], row)}
    S["focus"] = pd.to_numeric(pd.Series(fs), errors="coerce").reindex(S.index)
    S["cd45"] = pd.to_numeric(pd.Series(cd45), errors="coerce").reindex(S.index)
    from scipy import stats
    for k in ["acinar", "duct", "immune", "stroma"]:
        for v in ["focus", "cd45"]:
            sub = S[[k, v]].dropna()
            if len(sub) > 10:
                r, p = stats.spearmanr(sub[k], sub[v])
                print(f"  GSE173808 {k} vs {v}: rho={r:+.2f} p={p:.2g} n={len(sub)}")
    S.to_csv(os.path.join(D, "scores_GSE173808_salivary.csv"))
    res["GSE173808"] = S
    print(S.groupby("group")[["acinar", "duct", "myoepi", "immune", "stroma"]].mean().round(2))

    # ---- GSE40611: 腮腺芯片 ----
    pl = load_gpl570()
    print("  GPL570 annot rows:", pl.shape, "sample ids:", pl["ID"].head(2).tolist())
    aff, meta = read_series_matrix(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    print("  GSE40611 raw:", aff.shape, aff.index[:2].tolist())
    sym = pl.drop_duplicates("ID").set_index("ID")["Symbol"].reindex(aff.index)
    print("  symbol matched:", int(sym.notna().sum()), "/", len(sym))
    aff2 = aff.copy()
    aff2["Symbol"] = sym.values
    aff2 = aff2[aff2["Symbol"].notna() & (aff2["Symbol"] != "")]
    aff2 = aff2.groupby("Symbol").mean()
    logm2 = aff2.apply(lambda r: np.log2(r + 1) if r.max() > 50 else r)
    lab = []
    for t in meta["title"]:
        lab.append("pSS" if "patient" in t.lower() or "sjogren" in t.lower() else "Control")
    grp2 = pd.Series(lab, index=logm2.columns)
    print("GSE40611:", logm2.shape, grp2.value_counts().to_dict())
    S2 = run_block("GSE40611", logm2, grp2)
    S2.to_csv(os.path.join(D, "scores_GSE40611_parotid.csv"))
    res["GSE40611"] = S2
    print(S2.groupby("group")[["acinar", "duct", "myoepi", "immune", "stroma"]].mean().round(2))

    # ---- GSE40568: 唇腺 SS vs IgG4 ----
    aff, meta = read_series_matrix(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    sym = pl.set_index("ID")["Symbol"].reindex(aff.index)
    aff2 = aff.copy()
    aff2["Symbol"] = sym.values
    aff2 = aff2[aff2["Symbol"].notna() & (aff2["Symbol"] != "")]
    aff2 = aff2.groupby("Symbol").mean()
    logm3 = aff2.apply(lambda r: np.log2(r + 1) if r.max() > 50 else r)
    lab = ["IgG4-RD" if "igg4" in t.lower() else "SS" for t in meta["title"]]
    grp3 = pd.Series(lab, index=logm3.columns)
    print("GSE40568:", logm3.shape, grp3.value_counts().to_dict())
    S3 = run_block("GSE40568", logm3, grp3)
    S3.to_csv(os.path.join(D, "scores_GSE40568_labial.csv"))
    print(S3.groupby("group")[["acinar", "duct", "myoepi", "immune", "stroma"]].mean().round(2))
