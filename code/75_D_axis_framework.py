# -*- coding: utf-8 -*-
"""方案D 第二步：跨腺体“腺泡含量轴”框架
1) GSE173808 内部验证：腺泡评分 vs 病理 %CD45 / focus score
2) GSE40611 腮腺：pSS vs 对照，分区差异
3) GSE105149 泪腺：同一框架复算
4) 组成校正后的疾病效应（残差法）
"""
import gzip, os, json
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
C = os.path.join(ROOT, "C_human_bulk")

# 腺体特异性腺泡标记（唾液腺 / 泪腺）
ACINAR = {
    "salivary": ["PRB1", "PRB2", "PRB4", "AMY1A", "AMY1B", "AMY2A", "LTF", "LCN2",
                 "ZG16B", "STATH", "HTN1", "HTN3", "MUC7", "BPIFA2", "DCD", "PIP", "ODAM"],
    "lacrimal": ["LCN1", "LACRT", "SCGB1D1", "SCGB2A1", "HTN1", "CST4", "CST1",
                 "PRR4", "PRB4", "ZG16B", "DCD", "LCN2", "LTF"],
}
DUCT = ["KRT7", "KRT19", "KRT8", "KRT18", "SLPI", "SMR3B", "PIGR", "DMBT1", "SCGB3A1", "CLU"]
MYOEPI = ["ACTA2", "MYH11", "TAGLN", "KRT5", "KRT14", "TP63", "CNN1", "DES"]
IMMUNE = ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "CD19", "CD14", "C1QA",
          "C1QB", "IGKC", "CD52", "LCP1", "CORO1A", "IL7R", "TYROBP"]
STROMA = ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FBLN1", "COL6A1"]


def score(logmat, genes):
    avail = [g for g in genes if g in logmat.index]
    if len(avail) < 3:
        return None, avail
    sub = logmat.loc[avail]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), avail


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
                f.readline()
                continue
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
                header = f.readline().rstrip("\n").split("\t")
                continue
            if ln.startswith("!platform_table_end"):
                break
            if header:
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 3:
                    rows.append((p[0], p[2]))
    return pd.DataFrame(rows, columns=["ID", "Symbol"]).drop_duplicates("ID").set_index("ID")["Symbol"]


def to_log(df):
    """芯片：每样本线性值→log2(x+1)，已 log 的保持"""
    if df.max().max() > 50:
        return np.log2(df + 1)
    return df


def comp_table(logmat, gland):
    cols = {}
    for k, genes in [("acinar", ACINAR[gland]), ("duct", DUCT), ("myoepi", MYOEPI),
                     ("immune", IMMUNE), ("stroma", STROMA)]:
        s, av = score(logmat, genes)
        if s is not None:
            cols[k] = s
            cols[k + "_n"] = len(av)
    return pd.DataFrame(cols)


def mwu(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, np.nan
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    d = (np.median(b) - np.median(a)) / (np.std(np.r_[a, b], ddof=1) + 1e-9)
    return p, d, np.median(b) - np.median(a)


if __name__ == "__main__":
    out = {}

    # ---------- 1. GSE173808：pSS 腮腺，内部验证 ----------
    counts = pd.read_csv(os.path.join(D, "GSE173808_gene_counts.csv.gz"), compression="gzip", low_memory=False)
    counts = counts.iloc[1:].copy()
    counts.columns = ["Gene", "LocusLink", "Symbol"] + list(counts.columns[3:])
    counts = counts[counts["Symbol"].notna() & (counts["Symbol"] != "")]
    mat = counts.drop(columns=["Gene", "LocusLink"]).set_index("Symbol").apply(pd.to_numeric, errors="coerce").fillna(0)
    mat = mat.groupby(level=0).sum()
    logm = np.log2(mat / mat.sum(axis=0) * 1e6 + 1)

    _, meta = read_sm(os.path.join(D, "GSE173808_series_matrix.txt.gz"))
    nice = [t.replace("GRCh37ERCC-ensembl75-genes-", "") for t in meta["title"]]
    key = dict(zip(meta["gsm"], nice))
    pat = {"focus": None, "cd45": None}
    for row in meta["char"]:
        lab0 = row[0].lower()
        if lab0.startswith("parotid focus score"):
            pat["focus"] = {key[g]: v.split(":", 1)[1].strip() for g, v in zip(meta["gsm"], row)}
        if lab0.startswith("parotid %cd45"):
            pat["cd45"] = {key[g]: v.split(":", 1)[1].strip() for g, v in zip(meta["gsm"], row)}
    T = comp_table(logm, "salivary")
    T["focus"] = pd.to_numeric(pd.Series(pat["focus"]), errors="coerce").reindex(T.index)
    T["cd45"] = pd.to_numeric(pd.Series(pat["cd45"]), errors="coerce").reindex(T.index)
    print("\n[GSE173808] n=%d  matched focus=%d cd45=%d" % (len(T), T["focus"].notna().sum(), T["cd45"].notna().sum()))
    for k in ["acinar", "duct", "myoepi", "immune", "stroma"]:
        for v in ["cd45", "focus"]:
            sub = T[[k, v]].dropna()
            if len(sub) >= 10:
                r, p = stats.spearmanr(sub[k], sub[v])
                print(f"  {k:7s} vs {v:5s}: rho={r:+.3f} p={p:.2e} n={len(sub)}")
    T.to_csv(os.path.join(D, "D_GSE173808_parotid_pSS.csv"))
    out["GSE173808"] = dict(n=int(len(T)), acinar_vs_cd45=stats.spearmanr(T["acinar"], T["cd45"], nan_policy="omit")[:2])

    # ---------- 2. GSE40611：腮腺 pSS vs 对照 ----------
    aff, meta2 = read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
    sym = gpl570().reindex(aff.index)
    a2 = aff.copy()
    a2["Symbol"] = sym.values
    a2 = a2[a2["Symbol"].notna() & (a2["Symbol"] != "")]
    lm = to_log(a2.groupby("Symbol").mean())
    lab = np.array(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower() or "pss" in t.lower()) else "Control"
                    for t in meta2["title"]])
    T2 = comp_table(lm, "salivary")
    T2["group"] = lab
    print("\n[GSE40611] ", T2["group"].value_counts().to_dict())
    rows = []
    for k in ["acinar", "duct", "myoepi", "immune", "stroma"]:
        p, d, dm = mwu(T2.loc[T2.group == "Control", k], T2.loc[T2.group == "pSS", k])
        rows.append(dict(compartment=k, median_diff=round(dm, 3), cohen_d=round(d, 2), p=p))
        print(f"  {k:7s} control={T2.loc[T2.group=='Control',k].median():+.2f} "
              f"pSS={T2.loc[T2.group=='pSS',k].median():+.2f}  d={d:+.2f} p={p:.2e}")
    out["GSE40611"] = rows
    T2.to_csv(os.path.join(D, "D_GSE40611_parotid.csv"))

    # ---------- 3. GSE40568：SS vs IgG4 ----------
    aff, meta3 = read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
    sym = gpl570().reindex(aff.index)
    a3 = aff.copy()
    a3["Symbol"] = sym.values
    a3 = a3[a3["Symbol"].notna() & (a3["Symbol"] != "")]
    lm3 = to_log(a3.groupby("Symbol").mean())
    lab3 = np.array(["IgG4-RD" if "igg4" in t.lower() else "SS" for t in meta3["title"]])
    T3 = comp_table(lm3, "salivary")
    T3["group"] = lab3
    print("\n[GSE40568] ", T3["group"].value_counts().to_dict())
    for k in ["acinar", "duct", "myoepi", "immune", "stroma"]:
        print(f"  {k:7s} SS={T3.loc[T3.group=='SS',k].median():+.2f} IgG4={T3.loc[T3.group=='IgG4-RD',k].median():+.2f}")
    T3.to_csv(os.path.join(D, "D_GSE40568_labial.csv"))

    json.dump(out, open(os.path.join(D, "D_step1_summary.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)
