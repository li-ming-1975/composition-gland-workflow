# -*- coding: utf-8 -*-
"""Export the colon gene-level matrix and group labels for the EPIC cross-check."""
import gzip
import os

import numpy as np
import pandas as pd

OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
EXT = os.path.join(OUT, "ext")

pre = []
with gzip.open(os.path.join(EXT, "GSE16879_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        pre.append(line.rstrip("\n"))
        if line.startswith("!series_matrix_table_begin"):
            break
meta = {}
for line in pre:
    if line.startswith("!Sample_"):
        key, _, rest = line.partition("\t")
        meta.setdefault(key, []).append([v.strip('"') for v in rest.split("\t")])
disease = [d.replace("disease: ", "") for d in meta["!Sample_characteristics_ch1"][1]]
treat = [t.replace("before or after first infliximab treatment: ", "")
         for t in meta["!Sample_characteristics_ch1"][3]]

body = pd.read_csv(os.path.join(EXT, "GSE16879_series_matrix.txt.gz"), sep="\t",
                   comment="!", index_col=0, low_memory=False)
grp = np.array([0 if d == "Control" else (1 if (d == "UC" and t.lower().startswith("before")) else -1)
                for d, t in zip(disease, treat)])
keep = grp >= 0
X = body.values[:, keep].astype(float)
g = grp[keep]
med = np.nanmedian(X, axis=1)
bad = ~np.isfinite(med)
X, body = X[~bad], body.loc[~bad]
med = med[~bad]
nan = ~np.isfinite(X)
X[nan] = np.take(med, np.where(nan)[0])
if np.nanmax(X) > 100:
    X = np.log2(np.clip(X, 1, None))

def qnorm(a):
    n = a.shape[0]
    r = np.argsort(np.argsort(a, axis=0), axis=0).astype(float)
    ref = np.sort(a, axis=0).mean(axis=1)
    idx = np.clip(np.round(r).astype(int), 0, n - 1)
    return ref[idx]

X = qnorm(X)

mapping, sym_col, header = {}, None, None
with gzip.open(os.path.join(EXT, "GPL570.annot.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("ID\t"):
            header = line.rstrip("\n").split("\t")
            sym_col = header.index("Gene symbol")
            continue
        if line.startswith("!platform_table_end"):
            break
        if header is None:
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= sym_col:
            continue
        s = parts[sym_col].split("///")[0].strip()
        if s and s != "---":
            mapping[parts[0]] = s

df = pd.DataFrame(X, index=body.index)
df["sym"] = [mapping.get(p) for p in body.index]
df = df.dropna(subset=["sym"])
df["m"] = df.iloc[:, :-1].mean(axis=1)
df = df.sort_values("m", ascending=False).drop_duplicates("sym")
E = df.drop(columns=["m", "sym"])
E.index = df["sym"].values.astype(str)

E.to_csv(os.path.join(EXT, "colon_genes_log2.csv"))
pd.Series(g, index=E.columns, name="uc").to_csv(os.path.join(EXT, "colon_group.csv"))
print("exported", E.shape, "uc", int((g == 1).sum()), "control", int((g == 0).sum()))
