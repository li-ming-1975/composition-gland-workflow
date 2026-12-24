# -*- coding: utf-8 -*-
"""GSE272409(小唾液腺 scRNA, 7 SjD vs 6 非 SjD 干燥):
   1) 五幸存基因的室间分布; 2) 上皮内伪 bulk 病例-对照检验"""
import os, gzip, json
import numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats

D = r"D:\new-chat\paradol\abpp\human_data\GSE272409"
P3 = r"D:\new-chat\paradol\bioinfo\Paper3"

S = [("PSS_A", "GSM8401511"), ("PSS_B", "GSM8401512"), ("PSS_D", "GSM8401513"),
     ("PSS_E", "GSM8401514"), ("PSS_F", "GSM8401515"), ("PSS_G", "GSM8401516"),
     ("PSS_H", "GSM8401517"), ("SICCA_A", "GSM8401518"), ("SICCA_B", "GSM8401519"),
     ("SICCA_D", "GSM8401520"), ("SICCA_F", "GSM8401521"), ("SICCA_G", "GSM8401522"),
     ("SICCA_H", "GSM8401523")]

ft = pd.read_csv(os.path.join(D, "GSM8401511_PSS_A_features.tsv.gz"), sep="\t", header=None)
sym = ft[1].astype(str).values

MK = {"acinar": ["PRB1", "PRB2", "PRB4", "AMY1A", "AMY2A", "LTF", "ZG16B", "MUC7",
                 "BPIFA2", "DCD", "PIP", "PRH1", "PRH2"],
      "duct": ["KRT7", "KRT19", "KRT8", "KRT18", "KRT15", "PIGR", "DMBT1", "KRT23", "SLC4A4"],
      "myoepi": ["ACTA2", "TAGLN", "MYL9", "CNN1", "KRT5", "KRT14", "TP63", "MYH11"],
      "immune": ["PTPRC", "CD3D", "CD3E", "CD2", "MS4A1", "CD79A", "MZB1", "JCHAIN", "IGKC",
                 "CD14", "C1QA", "TYROBP", "CD52", "IL7R"],
      "fibro": ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRB", "FBLN1"],
      "endothel": ["PECAM1", "VWF", "CDH5", "CLDN5"]}
TARGET = ["CPSF2", "HERPUD1", "KLHL9", "POU6F1", "XDH"]

need = set(TARGET)
for v in MK.values():
    need |= set(v)
idx = {g: i for i, g in enumerate(sym) if g in need}
genes = sorted(idx)
gi = np.array([idx[g] for g in genes])
sym2idx = {g: i for i, g in enumerate(genes)}
mt = [i for i, g in enumerate(sym) if str(g).startswith("MT-")]


def score(mat, gset):
    ii = [sym2idx[g] for g in gset if g in sym2idx]
    if not ii:
        return np.zeros(mat.shape[1])
    return mat[ii].mean(0)


pbs, qc = {}, []
for s, g in S:
    grp = "SjD" if s.startswith("PSS") else "SICCA"
    with gzip.open(os.path.join(D, "%s_%s_matrix.mtx.gz" % (g, s)), "rb") as fh:
        M = mmread(fh).tocsc()
    tot = np.asarray(M.sum(0)).ravel()
    sub = M[gi, :].toarray().astype(float)
    sub = sub / np.maximum(tot, 1) * 1e4
    lg = np.log1p(sub)
    mito = np.asarray(M[mt, :].sum(0)).ravel() / np.maximum(tot, 1) if mt else np.zeros(M.shape[1])
    keep = (tot >= 200) & (mito < 0.2)
    sc = np.vstack([score(lg[:, keep], v) for v in MK.values()])
    names = list(MK)
    lab = np.array(names)[sc.argmax(0)]
    lab[sc.max(0) < 0.5] = "unassigned"
    cols = np.where(keep)[0]
    comp = {}
    for k in names + ["unassigned"]:
        sel = cols[lab == k]
        comp[k] = int(len(sel))
        if len(sel) >= 10:
            v = np.asarray(M[:, sel].sum(1)).ravel()
            pbs[(s, grp, k)] = np.log1p(v / v.sum() * 1e6)
    qc.append(dict(sample=s, group=grp, cells=int(M.shape[1]), kept=int(keep.sum()),
                   median_counts=float(np.median(tot[keep])) if keep.any() else 0.0, **comp))
    print(s, grp, "cells", M.shape[1], "kept", int(keep.sum()), comp, flush=True)
    del M, sub, lg

pb = pd.DataFrame({"|".join(k): v for k, v in pbs.items()}, index=sym)
pb.to_pickle(os.path.join(P3, "GSE272409_pseudobulk.pkl"))
qc = pd.DataFrame(qc)
qc.to_csv(os.path.join(P3, "GSE272409_qc.csv"), index=False)
print(qc.to_string(index=False))
print("pseudobulk", pb.shape)
