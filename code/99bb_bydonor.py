# -*- coding: utf-8 -*-
"""GSE272409 第二轮：按供体汇总上皮(腺泡+导管+肌上皮)与免疫伪 bulk，避免把同一供体的
   三个室当成三个独立样本；同时输出每室每供体矩阵供分室描述。"""
import os, gzip, json
import numpy as np, pandas as pd
from scipy.io import mmread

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
need = set()
for v in MK.values():
    need |= set(v)
idx = {g: i for i, g in enumerate(sym) if g in need}
genes = sorted(idx)
gi = np.array([idx[g] for g in genes])
sym2idx = {g: i for i, g in enumerate(genes)}
mt = [i for i, g in enumerate(sym) if str(g).startswith("MT-")]


def sc_(mat, gset):
    ii = [sym2idx[g] for g in gset if g in sym2idx]
    return mat[ii].mean(0) if ii else np.zeros(mat.shape[1])


names = list(MK)
out, qc = {}, []
for s, g in S:
    grp = "SjD" if s.startswith("PSS") else "SICCA"
    with gzip.open(os.path.join(D, "%s_%s_matrix.mtx.gz" % (g, s)), "rb") as fh:
        M = mmread(fh).tocsc()
    tot = np.asarray(M.sum(0)).ravel()
    sub = M[gi, :].toarray().astype(float) / np.maximum(tot, 1) * 1e4
    lg = np.log1p(sub)
    mito = np.asarray(M[mt, :].sum(0)).ravel() / np.maximum(tot, 1)
    keep = (tot >= 200) & (mito < 0.2)
    sc = np.vstack([sc_(lg[:, keep], v) for v in MK.values()])
    lab = np.array(names)[sc.argmax(0)]
    lab[sc.max(0) < 0.5] = "unassigned"
    cols = np.where(keep)[0]
    masks = {"epithelium": np.isin(lab, ["acinar", "duct", "myoepi"]),
             "immune": lab == "immune", "stroma": np.isin(lab, ["fibro", "endothel"])}
    for k in names:
        masks[k] = lab == k
    c = {}
    for k, m in masks.items():
        sel = cols[m]
        c[k] = int(len(sel))
        if len(sel) >= 10:
            v = np.asarray(M[:, sel].sum(1)).ravel()
            out[(s, grp, k)] = np.log1p(v / v.sum() * 1e6)
    qc.append(dict(sample=s, group=grp, cells=int(M.shape[1]), kept=int(keep.sum()), **c))
    print(s, "epi", c["epithelium"], "imm", c["immune"], flush=True)
    del M, sub, lg

pb = pd.DataFrame({"_".join(k): v for k, v in out.items()}, index=sym)
pb.to_pickle(os.path.join(P3, "GSE272409_pseudobulk_bydonor.pkl"))
pd.DataFrame(qc).to_csv(os.path.join(P3, "GSE272409_qc_bydonor.csv"), index=False)
print("shape", pb.shape)
