# -*- coding: utf-8 -*-
"""S21：口径敏感性与估计器稳健性

一、三项检查的判据全是约定：等效带宽度、符号规则、功效阈值。逐个扫，
    看五个候选的结论在哪一格才会翻。
二、参考基反卷积只用了一种估计器：换三种同样常见的做法，并做供体重抽样，
    看五个候选的组成项与等效带归属会不会变。
"""
import json
import os
import importlib.util
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import nnls

P3 = r"D:\new-chat\paradol\bioinfo\Paper3"
ROOT = r"D:\new-chat\paradol\abpp"
os.environ["DATA_ROOT"] = ROOT
spec = importlib.util.spec_from_file_location(
    "m79", r"D:\new-chat\paradol\repo\composition-gland-workflow\code\79_D_composition_benchmark.py")
m79 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m79)

rng = np.random.default_rng(20261224)
out = {}

# ---------------- 一、口径敏感性 ----------------
checks = pd.read_csv(os.path.join(P3, "survivor_three_checks.csv"))
long = pd.read_csv(os.path.join(P3, "survivor_meta_long.csv"))
MDE = {"GSE23117": 1.66, "GSE127952": 1.51, "GSE154926": 1.14}
long["mde80"] = long.cohort.map(MDE)
long["rho"] = long.d_adj.abs() / long.mde80

genes = checks.gene.tolist()
rho = {g: float(long[long.gene == g].rho.max()) for g in genes}
comp = dict(zip(checks.gene, checks.comp_only))
signs = {}
for g in genes:
    d = long[long.gene == g].sort_values("cohort").d_adj.values
    pos = (d > 0).sum()
    signs[g] = int(max(pos, len(d) - pos))

# 更严的 α/β：MDE 放大 (z.995+z.9)/(z.975+z.8416)
scale_strict = (stats.norm.ppf(0.995) + stats.norm.ppf(0.90)) / (
    stats.norm.ppf(0.975) + stats.norm.ppf(0.8416))

rows = []
for w_fold in [1.11, 1.25, 1.34, 1.50]:
    lo, hi = 1 / w_fold, w_fold
    for sign_rule, need in [("unanimous", 3), ("majority", 2)]:
        for tau, tname in [(0.5, "tau_0.50"), (0.68, "tau_0.68"), (0.75, "tau_0.75"),
                           (1.0, "tau_1.00")]:
            for ab, sc in [("a.05_p.80", 1.0), ("a.01_p.90", scale_strict)]:
                passed = []
                for g in genes:
                    c_ok = lo <= comp[g] <= hi
                    s_ok = signs[g] >= need
                    p_ok = (rho[g] / sc) >= tau
                    if c_ok and s_ok and p_ok:
                        passed.append(g)
                rows.append(dict(band="%.2f-%.2f" % (lo, hi), band_halfwidth=round(w_fold, 2),
                                 sign_rule=sign_rule, power_threshold=tname, alpha_power=ab,
                                 n_pass=len(passed), passed=",".join(passed) or "none"))
sens = pd.DataFrame(rows)
sens.to_csv(os.path.join(P3, "sensitivity_conventions.csv"), index=False)

# 每格的实际约束：哪个检查是卡点
bind = []
for g in genes:
    bind.append(dict(gene=g, composition_term=round(comp[g], 3),
                     logged_halfwidth_needed=round(abs(np.log(comp[g])), 3),
                     fold_halfwidth_needed=round(max(comp[g], 1 / comp[g]), 2),
                     rho=round(rho[g], 3),
                     power_threshold_to_pass=round(rho[g], 3),
                     sign_agree="%d/3" % signs[g],
                     binding_check="power"))
bind = pd.DataFrame(bind)
bind.to_csv(os.path.join(P3, "sensitivity_binding.csv"), index=False)
out["conventions"] = dict(
    grid_rows=int(len(sens)),
    cells_with_any_pass=int((sens.n_pass > 0).sum()),
    crisp=dict(rho_max=float(max(rho.values())),
               strict_alpha_beta_scale=round(float(scale_strict), 3),
               rho_max_strict=round(float(max(rho.values()) / scale_strict), 3),
               band_halfwidth_for_cpsf2=round(float(1 / comp["CPSF2"]), 3),
               band_halfwidth_for_herpud1=round(float(comp["HERPUD1"]), 3)))
print("conventions", json.dumps(out["conventions"], ensure_ascii=False))
print(sens[sens.n_pass > 0].to_string())

# ---------------- 二、估计器稳健性（泪腺同器官签名） ----------------
SC = os.path.join(ROOT, "human_data", "GSE164403")
X = pd.read_csv(os.path.join(SC, "GSE164403_tissuecells.csv.gz"), index_col=0)
X.index = [i.split("__")[0] for i in X.index]
X = X.groupby(level=0).sum()
meta = pd.read_csv(os.path.join(SC, "GSE164403_metadataTissue.csv.gz"), index_col=0).set_index("CellName")
X = X.loc[:, meta.index]
MK = {"acinar": ["LCN1", "LACRT", "PRR4", "SCGB2A1", "SCGB1D1", "ZG16B", "DCD", "LTF", "LCN2", "CST4", "CST1", "PIP"],
      "duct": ["KRT7", "KRT19", "KRT8", "KRT18", "KRT15", "PIGR", "DMBT1", "SLC4A4", "KRT23"],
      "myoepi": ["ACTA2", "TAGLN", "MYL9", "CNN1", "KRT5", "KRT14", "TP63", "MYH11"],
      "immune": ["PTPRC", "CD3D", "CD2", "CD79A", "MS4A1", "MZB1", "JCHAIN", "CD14", "C1QA", "TYROBP", "CD52"],
      "endothel": ["PECAM1", "VWF", "CDH5", "CLDN5", "EGFL7"],
      "fibro": ["COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "PDGFRB", "FBLN1", "COL3A1"]}
ct = ["acinar", "duct", "myoepi", "immune", "endothel", "fibro"]
cpy = X.div(X.sum(axis=0), axis=1) * 1e4
lg = np.log1p(cpy)
S = pd.DataFrame({k: lg.loc[g].sub(lg.loc[g].mean(axis=1), axis=0)
                  .div(lg.loc[g].std(axis=1).replace(0, np.nan), axis=0).mean(axis=0)
                  for k, g in MK.items()})
lab = S.idxmax(axis=1).where(S.max(axis=1) > 0.2, "unassigned")
sig = pd.DataFrame({k: np.log1p(X.loc[:, lab.index[lab == k]].sum(axis=1)
                                / X.loc[:, lab.index[lab == k]].sum(axis=1).sum() * 1e6)
                    for k in ct})

aff, mt = m79.read_sm(os.path.join(ROOT, "human_data", "GSE105149", "GSE105149_series_matrix.txt.gz"))
lm = m79.collapse_genes(aff, m79.gpl570())
diag = None
for row in mt["char"]:
    if row[0].lower().startswith("diagnosis"):
        diag = pd.Series([v.split(":", 1)[1].strip() for v in row], index=lm.columns)
grp = pd.Series(np.where(diag.str.lower().str.contains("normal"), "Normal", "Inflamed"),
                index=lm.columns)
genes_sig = [g for g in sig.index if g in lm.index]
A0 = sig.loc[genes_sig].values.astype(float)
M0 = lm.loc[genes_sig]

T = pd.read_csv(os.path.join(P3, "refdeconv_lacrimal_GSE105149.csv"), index_col=0)
top = list(T.sort_values("p_raw").head(100).index)
target = genes[:5] + [g for g in top if g not in genes[:5]]
lmT = lm.loc[[g for g in target if g in lm.index]]


def frac_v1(M):
    M = M.loc[genes_sig]
    A = A0 - A0.mean(axis=0, keepdims=True)
    Mm = M.sub(M.mean(axis=1), axis=0)
    W = []
    for j in range(Mm.shape[1]):
        w, _ = nnls(A, Mm.values[:, j].astype(float))
        W.append(w / w.sum() if w.sum() > 0 else np.full(len(ct), 1 / len(ct)))
    return pd.DataFrame(W, columns=ct, index=M.columns)


def frac_v2(M):
    """不做中心化，直接在 log 尺度上 NNLS"""
    M = M.loc[genes_sig]
    W = []
    for j in range(M.shape[1]):
        w, _ = nnls(A0, M.values[:, j].astype(float))
        W.append(w / w.sum() if w.sum() > 0 else np.full(len(ct), 1 / len(ct)))
    return pd.DataFrame(W, columns=ct, index=M.columns)


def frac_v3(M, lam=0.05):
    """岭式 NNLS：行拼接惩罚项"""
    M = M.loc[genes_sig]
    A = A0 - A0.mean(axis=0, keepdims=True)
    Mm = M.sub(M.mean(axis=1), axis=0)
    Af = np.vstack([A, lam * np.sqrt(A.shape[0]) * np.eye(len(ct))])
    W = []
    for j in range(Mm.shape[1]):
        y = np.concatenate([Mm.values[:, j].astype(float), np.zeros(len(ct))])
        w, _ = nnls(Af, y)
        W.append(w / w.sum() if w.sum() > 0 else np.full(len(ct), 1 / len(ct)))
    return pd.DataFrame(W, columns=ct, index=M.columns)


def frac_v4(M):
    """打分路线：标记基因 z 均值截断后归一（论文主分析的组成轴）"""
    comp = {}
    for k, g in MK.items():
        av = [x for x in g if x in M.index]
        s = M.loc[av]
        z = s.sub(s.mean(axis=1), axis=0).div(s.std(axis=1).replace(0, np.nan), axis=0)
        comp[k] = z.mean(axis=0)
    D = pd.DataFrame(comp)
    D = D.fillna(0).clip(lower=0)
    rs = D.sum(axis=1).replace(0, np.nan)
    D = D.div(rs, axis=0)
    return D.apply(lambda r: r.fillna(1 / len(ct)), axis=1)


def lam_of(F, M):
    """给定比例，逐基因估 per-cell 表达，算组成通道 Λ"""
    Fm = F.loc[M.columns, ct].values.astype(float)
    p1 = Fm[(grp == "Inflamed").values].mean(axis=0)
    p0 = Fm[(grp == "Normal").values].mean(axis=0)
    outl = {}
    for g in M.index:
        y = M.loc[g].values.astype(float)
        if np.isnan(y).any() or y.std(ddof=1) == 0:
            continue
        y = (y - y.mean()) / y.std(ddof=1)
        mu, _ = nnls(Fm, y)
        num = float(p1 @ mu)
        den = float(p0 @ mu)
        if den <= 1e-9:
            continue
        outl[g] = num / den
    return outl


variants = {"V1_centered_nnls": frac_v1, "V2_logscale_nnls": frac_v2,
            "V3_ridge_nnls": frac_v3, "V4_marker_scores": frac_v4}
lam = {}
for name, fn in variants.items():
    F = fn(lm)
    lam[name] = lam_of(F, lmT)
    print(name, "done", flush=True)

L = pd.DataFrame(lam)
L.index.name = "gene"
L.to_csv(os.path.join(P3, "robust_lambda_variants.csv"))

# 供体重抽样：V1 下重抽受试者，重估比例与 Λ
F1 = frac_v1(lm)
case_idx = np.where((grp == "Inflamed").values)[0]
ctl_idx = np.where((grp == "Normal").values)[0]
Fv = F1.loc[lmT.columns, ct].values.astype(float)
boot = {g: [] for g in L.index}
for _ in range(500):
    ci = rng.choice(case_idx, size=len(case_idx), replace=True)
    cj = rng.choice(ctl_idx, size=len(ctl_idx), replace=True)
    p1 = Fv[ci].mean(axis=0)
    p0 = Fv[cj].mean(axis=0)
    for g in L.index:
        y = lmT.loc[g].values.astype(float)
        y = (y - y.mean()) / y.std(ddof=1)
        mu, _ = nnls(Fv, y)
        den = float(p0 @ mu)
        if den > 1e-9:
            boot[g].append(float(p1 @ mu) / den)
bootdf = pd.DataFrame({g: pd.Series(v).describe(percentiles=[.025, .5, .975])
                       for g, v in boot.items()}).T
bootdf.index.name = "gene"
bootdf.to_csv(os.path.join(P3, "robust_lambda_bootstrap.csv"))

five = L.loc[[g for g in genes if g in L.index]]
flip = {}
for g in five.index:
    inband = ((five.loc[g] >= 0.80) & (five.loc[g] <= 1.25))
    flip[g] = int(inband.sum())
lam_spread = ((five.max(axis=1) - five.min(axis=1)) / five.median(axis=1))

top_genes = [g for g in L.index if g not in genes[:5]]
inb = ((L.loc[top_genes] >= 0.80) & (L.loc[top_genes] <= 1.25))
flip_top = int((inb.sum(axis=1).between(1, 3)).sum())
out["estimator"] = dict(
    variants=list(variants),
    lam=five.round(3).to_dict(orient="index"),
    band_membership_by_gene={g: "%d/4" % flip[g] for g in five.index},
    relative_spread=five.max(axis=1).sub(five.min(axis=1)).div(five.median(axis=1)).round(3).to_dict(),
    top100_band_flip=int(flip_top), top100_n=int(len(top_genes)),
    boot_ci={g: [round(float(bootdf.loc[g, "2.5%"]), 3), round(float(bootdf.loc[g, "97.5%"]), 3)]
             for g in five.index})
print("estimator", json.dumps(out["estimator"], ensure_ascii=False, indent=1))
json.dump(out, open(os.path.join(P3, "robustness_v72.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
print("saved")
