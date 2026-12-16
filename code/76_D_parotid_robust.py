# -*- coding: utf-8 -*-
"""稳健性：腮腺 pSS 的腺泡信号是否真的不变（三种度量 + 逐基因）"""
import os, numpy as np, pandas as pd
from scipy import stats
import importlib.util

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

spec = importlib.util.spec_from_file_location("f", os.path.join(REPO, "code", "75_D_axis_framework.py"))
f = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f)

D = os.path.join(ROOT, "D_pan_gland")
aff, meta = f.read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
sym = f.gpl570().reindex(aff.index)
a = aff.copy()
a["Symbol"] = sym.values
a = a[a["Symbol"].notna() & (a["Symbol"] != "")]
lm = f.to_log(a.groupby("Symbol").mean())
grp = np.array(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control" for t in meta["title"]])
print("groups", pd.Series(grp).value_counts().to_dict(), "shape", lm.shape)

CORE = ["PRB1", "PRB2", "PRB4", "AMY1A", "AMY2A", "LTF", "ZG16B", "MUC7", "BPIFA2", "DCD"]
avail = [g for g in CORE if g in lm.index]
print("core acinar genes found:", avail)

# 1) 单基因直接比较（log2）
print("\n-- 单基因 pSS vs Control (log2 中位数差, MWU p) --")
for g in avail + ["KRT7", "KRT19", "COL1A1", "PTPRC", "CD3D"]:
    if g not in lm.index:
        continue
    x = lm.loc[g, grp == "Control"]
    y = lm.loc[g, grp == "pSS"]
    p = stats.mannwhitneyu(x, y).pvalue
    print(f"  {g:7s} ctrl={x.median():6.2f} pSS={y.median():6.2f} d={y.median()-x.median():+.2f} p={p:.3g}")

# 2) 腺泡/导管比
ac = lm.loc[avail].mean()
du = lm.loc[[g for g in ["KRT7", "KRT19", "KRT8", "KRT18"] if g in lm.index]].mean()
ratio = ac - du
x, y = ratio[grp == "Control"], ratio[grp == "pSS"]
print(f"\n腺泡/导管比: ctrl={x.median():.2f} pSS={y.median():.2f} p={stats.mannwhitneyu(x,y).pvalue:.3g}")

# 3) 上皮总量（acinar+duct）/ 间质+免疫
st = lm.loc[[g for g in ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"] if g in lm.index]].mean()
im = lm.loc[[g for g in ["PTPRC", "CD3D", "MS4A1", "CD79A", "IGKC"] if g in lm.index]].mean()
epi_frac = (ac + du) - (st + im)
x, y = epi_frac[grp == "Control"], epi_frac[grp == "pSS"]
print(f"上皮-(间质+免疫): ctrl={x.median():.2f} pSS={y.median():.2f} p={stats.mannwhitneyu(x,y).pvalue:.3g}")

# 4) 全转录组：疾病效应量分布 vs 组成相关基因
d_eff = {}
for g in lm.index:
    x = lm.loc[g, grp == "Control"]
    y = lm.loc[g, grp == "pSS"]
    if x.std() + y.std() == 0:
        continue
    d_eff[g] = (y.mean() - x.mean()) / (np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2) + 1e-9)
D_ = pd.Series(d_eff).dropna()
print("\n全转录组 Cohen's d: n=%d, |d|>0.8 占 %.1f%%, |d|>1.5 占 %.1f%%" %
      (len(D_), 100 * (D_.abs() > 0.8).mean(), 100 * (D_.abs() > 1.5).mean()))
stroma_genes = [g for g in f.STROMA if g in lm.index]
print("间质基因效应:", {g: round(D_.get(g, np.nan), 2) for g in stroma_genes})
print("腺泡基因效应:", {g: round(D_.get(g, np.nan), 2) for g in avail})
