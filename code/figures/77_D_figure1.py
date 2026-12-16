# -*- coding: utf-8 -*-
"""方案D 图1 v2：跨腺体组成轴（修正 C 面板与标签重叠）"""
import os
import numpy as np
import pandas as pd
import matplotlib
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from scipy import stats
import importlib.util

D = os.path.join(ROOT, "D_pan_gland")
C = os.path.join(ROOT, "C_human_bulk", "results")

BLUE, RED, GREEN, ORANGE, GRAY, TEAL = "#0071E3", "#FF3B30", "#34C759", "#FF9500", "#8E8E93", "#5AC8FA"
plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
})

T1 = pd.read_csv(os.path.join(D, "D_GSE173808_parotid_pSS.csv"), index_col=0)
T2 = pd.read_csv(os.path.join(D, "D_GSE40611_parotid.csv"), index_col=0)
L = pd.read_csv(os.path.join(C, "compartment_scores_GSE105149.csv"), index_col=0)
LM = pd.read_csv(os.path.join(C, "gse105149_meta.csv")).set_index("gsm")
L = L.join(LM["diagnosis"], how="left")

spec = importlib.util.spec_from_file_location("f", os.path.join(REPO, "code", "75_D_axis_framework.py"))
f = importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
aff, meta = f.read_sm(os.path.join(D, "GSE40611_series_matrix.txt.gz"))
a = aff.copy(); a["Symbol"] = f.gpl570().reindex(aff.index).values
a = a[a["Symbol"].notna() & (a["Symbol"] != "")]
lm = f.to_log(a.groupby("Symbol").mean())
grp = np.array(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control" for t in meta["title"]])

fig = plt.figure(figsize=(7.6, 5.6))
gs = gridspec.GridSpec(2, 3, hspace=0.55, wspace=0.40,
                       left=0.10, right=0.98, top=0.92, bottom=0.11)

# ---- A ----
ax = fig.add_subplot(gs[0, 0])
sub = T1[["immune", "cd45"]].dropna()
r, p = stats.spearmanr(sub["immune"], sub["cd45"])
ax.scatter(sub["cd45"], sub["immune"], s=12, c=RED, alpha=.6, lw=0)
b = np.polyfit(sub["cd45"], sub["immune"], 1)
xx = np.linspace(sub["cd45"].min(), sub["cd45"].max(), 20)
ax.plot(xx, np.polyval(b, xx), c="#333333", lw=1.1)
ax.set_xlabel("%CD45+ cells (histology)")
ax.set_ylabel("Immune marker score (z)")
ax.set_title("A  Marker score vs histology", loc="left", fontsize=8.2, weight="bold")
ax.text(.04, .95, f"$\\rho$={r:+.2f}, p={p:.0e}\nn={len(sub)}", transform=ax.transAxes, va="top", fontsize=6.8)

# ---- B ----
ax = fig.add_subplot(gs[0, 1])
sub = T1[["myoepi", "cd45"]].dropna()
r, p = stats.spearmanr(sub["myoepi"], sub["cd45"])
ax.scatter(sub["cd45"], sub["myoepi"], s=12, c=BLUE, alpha=.6, lw=0)
b = np.polyfit(sub["cd45"], sub["myoepi"], 1)
xx = np.linspace(sub["cd45"].min(), sub["cd45"].max(), 20)
ax.plot(xx, np.polyval(b, xx), c="#333333", lw=1.1)
ax.set_xlabel("%CD45+ cells (histology)")
ax.set_ylabel("Myoepithelial score (z)")
ax.set_title("B  Mesenchyme vs histology", loc="left", fontsize=8.2, weight="bold")
ax.text(.04, .08, f"$\\rho$={r:+.2f}, p={p:.0e}", transform=ax.transAxes, fontsize=6.8)

# ---- C: 横置哑铃图 ----
ax = fig.add_subplot(gs[0, 2])
PANEL = [("Acinar", ["PRB1", "PRB4", "LTF", "ZG16B", "MUC7", "BPIFA2"], GREEN),
         ("Stromal", ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM"], ORANGE),
         ("Immune", ["PTPRC", "CD3D", "CD79A", "IGKC"], BLUE)]
ys, names, cols, vals = [], [], [], []
y = 0
for name, genes, col in PANEL:
    for g in genes:
        if g not in lm.index:
            continue
        v = lm.loc[g].values.astype(float)
        if v.std(ddof=1) == 0:
            continue
        v = (v - v.mean()) / v.std(ddof=1)
        x, z = v[grp == "Control"], v[grp == "pSS"]
        d = z.mean() - x.mean()
        ys.append(y); names.append(g); cols.append(col); vals.append(d)
        y += 1
    y += 0.6
ax.barh(ys, vals, color=cols, height=.62, lw=0)
ax.axvline(0, c="#333333", lw=.8)
ax.set_yticks(ys); ax.set_yticklabels(names, fontsize=5.8)
ax.invert_yaxis()
ax.set_xlim(-1.1, 2.3)
ax.set_xlabel("Cohen's d (pSS vs control)")
ax.set_title("C  Gene-level, parotid", loc="left", fontsize=8.2, weight="bold")

# ---- D ----
ax = fig.add_subplot(gs[1, 0])
comps = ["acinar", "duct", "myoepi", "immune", "stroma"]
labs = ["Acinar", "Ductal", "Myoepi.", "Immune", "Stromal"]
ds, ps = [], []
for k in comps:
    x = T2.loc[T2.group == "Control", k]
    yv = T2.loc[T2.group == "pSS", k]
    ds.append((yv.mean() - x.mean()) / (np.sqrt((x.var(ddof=1) + yv.var(ddof=1)) / 2) + 1e-9))
    ps.append(stats.mannwhitneyu(x, yv).pvalue)
cols = [GREEN, TEAL, TEAL, BLUE, ORANGE]
ax.bar(range(5), ds, color=cols, width=.62, lw=0)
for i, (d, pv) in enumerate(zip(ds, ps)):
    off = .05 if d >= 0 else -.06
    ax.text(i, d + off, f"{d:+.2f}{'*' if pv < .05 else ''}", ha="center",
            fontsize=6, va="bottom" if d >= 0 else "top")
ax.axhline(0, c="#333333", lw=.8)
ax.set_ylim(-.55, 1.55)
ax.set_xticks(range(5)); ax.set_xticklabels(labs, fontsize=6.2, rotation=30, ha="right")
ax.set_ylabel("Cohen's d")
ax.set_title("D  Compartments, parotid", loc="left", fontsize=8.2, weight="bold")

order = ["Normal", "NSOI", "Sarcoidosis", "GPA", "TED"]
short = ["Norm", "NSOI", "Sarc", "GPA", "TED"]
for idx, (comp, col, face, ttl, ylab) in enumerate([
        ("Acinar", BLUE, "#DCEBFB", "E  Acinar, lacrimal", "Acinar score (z)"),
        ("Immune", RED, "#FDE0DD", "F  Immune, lacrimal", "Immune score (z)")]):
    ax = fig.add_subplot(gs[1, idx + 1])
    data = [L.loc[L.diagnosis == g, comp].dropna().values for g in order]
    bp = ax.boxplot(data, widths=.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#333333", lw=1.1),
                    whiskerprops=dict(lw=.8), capprops=dict(lw=.8))
    for patch in bp["boxes"]:
        patch.set_facecolor(face); patch.set_edgecolor(col); patch.set_linewidth(.8)
    for i, g in enumerate(order):
        v = L.loc[L.diagnosis == g, comp].dropna()
        ax.scatter(np.random.normal(i + 1, .06, len(v)), v, s=9, c=col, alpha=.5, lw=0, zorder=3)
    ax.axhline(0, c="#999999", lw=.7, ls=":")
    ax.set_xticks(range(1, 6)); ax.set_xticklabels(short, fontsize=6.5)
    ax.set_ylabel(ylab)
    ax.set_title(ttl, loc="left", fontsize=8.2, weight="bold")

fig.savefig(os.path.join(D, "FigureD1_cross_gland_composition.png"), dpi=400, facecolor="white")
fig.savefig(os.path.join(D, "FigureD1_cross_gland_composition.pdf"), facecolor="white")
print("saved")
print("D:", [round(x, 2) for x in ds], "p:", [round(p, 4) for p in ps])
