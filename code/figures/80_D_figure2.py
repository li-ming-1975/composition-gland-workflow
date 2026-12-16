# -*- coding: utf-8 -*-
"""方案D 图2：四组织组成校正基准"""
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

D = os.path.join(ROOT, "D_pan_gland")
BLUE, RED, GREEN, ORANGE, GRAY, PURPLE = "#0071E3", "#FF3B30", "#34C759", "#FF9500", "#8E8E93", "#AF52DE"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": .8,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.major.width": .8, "ytick.major.width": .8})

NAMES = {"lacrimal": "Lacrimal\narray, n=49", "parotid": "Parotid\narray, n=49",
         "labial": "Labial\narray, n=13", "conjunctiva": "Conjunctiva\nnCounter, n=37"}
KEYS = ["lacrimal", "parotid", "labial", "conjunctiva"]
T = {k: pd.read_pickle(os.path.join(D, f"T_{k}.pkl")) for k in KEYS}
S = pd.read_csv(os.path.join(D, "D_benchmark_summary.csv"), index_col=0)

fig = plt.figure(figsize=(7.6, 5.2))
gs = gridspec.GridSpec(2, 2, hspace=.52, wspace=.30, left=.09, right=.98, top=.92, bottom=.12)

# A 组成解释度分布
ax = fig.add_subplot(gs[0, 0])
data = [T[k]["r2_comp"].clip(0, 1).values for k in KEYS]
vp = ax.violinplot(data, showextrema=False, widths=.8)
for i, b in enumerate(vp["bodies"]):
    b.set_facecolor([BLUE, ORANGE, GREEN, PURPLE][i]); b.set_alpha(.30); b.set_edgecolor("none")
for i, k in enumerate(KEYS):
    m = T[k]["r2_comp"].median()
    ax.plot([i + 1 - .22, i + 1 + .22], [m, m], c="#333333", lw=1.6)
    ax.text(i + 1, m + .03, f"{m:.2f}", ha="center", fontsize=6.5)
ax.set_xticks(range(1, 5)); ax.set_xticklabels([NAMES[k] for k in KEYS], fontsize=6)
ax.set_ylabel("Variance explained by\ncomposition (R²)")
ax.set_ylim(-.02, 1.0)
ax.set_title("A  Composition dominates gene variance", loc="left", fontsize=8.2, weight="bold")

# B FDR 命中数
ax = fig.add_subplot(gs[0, 1])
x = np.arange(len(KEYS)); w = .36
raw = [max(S.loc[k, "n_fdr_raw"], .5) for k in KEYS]
adj = [max(S.loc[k, "n_fdr_adj"], .5) for k in KEYS]
ax.bar(x - w / 2, raw, w, color="#C7C7CC", lw=0, label="Unadjusted")
ax.bar(x + w / 2, adj, w, color=RED, lw=0, label="Composition-adjusted")
ax.set_yscale("log")
ax.set_ylim(0.45, max(raw) * 14)
for i in range(len(KEYS)):
    ax.text(x[i] - w / 2, raw[i] * 1.25, f"{int(S.loc[KEYS[i],'n_fdr_raw'])}", ha="center", fontsize=6)
    ax.text(x[i] + w / 2, adj[i] * 1.25, f"{int(S.loc[KEYS[i],'n_fdr_adj'])}", ha="center", fontsize=6, color=RED)
ax.set_xticks(x); ax.set_xticklabels([NAMES[k] for k in KEYS], fontsize=6)
ax.set_ylabel("Genes at FDR < 0.05")
ax.legend(frameon=False, fontsize=6.2, loc="upper left")
ax.set_title("B  Significant hits after adjustment", loc="left", fontsize=8.2, weight="bold")

# C top-N 存活
ax = fig.add_subplot(gs[1, 0])
Ns = [50, 100, 200, 500, 1000, 2000]
for i, k in enumerate(KEYS):
    top = T[k].sort_values("p_raw")
    ys = [float((top.head(n)["p_adj"] < .05).mean()) for n in Ns if n <= len(top)]
    ax.plot(Ns[:len(ys)], ys, marker="o", ms=3, lw=1.2, color=[BLUE, ORANGE, GREEN, PURPLE][i], label=k)
ax.set_xscale("log")
ax.set_xticks(Ns); ax.set_xticklabels([str(n) for n in Ns], fontsize=6.5)
ax.set_xlabel("Top N genes ranked by unadjusted p")
ax.set_ylabel("Still significant\nafter adjustment")
ax.set_ylim(0, 1.02)
ax.legend(frameon=False, fontsize=6, loc="upper right")
ax.set_title("C  Survival of the crude hit list", loc="left", fontsize=8.2, weight="bold")

# D 效应量收缩（泪腺）
ax = fig.add_subplot(gs[1, 1])
t = T["lacrimal"]
sub = t[t.p_raw < .01].copy()
sc = ax.scatter(sub.d_raw.abs(), sub.d_adj.abs(), c=sub.r2_comp, cmap="viridis",
                s=7, lw=0, alpha=.75, vmin=0, vmax=.8)
lim = np.nanpercentile(np.r_[sub.d_raw.abs(), sub.d_adj.abs()], 99.5)
ax.plot([0, lim], [0, lim], ls="--", c="#999999", lw=.9)
ax.set_xlim(0, lim); ax.set_ylim(0, lim)
ax.set_xlabel("|Effect size|, unadjusted")
ax.set_ylabel("|Effect size|, adjusted")
cb = fig.colorbar(sc, ax=ax, fraction=.045, pad=.02)
cb.set_label("Composition R²", fontsize=6.5); cb.ax.tick_params(labelsize=6)
ax.set_title("D  Effect-size shrinkage, lacrimal", loc="left", fontsize=8.2, weight="bold")

fig.savefig(os.path.join(D, "FigureD2_composition_benchmark.png"), dpi=400, facecolor="white")
fig.savefig(os.path.join(D, "FigureD2_composition_benchmark.pdf"), facecolor="white")
print("saved")
