# -*- coding: utf-8 -*-
"""93_D_figure3.py — Figure 3: target ranking before and after composition adjustment."""
import os
import numpy as np
import pandas as pd
import matplotlib
REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

D = os.path.join(ROOT, "D_pan_gland")
plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.4, 'axes.linewidth': 0.7,
                     'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
                     'xtick.major.size': 2.2, 'ytick.major.size': 2.2})

BLUE, RED, GREEN, ORANGE, GRAY, PURPLE = '#0071E3', '#FF3B30', '#34C759', '#FF9500', '#8E8E93', '#AF52DE'

long = pd.read_csv(os.path.join(D, 'D_cross_gland_matrix_long.csv'))
shift = pd.read_csv(os.path.join(D, 'D_rank_shift_top100.csv'))
summ = pd.read_csv(os.path.join(D, 'D_rank_shift_summary.csv'))

TIS = [('Lacrimal GSE105149', 'Lacrimal', 22189),
       ('Parotid GSE40611', 'Parotid', 22189),
       ('Labial GSE40568', 'Labial', 21271),
       ('Conjunctiva GSE311496', 'Conjunctiva', 579)]
LBL = {'Lacrimal GSE105149': 'A  Lacrimal', 'Parotid GSE40611': 'B  Parotid',
       'Labial GSE40568': 'C  Labial', 'Conjunctiva GSE311496': 'D  Conjunctiva'}
PANEL6 = {'PIK3R1', 'TPX2', 'MTOR', 'C1QBP', 'CD3D', 'PTPRC', 'LCN1'}

fig = plt.figure(figsize=(6.2, 4.7))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.12], height_ratios=[1, 1],
                      wspace=0.42, hspace=0.42, left=0.075, right=0.985, top=0.945, bottom=0.135)

for k, (key, short, ntot) in enumerate(TIS):
    ax = fig.add_subplot(gs[k // 2, k % 2])
    d = shift[shift['tissue'] == key].copy()
    d = d.sort_values('rank_raw')
    survived = d['status'] == 'survived'
    atten = d['status'] == 'attenuated'
    excl = d['status'] == 'excluded (R2>0.8)'
    ax.scatter(d.loc[atten, 'rank_raw'], d.loc[atten, 'rank_adj'].fillna(ntot * 1.25),
               s=5, c=GRAY, lw=0, alpha=0.55, label='attenuated')
    ax.scatter(d.loc[survived, 'rank_raw'], d.loc[survived, 'rank_adj'],
               s=5, c=GREEN, lw=0, alpha=0.75, label='survived')
    ax.scatter(d.loc[excl, 'rank_raw'], np.full(excl.sum(), ntot * 1.25),
               s=6, c=RED, marker='v', lw=0, alpha=0.8, label='excluded (R$^2$>0.8)')
    ax.plot([1, 100], [1, 100], ls='--', lw=0.6, c='k', alpha=0.55)
    ax.axhline(500, ls=':', lw=0.7, c=BLUE, alpha=0.8)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(0.9, 115); ax.set_ylim(0.9, ntot * 2.6)
    ax.set_xlabel('Crude rank (by unadjusted p)', labelpad=1.5)
    ax.set_ylabel('Adjusted rank', labelpad=1.5)
    ax.set_title(LBL[key], loc='left', fontsize=7, pad=3)
    ax.text(1.02, 560, '500', fontsize=5.2, color=BLUE, va='bottom', ha='left')
    # label panel members that sit in the crude top-1000
    for _, r in d[d['gene'].isin(PANEL6)].iterrows():
        y = r['rank_adj'] if pd.notna(r['rank_adj']) else ntot * 1.25
        ax.annotate(r['gene'], (r['rank_raw'], y), textcoords='offset points',
                    xytext=(3, 3), fontsize=5.4, color='k')
    d50 = long[long['tissue'] == key].nsmallest(50, 'p_raw')
    n_lost = int(((d50['rank_adj'] > 500) | d50['rank_adj'].isna()).sum())
    ax.text(0.97, 0.04, '%d of top 50 lost' % n_lost, transform=ax.transAxes,
            ha='right', va='bottom', fontsize=5.6, color=GRAY)

# E: slope chart for the panel exemplars
axE = fig.add_subplot(gs[0, 2])
ex = [('PIK3R1', 'Parotid GSE40611'), ('C1QBP', 'Parotid GSE40611'), ('CD3D', 'Parotid GSE40611'),
      ('PTPRC', 'Parotid GSE40611'), ('MTOR', 'Lacrimal GSE105149'), ('TPX2', 'Lacrimal GSE105149'),
      ('LCN1', 'Lacrimal GSE105149')]
ys = np.arange(len(ex))[::-1]
for y, (g, t) in zip(ys, ex):
    row = long[(long['tissue'] == t) & (long['gene'] == g)]
    if row.empty:
        continue
    r = row.iloc[0]
    x0, x1 = r['rank_raw'], r['rank_adj']
    if pd.isna(x1):
        x1 = 22189 * 1.6
        axE.annotate('', xy=(x1, y), xytext=(x0, y),
                     arrowprops=dict(arrowstyle='-|>', color=RED, lw=0.6, ls=':', shrinkA=1, shrinkB=1))
        axE.scatter(x1, y, marker='v', s=14, c=RED, lw=0, zorder=3)
    elif x1 < x0:
        axE.annotate('', xy=(x1, y), xytext=(x0, y),
                     arrowprops=dict(arrowstyle='-|>', color=GREEN, lw=0.9, shrinkA=1, shrinkB=1))
        axE.scatter(x1, y, s=13, c=GREEN, lw=0, zorder=3)
    else:
        axE.annotate('', xy=(x1, y), xytext=(x0, y),
                     arrowprops=dict(arrowstyle='-|>', color=RED, lw=0.9, shrinkA=1, shrinkB=1))
        axE.scatter(x1, y, s=13, c=RED, lw=0, zorder=3)
    axE.scatter(x0, y, s=13, facecolor='white', edgecolor='k', lw=0.6, zorder=3)
axE.set_yticks(ys)
axE.set_yticklabels(['%s (%s)' % (g, 'par' if 'Parotid' in t else 'lac') for g, t in ex], fontsize=5.4)
axE.set_xscale('log')
axE.set_xlim(80, 40000)
axE.set_ylim(-0.7, len(ex) + 0.2)
axE.set_xlabel('Rank', labelpad=1.5)
axE.set_title('E  Panel members', loc='left', fontsize=7, pad=3)
axE.text(0.03, 0.985, 'open circle = crude\nfilled = adjusted', transform=axE.transAxes,
         va='top', fontsize=5.0, color=GRAY)

# F: fractions
axF = fig.add_subplot(gs[1, 2])
fr_lost = []
fr_new = []
for key, short, ntot in TIS:
    d = long[long['tissue'] == key]
    top50 = d.nsmallest(50, 'p_raw')
    fr_lost.append((((top50['rank_adj'] > 500) | top50['rank_adj'].isna()).mean()) * 100)
    sig = d[d['p_adj'] < 0.05]
    fr_new.append(((sig['rank_raw'] > 100).mean() * 100) if len(sig) else np.nan)
x = np.arange(4)
w = 0.36
b1 = axF.bar(x - w / 2, fr_lost, w, color=GRAY, label='lost from the top 50')
b2 = axF.bar(x + w / 2, fr_new, w, color=BLUE, label='newly significant')
axF.set_xticks(x); axF.set_xticklabels(['Lacrimal', 'Parotid', 'Labial', 'Conj.'], fontsize=5.8)
axF.set_ylim(0, 148)
axF.set_yticks([0, 25, 50, 75, 100])
axF.set_ylabel('% of list', labelpad=1.5)
axF.set_title('F  Instability in both directions', loc='left', fontsize=7, pad=3)
axF.legend(frameon=False, fontsize=5.0, loc='upper left', bbox_to_anchor=(0.01, 0.99),
           handlelength=0.8, labelspacing=0.22, borderpad=0.05, borderaxespad=0.0)
for b in list(b1) + list(b2):
    h = b.get_height()
    axF.text(b.get_x() + b.get_width() / 2, h + 2, '%.0f' % h, ha='center', fontsize=5.2)

handles = [Line2D([], [], marker='o', ls='', color=GREEN, ms=3, label='survived (p$_{adj}$<0.05)'),
           Line2D([], [], marker='o', ls='', color=GRAY, ms=3, label='attenuated'),
           Line2D([], [], marker='v', ls='', color=RED, ms=3, label='excluded (R$^2$>0.8)')]
fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.075, 0.005), ncol=3,
           frameon=False, fontsize=5.6, handletextpad=0.3, columnspacing=1.2)

for ext in ['png', 'pdf']:
    fig.savefig(os.path.join(D, 'FigureD3_rank_shift.' + ext), dpi=400)
print('saved FigureD3_rank_shift')
print('lost fractions', [round(v, 1) for v in fr_lost])
print('new fractions', [round(v, 1) for v in fr_new])
