# -*- coding: utf-8 -*-
"""
86_D_cross_gland_matrix.py
Build a single cross-gland matrix (lacrimal / parotid / labial / conjunctiva / submandibular)
from the per-gene composition-adjusted results, plus a quantitative table of target
rank change before and after composition adjustment.
"""
import os, gzip, json
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
OUT = D

TISSUES = [('lacrimal', 'Lacrimal GSE105149', 49),
           ('parotid', 'Parotid GSE40611', 49),
           ('labial', 'Labial GSE40568', 13),
           ('conjunctiva', 'Conjunctiva GSE311496', 37)]

PANEL = ['C1QBP', 'CD14', 'CSTB', 'LGALS1', 'OTULIN', 'PARP2', 'CAB39', 'CDK18', 'MTOR',
         'PIK3R1', 'ATP6AP1', 'TPX2', 'MT-ND5', 'ARL8A', 'STX18', 'VPS18', 'VPS25',
         'TMEM206', 'CUL4A', 'DPY30', 'PEAK1', 'PPFIBP2', 'TTC1', 'UBXN6', 'DAP1']

MARKERS = {
    'Acinar_salivary': 'PRB1 PRB2 PRB4 AMY1A AMY1B AMY2A LTF ZG16B MUC7 BPIFA2 DCD PIP STATH HTN1 HTN3 ODAM'.split(),
    'Acinar_lacrimal': 'LCN1 LACRT SCGB1D1 SCGB2A1 HTN1 CST4 CST1 PRR4 PRB4 ZG16B DCD LCN2 LTF'.split(),
    'Ductal': 'KRT7 KRT19 KRT8 KRT18 SLPI SMR3B PIGR DMBT1 SCGB3A1 CLU'.split(),
    'Myoepithelial': 'ACTA2 MYH11 TAGLN KRT5 KRT14 TP63 CNN1 DES'.split(),
    'Immune': 'PTPRC CD3D CD3E CD2 MS4A1 CD79A CD19 CD14 C1QA C1QB IGKC CD52 LCP1 CORO1A IL7R TYROBP'.split(),
    'Stromal': 'COL1A1 COL1A2 COL3A1 DCN LUM PDGFRB FBLN1 COL6A1'.split(),
}

# ---------------------------------------------------------------- per-gene frames
frames = {}
for key, label, n in TISSUES:
    T = pd.read_pickle(os.path.join(D, 'T_%s.pkl' % key))
    T.index = T.index.astype(str)
    T = T[~T.index.duplicated(keep='first')]
    frames[key] = T
    print(key, T.shape)

long_rows = []
summary = []
for key, label, n in TISSUES:
    T = frames[key].copy()
    tested = T['p_raw'].notna()
    T['rank_raw'] = np.nan
    T.loc[tested, 'rank_raw'] = T.loc[tested, 'p_raw'].rank(method='first')
    adj = T['p_adj'].notna()
    T['rank_adj'] = np.nan
    T.loc[adj, 'rank_adj'] = T.loc[adj, 'p_adj'].rank(method='first')
    T['tested'] = tested
    T['excluded_r2'] = tested & (~adj)
    T['shift'] = T['rank_raw'] - T['rank_adj']      # >0 = moved up after adjustment
    frames[key] = T

    rho = stats.spearmanr(T.loc[adj, 'rank_raw'], T.loc[adj, 'rank_adj']).statistic
    top100 = T[tested].sort_values('p_raw').head(100)
    top50 = T[tested].sort_values('p_raw').head(50)
    inv = int((top100['shift'] > 50).sum())
    out500 = int(((top50['rank_adj'] > 500) | top50['rank_adj'].isna()).sum())
    summary.append(dict(tissue=label, dataset=key, n=n, genes_tested=int(tested.sum()),
                        genes_adjusted=int(adj.sum()), excluded_r2=int(T['excluded_r2'].sum()),
                        spearman_rank_raw_vs_adj=round(float(rho), 3),
                        top100_moved_up_gt50=inv,
                        top50_fell_below_500_or_excluded=out500,
                        median_abs_shift_top100=round(float(top100['shift'].abs().median()), 1)))
    print(label, 'spearman', round(float(rho), 3), 'top100 shifted>50:', inv, 'top50 out of 500:', out500)

# ---------------------------------------------------------------- long matrix
for key, label, n in TISSUES:
    T = frames[key]
    sub = T.loc[T['tested']].copy()
    sub['tissue'] = label
    sub['dataset'] = key
    long_rows.append(sub.reset_index().rename(columns={'index': 'gene'}))
LONG = pd.concat(long_rows, ignore_index=True)
LONG = LONG[['tissue', 'dataset', 'gene', 'd_raw', 'p_raw', 'fdr_raw', 'r2_comp',
             'd_adj', 'p_adj', 'fdr_adj', 'rank_raw', 'rank_adj', 'shift', 'excluded_r2']]
LONG.to_csv(os.path.join(OUT, 'D_cross_gland_matrix_long.csv'), index=False)
print('long matrix', LONG.shape)

# ---------------------------------------------------------------- wide matrix
metric_cols = ['d_raw', 'p_raw', 'fdr_raw', 'r2_comp', 'd_adj', 'p_adj', 'rank_raw', 'rank_adj']
wide = None
for key, label, n in TISSUES:
    T = frames[key]
    w = T.loc[T['tested'], metric_cols].copy()
    w.columns = ['%s_%s' % (key, c) for c in metric_cols]
    wide = w if wide is None else wide.join(w, how='outer')
wide.index.name = 'gene'
# submandibular detection flag
smg = pd.read_csv(os.path.join(OUT, 'D_submandibular_reference.csv'), index_col=0) \
    if os.path.exists(os.path.join(OUT, 'D_submandibular_reference.csv')) else None
if smg is not None:
    wide = wide.join(smg[['SMG_detected', 'SMG_mean_expr', 'SMG_pct_expressing']], how='left')
wide.to_csv(os.path.join(OUT, 'D_cross_gland_matrix_wide.csv'))
print('wide matrix', wide.shape)

# ---------------------------------------------------------------- panel rank change
rows = []
for g in PANEL:
    rec = {'gene': g}
    for key, label, n in TISSUES:
        T = frames[key]
        if g in T.index:
            r = T.loc[g]
            rec['%s_rank_raw' % key] = r['rank_raw'] if pd.notna(r['rank_raw']) else np.nan
            rec['%s_rank_adj' % key] = r['rank_adj'] if pd.notna(r['rank_adj']) else np.nan
            rec['%s_d_raw' % key] = r['d_raw']
            rec['%s_d_adj' % key] = r['d_adj']
            rec['%s_p_adj' % key] = r['p_adj']
            rec['%s_excluded' % key] = bool(r['excluded_r2'])
        else:
            for c in ['rank_raw', 'rank_adj', 'd_raw', 'd_adj', 'p_adj']:
                rec['%s_%s' % (key, c)] = np.nan
            rec['%s_excluded' % key] = np.nan
    rows.append(rec)
PAN = pd.DataFrame(rows)
if smg is not None:
    PAN = PAN.merge(smg[['SMG_detected', 'SMG_mean_expr']], left_on='gene', right_index=True, how='left')
PAN.to_csv(os.path.join(OUT, 'D_panel_rank_change.csv'), index=False)
print(PAN[['gene', 'lacrimal_rank_raw', 'lacrimal_rank_adj', 'parotid_rank_raw', 'parotid_rank_adj']].to_string(index=False))

# ---------------------------------------------------------------- rank shift tables
shift_rows = []
new_rows = []
for key, label, n in TISSUES:
    T = frames[key]
    top = T.loc[T['tested']].sort_values('p_raw').head(100).copy()
    top['tissue'] = label
    top['rank_pct_raw'] = (top['rank_raw'] / T['tested'].sum() * 100).round(3)
    top['status'] = np.where(top['excluded_r2'], 'excluded (R2>0.8)',
                     np.where(top['p_adj'] < 0.05, 'survived', 'attenuated'))
    shift_rows.append(top.reset_index().rename(columns={'index': 'gene'}))
    # newly emerged: significant after adjustment but crude rank beyond 100
    nw = T.loc[T['p_adj'].notna() & (T['p_adj'] < 0.05) & (T['rank_raw'] > 100)].copy()
    nw['tissue'] = label
    new_rows.append(nw.reset_index().rename(columns={'index': 'gene'}))
SHIFT = pd.concat(shift_rows, ignore_index=True)
SHIFT = SHIFT[['tissue', 'gene', 'rank_raw', 'd_raw', 'p_raw', 'fdr_raw', 'r2_comp',
               'rank_adj', 'd_adj', 'p_adj', 'fdr_adj', 'shift', 'status']]
SHIFT.sort_values(['tissue', 'rank_raw'], inplace=True)
SHIFT.to_csv(os.path.join(OUT, 'D_rank_shift_top100.csv'), index=False)
NEW = pd.concat(new_rows, ignore_index=True)
NEW = NEW[['tissue', 'gene', 'rank_raw', 'd_raw', 'p_raw', 'r2_comp', 'rank_adj', 'd_adj', 'p_adj', 'fdr_adj', 'shift']]
NEW.sort_values(['tissue', 'p_adj'], inplace=True)
NEW.to_csv(os.path.join(OUT, 'D_newly_emerged_targets.csv'), index=False)
print('newly emerged (p_adj<0.05 but crude rank>100):')
print(NEW.to_string(index=False)[:1500])

SUM = pd.DataFrame(summary)
SUM.to_csv(os.path.join(OUT, 'D_rank_shift_summary.csv'), index=False)
print(SUM.to_string(index=False))
