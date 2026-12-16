# -*- coding: utf-8 -*-
"""87_D_build_xlsx.py — assemble the cross-gland matrix workbook (S13)."""
import os, json
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
OUT = os.path.join(REPO, "supplementary", "Supplementary_Table_S13_cross_gland_matrix.xlsx")

HEAD_FILL = PatternFill('solid', fgColor='0071E3')
HEAD_FONT = Font(name='Arial', bold=True, color='FFFFFF', size=10)
BODY_FONT = Font(name='Arial', size=9)
TITLE_FONT = Font(name='Arial', bold=True, size=12)
THIN = Side(style='thin', color='D2D2D7')
BORDER = Border(bottom=THIN)


def write_sheet(wb, name, df, title=None, widths=None, notes=None):
    ws = wb.create_sheet(name)
    r0 = 1
    if title:
        ws.cell(row=1, column=1, value=title).font = TITLE_FONT
        r0 = 3
    for j, col in enumerate(df.columns, start=1):
        c = ws.cell(row=r0, column=j, value=str(col))
        c.fill = HEAD_FILL
        c.font = HEAD_FONT
        c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    for i, row in enumerate(df.itertuples(index=False), start=r0 + 1):
        for j, v in enumerate(row, start=1):
            if isinstance(v, (np.floating, float)):
                v = None if pd.isna(v) else float(v)
            elif isinstance(v, (np.integer,)):
                v = int(v)
            elif isinstance(v, (np.bool_, bool)):
                v = 'yes' if bool(v) else 'no'
            c = ws.cell(row=i, column=j, value=v)
            c.font = BODY_FONT
            c.border = BORDER
    ws.freeze_panes = ws.cell(row=r0 + 1, column=1)
    if widths:
        for j, w in enumerate(widths, start=1):
            ws.column_dimensions[get_column_letter(j)].width = w
    if notes:
        nr = r0 + len(df) + 3
        for k, t in enumerate(notes):
            c = ws.cell(row=nr + k, column=1, value=t)
            c.font = Font(name='Arial', size=8, italic=True)
    return ws


long = pd.read_csv(os.path.join(D, 'D_cross_gland_matrix_long.csv'))
wide = pd.read_csv(os.path.join(D, 'D_cross_gland_matrix_wide.csv'))
panel = pd.read_csv(os.path.join(D, 'D_panel_rank_change.csv'))
shift = pd.read_csv(os.path.join(D, 'D_rank_shift_top100.csv'))
new = pd.read_csv(os.path.join(D, 'D_newly_emerged_targets.csv'))
summ = pd.read_csv(os.path.join(D, 'D_rank_shift_summary.csv'))
smg = pd.read_csv(os.path.join(D, 'D_submandibular_reference.csv'))
smgs = pd.read_csv(os.path.join(D, 'D_submandibular_scores.csv'), index_col=0)
med = json.load(open(os.path.join(D, 'D_submandibular_medians.json')))

wb = Workbook()
wb.remove(wb.active)

# ---- README
readme = pd.DataFrame([
    ('S13.1', '跨腺体矩阵（宽表）', 'one row per gene; per tissue columns d_raw / p_raw / fdr_raw / r2_comp / d_adj / p_adj / rank_raw / rank_adj', '%d genes x %d columns' % wide.shape),
    ('S13.2', '跨腺体矩阵（长表）', 'one row per gene-tissue pair, same metrics plus rank shift', '%d rows' % len(long)),
    ('S13.3', '面板与排名变化', '25 ABPP panel proteins, crude and adjusted rank in each gland', '25 rows'),
    ('S13.4', '排名变化_前100', 'crude top-100 per tissue with adjusted rank and fate', '%d rows' % len(shift)),
    ('S13.5', '校正后才显著', 'p_adj < 0.05 although crude rank > 100', '%d rows' % len(new)),
    ('S13.6', '基准汇总', 'per-tissue testing counts and rank agreement', '4 rows'),
    ('S13.7', '颌下腺正常参考', 'GSE199208 normal submandibular gland: panel gene detection', '23 genes detected'),
    ('S13.8', '颌下腺分区评分', 'per-sample compartment scores, 15 normal SMG', '15 rows'),
], columns=['Sheet', 'Content', 'Definition', 'Size'])
write_sheet(wb, 'README', readme, title='Supplementary Table S13. Cross-gland composition matrix and target rank change',
            widths=[10, 26, 80, 16],
            notes=['rank_raw: rank by unadjusted p; rank_adj: rank by composition-adjusted p; shift = rank_raw - rank_adj (positive = moved up).',
                   'r2_comp: proportion of per-gene variance explained by the five compartment scores; genes with r2_comp > 0.8 are excluded from adjusted testing (empty rank_adj).',
                   'd: standardised mean difference (disease versus control; labial is IgG4-RD versus Sjogren, sign is relative to the first group as listed in Methods).',
                   'Submandibular gland (GSE199208) contributes normal reference only: there is no disease contrast in that series.'])

# ---- wide
write_sheet(wb, 'S13.1_matrix_wide', wide, title='S13.1 Cross-gland matrix, wide format',
            widths=[22] + [11] * (len(wide.columns) - 1))
# ---- long
write_sheet(wb, 'S13.2_matrix_long', long, title='S13.2 Cross-gland matrix, long format',
            widths=[22, 10, 20, 10, 11, 11, 10, 10, 10, 11, 9, 9, 9, 9])

# ---- panel
pcols = ['gene', 'SMG_detected', 'SMG_mean_expr']
for t in ['lacrimal', 'parotid', 'labial', 'conjunctiva']:
    pcols += ['%s_rank_raw' % t, '%s_rank_adj' % t, '%s_d_raw' % t, '%s_d_adj' % t, '%s_p_adj' % t]
panel_out = panel[[c for c in pcols if c in panel.columns]].copy()
panel_out.columns = ['Gene', 'SMG detected', 'SMG mean expr'] + \
    [c.replace('lacrimal', 'Lacrimal').replace('parotid', 'Parotid').replace('labial', 'Labial')
      .replace('conjunctiva', 'Conjunctiva').replace('_', ' ') for c in pcols[3:]]
write_sheet(wb, 'S13.3_panel_rank', panel_out, title='S13.3 Panel proteins: rank before and after adjustment',
            widths=[12, 10, 12] + [10] * (len(panel_out.columns) - 3),
            notes=['Empty rank_adj = excluded from adjusted testing because composition explained > 80% of variance.',
                   'MT-ND5, UBXN6 and DAP1 are not represented on the Affymetrix HG-U133 Plus 2.0 array.'])

# ---- shift top100
sh = shift.copy()
sh.columns = ['Tissue', 'Gene', 'Rank crude', 'd crude', 'p crude', 'FDR crude', 'R2 composition',
              'Rank adjusted', 'd adjusted', 'p adjusted', 'FDR adjusted', 'Rank shift', 'Fate']
write_sheet(wb, 'S13.4_rank_shift_100', sh, title='S13.4 Crude top-100 genes and their fate after adjustment',
            widths=[20, 20, 10, 9, 11, 11, 12, 12, 10, 11, 11, 10, 18])
# ---- new
nw = new.copy()
nw.columns = ['Tissue', 'Gene', 'Rank crude', 'd crude', 'p crude', 'R2 composition',
              'Rank adjusted', 'd adjusted', 'p adjusted', 'FDR adjusted', 'Rank shift']
write_sheet(wb, 'S13.5_only_after', nw, title='S13.5 Genes significant only after composition adjustment (crude rank > 100)',
            widths=[20, 18, 10, 9, 11, 12, 12, 10, 11, 11, 10])
# ---- summary
su = summ.copy()
su.columns = ['Tissue', 'Key', 'n', 'Genes tested', 'Genes adjusted', 'Excluded (R2>0.8)',
              'Spearman rho (rank crude vs adjusted)', 'Top-100 moved up > 50 places',
              'Top-50 falling below rank 500', 'Median |rank shift| in top 100']
write_sheet(wb, 'S13.6_summary', su, title='S13.6 Rank agreement between crude and adjusted target lists',
            widths=[20, 12, 6, 12, 12, 14, 20, 16, 18, 18])
# ---- smg
s13 = smg.copy()
s13.columns = ['Gene', 'Detected in SMG', 'Mean log2 expression', '% samples expressing']
write_sheet(wb, 'S13.7_SMG_reference', s13, title='S13.7 Normal submandibular gland reference (GSE199208, 15 samples)',
            widths=[14, 16, 18, 20])
# ---- smg scores
s = smgs.reset_index().rename(columns={'index': 'Sample'})
write_sheet(wb, 'S13.8_SMG_scores', s, title='S13.8 Compartment scores in normal submandibular gland',
            widths=[12, 12, 12, 16, 12, 12],
            notes=['Median: ' + ', '.join('%s %.2f' % (k, v) for k, v in med.items())])

wb.save(OUT)
print('saved', OUT)
print('sheets', wb.sheetnames)
