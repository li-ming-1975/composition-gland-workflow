# -*- coding: utf-8 -*-
"""86a_D_submandibular_reference.py
Normal submandibular gland reference from GSE199208 (16 normal SMG columns):
compartment marker scores and panel-gene detection.
"""
import os, gzip
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
PATH = os.path.join(D, 'GSE199208_SMG_normalizedCounts.csv.gz')

def read_smg():
    df = pd.read_csv(PATH, compression='gzip', index_col=0)
    df.index = df.index.astype(str).str.strip('"')
    df.columns = [c.strip('"') for c in df.columns]
    keep = [c for c in df.columns if c == 'SMG' or (c.startswith('SMG') and c[3:].isdigit())]
    return df[keep]

expr = read_smg()
print('SMG samples:', expr.shape, list(expr.columns)[:5])
expr = np.log2(expr.astype(float) + 1.0)

z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0, np.nan), axis=0)

MARKERS = {
    'Acinar': 'PRB1 PRB2 PRB4 AMY1A AMY1B AMY2A LTF ZG16B MUC7 BPIFA2 DCD PIP STATH HTN1 HTN3 ODAM'.split(),
    'Ductal': 'KRT7 KRT19 KRT8 KRT18 SLPI SMR3B PIGR DMBT1 SCGB3A1 CLU'.split(),
    'Myoepithelial': 'ACTA2 MYH11 TAGLN KRT5 KRT14 TP63 CNN1 DES'.split(),
    'Immune': 'PTPRC CD3D CD3E CD2 MS4A1 CD79A CD19 CD14 C1QA C1QB IGKC CD52 LCP1 CORO1A IL7R TYROBP'.split(),
    'Stromal': 'COL1A1 COL1A2 COL3A1 DCN LUM PDGFRB FBLN1 COL6A1'.split(),
}
scores = {}
for k, genes in MARKERS.items():
    g = [x for x in genes if x in z.index]
    scores[k] = z.loc[g].mean(axis=0)
    print(k, 'markers found', len(g), '/', len(genes))
S = pd.DataFrame(scores)
print(S.describe().round(2).to_string())
print('median scores:', S.median().round(2).to_dict())

PANEL = 'C1QBP CD14 CSTB LGALS1 OTULIN PARP2 CAB39 CDK18 MTOR PIK3R1 ATP6AP1 TPX2 MT-ND5 ARL8A STX18 VPS18 VPS25 TMEM206 CUL4A DPY30 PEAK1 PPFIBP2 TTC1 UBXN6 DAP1'.split()
rows = []
for g in PANEL:
    if g in expr.index:
        v = expr.loc[g]
        rows.append(dict(gene=g, SMG_detected=bool((v > 0).sum() >= 8),
                         SMG_mean_expr=round(float(v.mean()), 3),
                         SMG_pct_expressing=round(float((v > 0).mean() * 100), 1)))
    else:
        rows.append(dict(gene=g, SMG_detected=False, SMG_mean_expr=np.nan, SMG_pct_expressing=np.nan))
P = pd.DataFrame(rows).set_index('gene')
P.to_csv(os.path.join(D, 'D_submandibular_reference.csv'))
S.to_csv(os.path.join(D, 'D_submandibular_scores.csv'))
S.median().round(3).to_json(os.path.join(D, 'D_submandibular_medians.json'))
print(P.to_string())
print('detected:', int(P['SMG_detected'].sum()), '/ 25')
