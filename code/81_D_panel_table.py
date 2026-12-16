# -*- coding: utf-8 -*-
"""面板 25 蛋白在四组织中的校正前后对比表"""
import os
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
KEYS = ["lacrimal", "parotid", "labial", "conjunctiva"]
PANEL = ["C1QBP", "CD14", "CSTB", "LGALS1", "OTULIN", "PARP2", "CAB39", "CDK18", "MTOR",
         "PIK3R1", "ATP6AP1", "TPX2", "MT-ND5", "ARL8A", "STX18", "VPS18", "VPS25",
         "TMEM206", "CUL4A", "DPY30", "PEAK1", "PPFIBP2", "TTC1", "UBXN6", "DAP1"]

T = {k: pd.read_pickle(os.path.join(D, f"T_{k}.pkl")) for k in KEYS}
rows = []
for g in PANEL:
    r = {"gene": g}
    for k in KEYS:
        if g in T[k].index:
            x = T[k].loc[g]
            r[f"{k}_d_raw"] = round(float(x.d_raw), 2)
            r[f"{k}_p_adj"] = float(x.p_adj)
            r[f"{k}_d_adj"] = round(float(x.d_adj), 2)
        else:
            r[f"{k}_d_raw"] = np.nan
    rows.append(r)
P = pd.DataFrame(rows).set_index("gene")

# 校正前后排名（泪腺、腮腺）
out = P.copy()
for k in KEYS:
    t = T[k]
    rank_raw = t.d_raw.abs().rank(ascending=False)
    out[f"{k}_rank_raw"] = [int(rank_raw.get(g, np.nan)) if g in rank_raw.index else np.nan for g in P.index]
    out[f"{k}_p_raw"] = [float(t.loc[g, "p_raw"]) if g in t.index else np.nan for g in P.index]

print("检出:", {k: int(P[f"{k}_d_raw"].notna().sum()) for k in KEYS})
print(out[[f"{k}_d_raw" for k in KEYS]].to_string())
print("\n泪腺 top（按原始 p）:")
print(out.sort_values("lacrimal_p_raw").head(8)[["lacrimal_d_raw", "lacrimal_p_raw", "lacrimal_p_adj"]].to_string())

# 面板整体：与组成评分相关（沿用方案C结论复算泪腺）
out.to_csv(os.path.join(D, "D_panel_across_tissues.csv"))
print("\nsaved D_panel_across_tissues.csv")

# 关键统计：面板基因中，校正后仍 p<0.05 的个数
for k in KEYS:
    col = f"{k}_p_adj"
    print(f"{k}: 面板检出 {P[f'{k}_d_raw'].notna().sum()}, 校正后 p<0.05 = {int((P[col]<0.05).sum())}")
