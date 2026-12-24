# -*- coding: utf-8 -*-
"""Recompute the band agreement on genes whose composition term is finite in both routes."""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

P = r"D:\new-chat\paradol\bioinfo\Paper3"
EXT = os.path.join(P, "ext")
types = ["Bcells", "CAFs", "CD4_Tcells", "CD8_Tcells", "Endothelial", "Macrophages", "NKcells"]

epic = pd.read_csv(os.path.join(EXT, "EPIC_original_colon_fractions.csv"), index_col=0)
ours = pd.read_csv(os.path.join(P, "external_colon_uc_fractions.csv"), index_col=0)
grp = pd.read_csv(os.path.join(EXT, "colon_group.csv"), index_col=0).iloc[:, 0]
ref = pd.read_csv(os.path.join(EXT, "EPIC_TRef_profiles.csv"), index_col=0)
ref.index = ref.index.astype(str)
R = ref.div(ref.sum(axis=0), axis=1) * 1e6
M = R[types].values

def lam(frac):
    uc = frac.loc[grp[frac.index] == 1].mean(axis=0)
    ct = frac.loc[grp[frac.index] == 0].mean(axis=0)
    return pd.Series((M @ uc.values) / (M @ ct.values), index=R.index)

le, lo = lam(epic[types]), lam(ours[types].div(ours[types].sum(axis=1), axis=0))
top = pd.read_csv(os.path.join(P, "external_colon_uc_top100.csv"))
g = pd.DataFrame({"gene": top["gene"], "epic": [le.get(x, np.nan) for x in top["gene"]],
                  "ours": [lo.get(x, np.nan) for x in top["gene"]]})
finite = np.isfinite(g.epic) & np.isfinite(g.ours)
print("total", len(g), "finite both", int(finite.sum()), "inf or nan", int((~finite).sum()))
gf = g[finite].copy()
gf["eb"] = gf.epic.between(0.80, 1.25)
gf["ob"] = gf.ours.between(0.80, 1.25)
print("band agreement", int((gf.eb == gf.ob).sum()), "of", len(gf))
print("epic in band", int(gf.eb.sum()), "ours in band", int(gf.ob.sum()), "both", int((gf.eb & gf.ob).sum()))
print("spearman", round(stats.spearmanr(gf.epic, gf.ours)[0], 3))
print("median epic", round(gf.epic.median(), 3), "ours", round(gf.ours.median(), 3))
json.dump({"n": int(len(gf)), "agreement": int((gf.eb == gf.ob).sum()),
           "epic_in": int(gf.eb.sum()), "ours_in": int(gf.ob.sum()),
           "both": int((gf.eb & gf.ob).sum()),
           "spearman": float(stats.spearmanr(gf.epic, gf.ours)[0]),
           "median_epic": float(gf.epic.median()), "median_ours": float(gf.ours.median())},
          open(os.path.join(P, "epic_lambda_agreement.json"), "w"), indent=1)
