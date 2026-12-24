# -*- coding: utf-8 -*-
"""Compare the published EPIC fractions with the in-house NNLS route on the colon series."""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
EXT = os.path.join(OUT, "ext")

ours = pd.read_csv(os.path.join(OUT, "external_colon_uc_fractions.csv"), index_col=0)
epic = pd.read_csv(os.path.join(EXT, "EPIC_original_colon_fractions.csv"), index_col=0)
grp = pd.read_csv(os.path.join(EXT, "colon_group.csv"), index_col=0).iloc[:, 0]

types = ["Bcells", "CAFs", "CD4_Tcells", "CD8_Tcells", "Endothelial", "Macrophages", "NKcells"]
epic_t = epic[types].div(epic[types].sum(axis=1), axis=0)
ours_t = ours[types].div(ours[types].sum(axis=1), axis=0)

rows = []
for ct in types:
    a, b = epic_t.loc[grp[epic_t.index] == 1, ct], epic_t.loc[grp[epic_t.index] == 0, ct]
    c, d = ours_t.loc[grp[ours_t.index] == 1, ct], ours_t.loc[grp[ours_t.index] == 0, ct]
    r = stats.spearmanr(epic_t[ct], ours_t[ct])[0]
    rows.append({"type": ct,
                 "epic_uc": a.mean(), "epic_ctrl": b.mean(), "epic_p": stats.ttest_ind(a, b, equal_var=False)[1],
                 "ours_uc": c.mean(), "ours_ctrl": d.mean(), "ours_p": stats.ttest_ind(c, d, equal_var=False)[1],
                 "same_direction": np.sign(a.mean() - b.mean()) == np.sign(c.mean() - d.mean()),
                 "spearman_samples": r})
cmp_tab = pd.DataFrame(rows)
print(cmp_tab.round(4).to_string(index=False))
cmp_tab.to_csv(os.path.join(EXT, "EPIC_vs_ours_fractions.csv"), index=False)

# composition term under each set of fractions, same reference profiles and same formula
ref = pd.read_csv(os.path.join(EXT, "EPIC_TRef_profiles.csv"), index_col=0)
ref.index = ref.index.astype(str)
R = ref.div(ref.sum(axis=0), axis=1) * 1e6

def lam(frac, group):
    uc = frac.loc[group[frac.index] == 1, types].mean(axis=0)
    ct = frac.loc[group[frac.index] == 0, types].mean(axis=0)
    M = R[types].values
    return pd.Series((M @ uc.values) / (M @ ct.values), index=R.index)

lam_e = lam(epic[types], grp)
lam_o = lam(ours_t, grp)

top = pd.read_csv(os.path.join(OUT, "external_colon_uc_top100.csv"))
genes = [str(g) for g in top["gene"] if str(g) in lam_e.index]
sub = pd.DataFrame({"epic": lam_e.loc[genes], "ours": lam_o.loc[genes]})
in_band = lambda s: (s >= 0.80) & (s <= 1.25)
sub["same_band"] = in_band(sub.epic) == in_band(sub.ours)
print("\nshared genes", len(sub), "band agreement", int(sub.same_band.sum()))
print("spearman across genes", round(stats.spearmanr(sub.epic, sub.ours)[0], 3))
print("median epic", round(sub.epic.median(), 3), "median ours", round(sub.ours.median(), 3))
print("in band epic", int(in_band(sub.epic).sum()), "in band ours", int(in_band(sub.ours).sum()))
print("both in band", int((in_band(sub.epic) & in_band(sub.ours)).sum()))

json.dump({"n_genes": int(len(sub)),
           "band_agreement": int(sub.same_band.sum()),
           "spearman_genes": float(stats.spearmanr(sub.epic, sub.ours)[0]),
           "median_epic": float(sub.epic.median()), "median_ours": float(sub.ours.median()),
           "in_band_epic": int(in_band(sub.epic).sum()), "in_band_ours": int(in_band(sub.ours).sum()),
           "both": int((in_band(sub.epic) & in_band(sub.ours)).sum()),
           "types": cmp_tab.replace({np.nan: None}).to_dict(orient="records")},
          open(os.path.join(OUT, "epic_original_colon.json"), "w"), indent=1)
print("saved epic_original_colon.json")
