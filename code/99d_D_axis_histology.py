# -*- coding: utf-8 -*-
"""在有组织学标注的腮腺系列（GSE173808，114 例 pSS）里比较：
   标记评分 vs 主成分，谁更能对上实测 %CD45；以及主成分是否把多个室混在一个轴上。"""
import os, importlib.util
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.environ.get("DATA_ROOT", r"D:\new-chat\paradol\abpp")
OUT = os.environ.get("OUT_DIR", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
spec = importlib.util.spec_from_file_location("mc", os.path.join(os.path.dirname(__file__), "99c_D_method_comparison.py"))
mc = importlib.util.module_from_spec(spec); spec.loader.exec_module(mc)
bench = mc.bench

raw = pd.read_csv(os.path.join(ROOT, "D_pan_gland", "GSE173808_gene_counts.csv.gz"), low_memory=False)
raw = raw.drop(columns=[c for c in raw.columns if str(c).startswith("Unnamed")])
sym = raw["Symbol"].astype(str)
mat = raw.drop(columns=[c for c in ["Gene", "LocusLink", "Symbol", "Id"] if c in raw.columns]).apply(pd.to_numeric, errors="coerce")
mat.index = sym.values
mat = mat.dropna(how="all")
mat = mat.groupby(level=0).sum()
cpm = mat.div(mat.sum(axis=0), axis=1) * 1e6
lm = np.log2(cpm + 1)
lm = lm.loc[lm.mean(axis=1) > 1]

cli = pd.read_csv(os.path.join(ROOT, "D_pan_gland", "D_GSE173808_parotid_pSS.csv"), index_col=0)
cli = cli.loc[[i for i in cli.index if not str(i).startswith("Unnamed")]]
cli = cli.reindex(lm.columns)
print("samples:", lm.shape[1], "clinical with cd45:", int(cli.cd45.notna().sum()))

S = mc.scores_of(lm, "parotid")
P = mc.pcs(lm, k=3)

rows = {}
for k in S.columns:
    rows["score:" + k] = S[k]
for c in P.columns:
    rows["PC" + c[-1]] = P[c]

out = []
for name, v in rows.items():
    ok = cli["cd45"].notna() & v.notna()
    r_cd, p_cd = stats.spearmanr(v[ok], cli.loc[ok, "cd45"])
    r_fo, p_fo = stats.spearmanr(v[cli.focus.notna() & v.notna()], cli.loc[cli.focus.notna() & v.notna(), "focus"])
    # 该轴与各室评分的最大相关，说明它是不是“混轴”
    mix = {k: stats.spearmanr(v, S[k]).correlation for k in S.columns}
    out.append(dict(axis=name, rho_cd45=round(r_cd, 3), p_cd45=float(p_cd), n_cd45=int(ok.sum()),
                    rho_focus=round(r_fo, 3), n_focus=int(cli.focus.notna().sum()),
                    n_comp_abs_r_gt_0_5=int(sum(abs(x) > 0.5 for x in mix.values())),
                    strongest_component=max(mix, key=lambda k: abs(mix[k])),
                    r_strongest=round(mix[max(mix, key=lambda k: abs(mix[k]))], 3)))
O = pd.DataFrame(out)
O.to_csv(os.path.join(OUT, "histology_axis.csv"), index=False)
print(O.to_string(index=False))



