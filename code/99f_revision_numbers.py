# -*- coding: utf-8 -*-
"""v6 具体数字汇总：Table 2/3/4、面板基因、FDR 名单、排名位移"""
import os, json, importlib.util
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("e", os.path.join(HERE, "99e_review_analyses.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
b79 = E.b79; D = E.D; HD = E.HD; OUT = E.OUT
PANEL = b79.PANEL25

def load(name):
    return pd.read_pickle(os.path.join(D, "T_%s_v6.pkl" % name))

def block(T, tag="v6"):
    m = E.metrics(T, tag)
    order = T.p_raw.values.argsort()
    rk = np.empty(len(T), int); rk[order] = np.arange(1, len(T) + 1)
    pa = T.p_adj.fillna(1.0).values
    rka = np.empty(len(T), int); rka[np.argsort(pa)] = np.arange(1, len(T) + 1)
    ex = T["ex_" + tag].values; fdr = T["fdr_adj_" + tag].values
    top50 = order[:50]; top100 = order[:100]
    m["top50_gt500_only"] = int((rka[top50] > 500).sum())
    m["top50_excluded"] = int(ex[top50].sum())
    m["top50_beyond"] = m["top50_gt500_only"] + m["top50_excluded"]
    m["top100_gt500"] = int((rka[top100] > 500).sum())
    m["median_abs_shift_top100"] = float(np.median(np.abs(rka[top100] - rk[top100])))
    m["median_adjrank_top100"] = int(np.median(rka[top100]))
    m["fdr_genes"] = list(T.index[fdr < .05])
    m["only_after_fdr_genes"] = list(T.index[(fdr < .05) & (rk > 100)])
    m["n_marker"] = int(T.is_marker.sum()); m["n_floor"] = int(((1 - T.r2_comp) < 0.01).sum())
    m["median_r2"] = float(T.r2_comp.median())
    m["n_genes"] = int(len(T))
    return m

res = {}
for name in ("lacrimal", "parotid", "conjunctiva"):
    T = load(name)
    res[name] = dict(v5=block(T, "v5"), v6=block(T, "v6"))
    print("##", name, "v6:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[name]["v6"].items() if not isinstance(v, list)})
    print("   fdr genes:", res[name]["v6"]["fdr_genes"][:12])
    print("   only-after at FDR:", res[name]["v6"]["only_after_fdr_genes"][:12])

# 唇腺：对齐已 deposited 的基因域（pkl）
pkl = pd.read_pickle(os.path.join(D, "T_labial.pkl"))
aff, meta = b79.read_sm(os.path.join(D, "GSE40568_series_matrix.txt.gz"))
lm = b79.collapse_genes(aff, b79.gpl570())
grp = pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]], index=lm.columns)
bd = E.build(lm.loc[[g for g in lm.index if g in pkl.index]], grp, "IgG4", "SS", "labial")
T = E.run(bd); T.to_pickle(os.path.join(D, "T_labial_v6.pkl"))
res["labial"] = dict(v5=block(T, "v5"), v6=block(T, "v6"))
res["labial"]["perm"] = E.perm(T, bd)
res["labial"]["ruv"] = E.ruvg(T, bd)
print("\n## labial(对齐) v6:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res["labial"]["v6"].items() if not isinstance(v, list)})
print("   fdr genes:", res["labial"]["v6"]["fdr_genes"][:12])

# 面板基因明细
print("\n== 25 面板基因 ==")
for name in ("lacrimal", "parotid", "labial", "conjunctiva"):
    T = load(name)
    rows = []
    for g in PANEL:
        if g not in T.index: continue
        r = T.loc[g]
        rows.append(dict(gene=g, d_raw=round(r.d_raw, 2), p_raw=float("%.3g" % r.p_raw), r2=round(r.r2_comp, 2),
                         d_adj=round(r.d_adj, 2), p_adj=float("%.3g" % r.p_adj),
                         why=("marker" if r.is_marker else ("floor" if r.ex_v6 else "")),
                         rk_raw=int((T.p_raw < r.p_raw).sum() + 1),
                         rk_adj=(int((T.p_adj < r.p_adj).sum()) + 1) if not r.ex_v6 else None,
                         fdr=bool(pd.notna(r.fdr_adj_v6) and r.fdr_adj_v6 < .05)))
    df = pd.DataFrame(rows).sort_values("p_adj")
    df.to_csv(os.path.join(OUT, "panel_detail_%s_v6.csv" % name), index=False, encoding="utf-8-sig")
    print("\n[%s] n=%d  p_adj<0.05=%d  FDR<0.05=%d" % (name, len(df), int((df.p_adj < .05).sum()), int(df.fdr.sum())))
    print(df.to_string(index=False))

json.dump(res, open(os.path.join(OUT, "revision_table_numbers_v6.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
pd.DataFrame({k: v["v6"] for k, v in res.items()}).T.to_csv(os.path.join(OUT, "revision_table_numbers_v6.csv"), encoding="utf-8-sig")
M = json.load(open(os.path.join(OUT, "revision_metrics_v6.json"), encoding="utf-8"))
print("\nby-dx:"); print(M["lacrimal_by_dx"])
print("\nNSOI only:", M["lacrimal_NSOIonly"])
