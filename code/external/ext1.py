# -*- coding: utf-8 -*-
"""外部样例：结肠黏膜 UC vs 对照（GSE16879），EPIC 七型公开参考，算组成通道"""
import gzip, json, os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import nnls

OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
EXT = os.path.join(OUT, "ext")

# ---------- 1 系列矩阵 ----------
pre = []
with gzip.open(os.path.join(EXT, "GSE16879_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        pre.append(line.rstrip("\n"))
        if line.startswith("!series_matrix_table_begin"):
            break
meta = {}
for line in pre:
    if line.startswith("!Sample_"):
        key, _, rest = line.partition("\t")
        meta.setdefault(key, []).append([v.strip('"') for v in rest.split("\t")])
titles = meta["!Sample_title"][0]
disease = [d.replace("disease: ", "") for d in meta["!Sample_characteristics_ch1"][1]]
treat = [t.replace("before or after first infliximab treatment: ", "")
         for t in meta["!Sample_characteristics_ch1"][3]]

body = pd.read_csv(os.path.join(EXT, "GSE16879_series_matrix.txt.gz"), sep="\t",
                   comment="!", index_col=0, low_memory=False)
acc = meta.get("!Sample_geo_accession", [None])[0]
assert acc is None or list(body.columns) == acc, "列顺序与样本表不一致"
print("matrix", body.shape, "range", float(np.nanmin(body.values)), float(np.nanmax(body.values)))

grp = np.array([0 if d == "Control" else (1 if (d == "UC" and t.lower().startswith("before")) else -1)
                for d, t in zip(disease, treat)])
print("control", int((grp == 0).sum()), "UC baseline", int((grp == 1).sum()))
keep = grp >= 0
X = body.values[:, keep].astype(float)
g = grp[keep]
# 缺失值：按探针行中位数补，整行为空的丢掉
med = np.nanmedian(X, axis=1)
bad = ~np.isfinite(med)
print("all-nan probes dropped", int(bad.sum()))
X, body = X[~bad], body.loc[~bad]
med = med[~bad]
nan = ~np.isfinite(X)
X[nan] = np.take(med, np.where(nan)[0])
print("nan filled", int(nan.sum()))
if np.nanmax(X) > 100:
    X = np.log2(np.clip(X, 1, None))


def qnorm(a):
    n = a.shape[0]
    r = np.argsort(np.argsort(a, axis=0), axis=0).astype(float)
    ref = np.sort(a, axis=0).mean(axis=1)
    idx = np.clip(np.round(r).astype(int), 0, n - 1)
    return ref[idx]


X = qnorm(X)

# ---------- 2 探针注释 ----------
mapping, sym_col, header = {}, None, None
with gzip.open(os.path.join(EXT, "GPL570.annot.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("ID\t"):
            header = line.rstrip("\n").split("\t")
            sym_col = header.index("Gene symbol")
            continue
        if line.startswith("!platform_table_end"):
            break
        if header is None:
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= sym_col:
            continue
        s = parts[sym_col].split("///")[0].strip()
        if s and s != "---":
            mapping[parts[0]] = s
print("probe->symbol", len(mapping))

df = pd.DataFrame(X, index=body.index)
df["sym"] = [mapping.get(p) for p in body.index]
df = df.dropna(subset=["sym"])
df["m"] = df.iloc[:, :-1].mean(axis=1)
df = df.sort_values("m", ascending=False).drop_duplicates("sym")
E = df.drop(columns=["m", "sym"])
E.index = df["sym"].values.astype(str)
print("gene level", E.shape)

# ---------- 3 差异表达 ----------
a, b = E.values[:, g == 1], E.values[:, g == 0]
t, p = stats.ttest_ind(a, b, axis=1, equal_var=False)
lfc = a.mean(axis=1) - b.mean(axis=1)
try:
    from statsmodels.stats.multitest import multipletests
    q = multipletests(p, method="fdr_bh")[1]
except Exception:
    o = np.argsort(p)
    q = np.empty_like(p)
    q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]
    q = np.clip(q, 0, 1)
print("FDR<0.05 raw", int((q < 0.05).sum()), "nominal", int((p < 0.05).sum()), "of", len(p))

# ---------- 4 参考矩阵与 NNLS ----------
ref = pd.read_csv(os.path.join(EXT, "EPIC_TRef_profiles.csv"), index_col=0)
ref.index = ref.index.astype(str)
common = [x for x in ref.index if x in E.index]
print("ref genes", ref.shape, "overlap", len(common))
R = ref.loc[common]
Rc = R.div(R.sum(axis=0), axis=1) * 1e6          # 每型归一到 CPM

Y = E.loc[common]
Yc = Y.sub(Y.mean(axis=1), axis=0)
Rz = Rc.sub(Rc.mean(axis=1), axis=0)
A = Rz.values
fracs = []
for j in range(Yc.shape[1]):
    y = Yc.values[:, j]
    w, _ = nnls(A, y)
    s = w.sum()
    fracs.append(w / s if s > 0 else w)
F = pd.DataFrame(np.array(fracs), index=Y.columns, columns=Rc.columns)
F["otherCells"] = 0.0
print(F.mean().round(3).to_dict())

f_case = F.values[g == 1].mean(axis=0)
f_ctrl = F.values[g == 0].mean(axis=0)
comp_rows = []
for k, c in enumerate(F.columns[:-1]):
    u = stats.mannwhitneyu(F.values[g == 1, k], F.values[g == 0, k])
    comp_rows.append(dict(cell=c, case=round(float(f_case[k]), 4), ctrl=round(float(f_ctrl[k]), 4),
                          p=round(float(u.pvalue), 4)))
print(pd.DataFrame(comp_rows).to_string(index=False))

# ---------- 5 组成通道 ----------
num = (Rc.values * f_case[:-1]).sum(axis=1)
den = (Rc.values * f_ctrl[:-1]).sum(axis=1)
ok = den > 1e-6
Lam = pd.Series(np.where(ok, num / np.where(ok, den, 1), np.nan), index=Rc.index)
Lam = Lam.replace([np.inf, -np.inf], np.nan).dropna()
obs = pd.Series(lfc, index=E.index).loc[Lam.index]
Pr = pd.Series(p, index=E.index).loc[Lam.index]

top = Pr.nsmallest(100).index
d = pd.DataFrame({"gene": top, "obs_log2fc": obs.loc[top].values,
                  "comp_ratio": Lam.loc[top].values, "p": Pr.loc[top].values})
d["comp_log2"] = np.log2(d["comp_ratio"])
d["same_dir"] = np.sign(d["obs_log2fc"]) == np.sign(d["comp_log2"])
inband = (d["comp_ratio"] >= 0.8) & (d["comp_ratio"] <= 1.25)
d["compo_in_band"] = inband
d["explained"] = d["comp_log2"].abs() >= d["obs_log2fc"].abs() * 0.8

res = dict(
    n_case=int((g == 1).sum()), n_ctrl=int((g == 0).sum()),
    genes=int(len(p)), fdr_raw=int((q < 0.05).sum()), nominal_raw=int((p < 0.05).sum()),
    composition=comp_rows,
    lam_min=float(Lam.min()), lam_max=float(Lam.max()),
    top100_same_dir=int(d["same_dir"].sum()),
    top100_in_band=int(inband.sum()),
    top100_out_band=int((~inband).sum()),
    top100_comp_ge_80pct=int(d["explained"].sum()),
    corr_obs_comp=float(np.corrcoef(obs.values, np.log2(Lam.values))[0, 1]),
    top100_head=d.head(12).round(3).to_dict("records"),
)
print(json.dumps({k: v for k, v in res.items() if k != "top100_head"}, indent=1, ensure_ascii=False))
json.dump(res, open(os.path.join(OUT, "external_colon_uc.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
F.to_csv(os.path.join(OUT, "external_colon_uc_fractions.csv"))
d.to_csv(os.path.join(OUT, "external_colon_uc_top100.csv"), index=False)
