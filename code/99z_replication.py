# -*- coding: utf-8 -*-
"""独立队列复制：GSE23117（GPL570, 小唾液腺 SS vs 非SS对照）
   GSE127952（Agilent, 小唾液腺 pSS vs 健康志愿者）
   同一五室评分模型与 v6 剔除规则；检查腮腺 5 个幸存基因。"""
import os, gzip, importlib.util, json
import numpy as np, pandas as pd
from scipy import stats
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("bench", os.path.join(HERE,"79_D_composition_benchmark.py"))
bench=importlib.util.module_from_spec(spec); spec.loader.exec_module(bench)
ROOT=os.environ.get("DATA_ROOT", r"D:\new-chat\paradol\abpp")
OUT=os.environ.get("OUT_DIR", HERE)
REP=os.path.join(ROOT,"D_pan_gland","replication")
MARK=set()
for g in bench.ACINAR: MARK|=set(bench.ACINAR[g])
MARK|=set(bench.DUCT)|set(bench.MYO)|set(bench.IMM)|set(bench.STR)

SURV=["CPSF2","HERPUD1","KLHL9","POU6F1","XDH"]
PAROTID_ADJ={"CPSF2":None,"HERPUD1":None,"KLHL9":None,"POU6F1":None,"XDH":None}
try:
    t=pd.read_pickle(os.path.join(ROOT,"D_pan_gland","T_parotid_v6.pkl"))
    t=t.reset_index()
    gcol=[c for c in t.columns if c.lower() in ("gene","index")][0]
    PAROTID_ADJ={r[gcol]:(r["d_adj"],r["p_adj"],r["fdr_adj_v6"]) for _,r in t.iterrows() if r[gcol] in SURV}
    print("parotid ref loaded",len(PAROTID_ADJ))
except Exception as e:
    print("parotid ref missing",e)

def gpl20995():
    rows, header = [], None
    p=os.path.join(REP,"GPL20995_family.soft.gz")
    with gzip.open(p,"rt",encoding="utf-8",errors="replace") as f:
        flag=False
        for ln in f:
            if ln.startswith("!platform_table_begin"):
                header=f.readline().rstrip("\n").split("\t"); flag=True; continue
            if ln.startswith("!platform_table_end"): break
            if flag:
                v=ln.rstrip("\n").split("\t")
                if len(v)==len(header): rows.append(v)
    df=pd.DataFrame(rows,columns=header)
    sym="GENE_NAME" if "GENE_NAME" in df.columns else "GENE_SYMBOL"
    s=df.set_index("ID")[sym].astype(str).str.strip()
    return s.where(~s.isin(["","nan","---"]))

def model(logmat, ybin, label):
    comps={}
    for k,genes in [("acinar",bench.ACINAR["labial"]),("duct",bench.DUCT),("myoepi",bench.MYO),("immune",bench.IMM),("stroma",bench.STR)]:
        s,_=bench.zscore(logmat,genes)
        if s is not None: comps[k]=s
    C=pd.DataFrame(comps)
    n=len(ybin)
    X1=np.column_stack([np.ones(n),C.values]); X2=np.column_stack([X1,ybin]); Xg=np.column_stack([np.ones(n),ybin])
    rows=[]
    for g in logmat.index:
        v=logmat.loc[g].values.astype(float)
        if np.isnan(v).any() or v.std(ddof=1)==0: continue
        v=(v-v.mean())/v.std(ddof=1)
        b0,t0,p0=bench.fit_t(Xg,v,1); b1,t1,p1=bench.fit_t(X2,v,X2.shape[1]-1)
        sse1=float(((v-X2@np.linalg.lstsq(X2,v,rcond=None)[0])**2).sum())
        sst=float(((v-v.mean())**2).sum())
        if sst<=1e-12: continue
        if (g in MARK) or (sse1/sst<0.01): b1,p1=np.nan,np.nan
        rows.append((g,b0,p0,b1,p1))
    T=pd.DataFrame(rows,columns=["gene","d_raw","p_raw","d_adj","p_adj"]).set_index("gene")
    T["fdr_raw"]=stats.false_discovery_control(T.p_raw.clip(1e-300,1).values)
    ok=T.p_adj.notna()
    T.loc[ok,"fdr_adj"]=stats.false_discovery_control(T.loc[ok,"p_adj"].clip(1e-300,1).values)
    T=T.sort_values("p_raw")
    res=dict(cohort=label,n_sample=n,n_gene=int(len(T)),n_tested=int(ok.sum()),n_excluded=int((~ok).sum()),
             fdr_raw=int((T.fdr_raw<.05).sum()),fdr_adj=int((T.loc[ok,"fdr_adj"]<.05).sum()),
             p05_raw=int((T.p_raw<.05).sum()),p05_adj=int((T.loc[ok,"p_adj"]<.05).sum()),
             p05_adj_pct=float((T.loc[ok,"p_adj"]<.05).mean()*100),
             top100=float(((T.head(100).p_adj.fillna(1))<.05).sum())/100,
             rho_rank=float(stats.spearmanr(T.d_raw.abs(),T.d_adj.abs(),nan_policy="omit").correlation),
             med_r2=None)
    surv={}
    for g in SURV:
        if g in T.index:
            r=T.loc[g]; surv[g]=dict(d_raw=float(r.d_raw),p_raw=float(r.p_raw),d_adj=float(r.d_adj) if np.isfinite(r.d_adj) else None,
                                     p_adj=float(r.p_adj) if np.isfinite(r.p_adj) else None,
                                     fdr_adj=float(r.fdr_adj) if np.isfinite(r.get("fdr_adj",np.nan)) else None,
                                     marker=g in MARK)
    res["survivors"]=surv
    return res,T

out={}
# ---- A: GSE23117 (GPL570)
aff,meta=bench.read_sm(os.path.join(REP,"GSE23117_series_matrix.txt.gz"))
lm=bench.collapse_genes(aff,bench.gpl570())
ds=[r for r in meta["char"] if r[0].lower().startswith("disease status")][0]
ds=pd.Series([v.split(":",1)[1].strip() for v in ds],index=lm.columns)
keep=((ds=="non-SS control")|(ds.str.contains("SS")&~ds.str.contains("non-SS")&~ds.str.contains("control gland")))
lm2=lm.loc[:,keep.values]; y=(ds[keep]=="non-SS control").astype(float).values  # 1=control? set disease=1
y=(~ (ds[keep]=="non-SS control")).astype(float).values
print("GSE23117 groups:",ds[keep].value_counts().to_dict())
rA,TA=model(lm2,y,"GSE23117_minor_SSvsControl")
TA.reset_index().to_csv(os.path.join(OUT,"T_GSE23117_v6.csv"),index=False)
out["GSE23117"]=rA
print(json.dumps({k:v for k,v in rA.items() if k!="survivors"},indent=1,ensure_ascii=False))
print(pd.DataFrame(rA["survivors"]).T.round(4))

# ---- B: GSE127952 (Agilent)
df,meta=bench.read_sm(os.path.join(REP,"GSE127952_series_matrix.txt.gz"))
sym=gpl20995()
lmb=bench.collapse_genes(df,sym)
grp=pd.Series(["pSS" if t.lower().startswith("pss") else "HV" for t in meta["title"]],index=lmb.columns)
y=(grp=="pSS").astype(float).values
print("GSE127952 groups:",grp.value_counts().to_dict())
rB,TB=model(lmb,y,"GSE127952_minor_pSSvsHV")
TB.reset_index().to_csv(os.path.join(OUT,"T_GSE127952_v6.csv"),index=False)
out["GSE127952"]=rB
print(json.dumps({k:v for k,v in rB.items() if k!="survivors"},indent=1,ensure_ascii=False))
print(pd.DataFrame(rB["survivors"]).T.round(4))

out["parotid_reference"]={k:(None if v is None else [float(v[0]) if v[0] is not None else None,
                                                      float(v[1]) if v[1] is not None else None,
                                                      float(v[2]) if v[2] is not None else None]) for k,v in PAROTID_ADJ.items()}
json.dump(out,open(os.path.join(OUT,"replication_results_v6.json"),"w",encoding="utf-8"),indent=1,ensure_ascii=False)
print("saved")

