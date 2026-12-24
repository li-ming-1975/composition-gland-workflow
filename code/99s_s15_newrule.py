# -*- coding: utf-8 -*-
"""按 v6 剔除规则与全分母口径重算 S15 对照臂（泪腺/腮腺/唇腺）"""
import os, importlib.util
import numpy as np, pandas as pd
from scipy import stats
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location("m99c", os.path.join(HERE,"99c_D_method_comparison.py"))
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
bench=m.bench
MARK=set()
for g in bench.ACINAR: MARK|=set(bench.ACINAR[g])
MARK|=set(bench.DUCT)|set(bench.MYO)|set(bench.IMM)|set(bench.STR)
print("marker union",len(MARK))

def run_cov(logmat, ybin, Cov, label):
    n=len(ybin); X1=np.column_stack([np.ones(n),Cov.values]); X2=np.column_stack([X1,ybin]); Xg=np.column_stack([np.ones(n),ybin])
    rows=[]
    for g in logmat.index:
        vv=logmat.loc[g].values.astype(float)
        if np.isnan(vv).any() or vv.std(ddof=1)==0: continue
        vv=(vv-vv.mean())/vv.std(ddof=1)
        b0,t0,p0=bench.fit_t(Xg,vv,1); b1,t1,p1=bench.fit_t(X2,vv,X2.shape[1]-1)
        sse0=float(((vv-X1@np.linalg.lstsq(X1,vv,rcond=None)[0])**2).sum())
        sse1=float(((vv-X2@np.linalg.lstsq(X2,vv,rcond=None)[0])**2).sum())
        sst=float(((vv-vv.mean())**2).sum())
        if not np.isfinite(sst) or sst<=1e-12: continue
        if (g in MARK) or (sse1/sst<0.01): b1,p1=np.nan,np.nan
        rows.append((g,b0,p0,1-sse0/sst,b1,p1))
    T=pd.DataFrame(rows,columns=["gene","d_raw","p_raw","r2","d_adj","p_adj"]).set_index("gene")
    T["fdr_raw"]=stats.false_discovery_control(T.p_raw.clip(1e-300,1).values)
    ok=T.p_adj.notna(); T.loc[ok,"fdr_adj"]=stats.false_discovery_control(T.loc[ok,"p_adj"].clip(1e-300,1).values)
    T=T.sort_values("p_raw")
    sig=T[(T.p_raw<.05).values & ok.values]
    shrink=float((sig.d_raw.abs()/(sig.d_adj.abs()+1e-6)).median()) if len(sig)>10 else np.nan
    surv={N: float(((T.head(N).p_adj.fillna(1))<.05).sum())/N for N in (100,500)}
    return dict(covariate_set=label,n_cov=Cov.shape[1],n_tested=int(ok.sum()),n_excluded=int((~ok).sum()),
                median_r2=float(T.r2.median()),fdr_raw=int((T.fdr_raw<.05).sum()),
                fdr_adj=int((T.loc[ok,"fdr_adj"]<.05).sum()),top100=surv[100],top500=surv[500],
                shrink=shrink,rho_rank=float(stats.spearmanr(T.d_raw.abs(),T.d_adj.abs(),nan_policy="omit").correlation)),T

m.run_cov=run_cov
D=os.path.join(os.environ["DATA_ROOT"],"D_pan_gland"); H=os.path.join(os.environ["DATA_ROOT"],"human_data")
allres=[]; detail={}
aff,meta=bench.read_sm(os.path.join(H,"GSE105149","GSE105149_series_matrix.txt.gz"))
lm=bench.collapse_genes(aff,bench.gpl570())
diag=[r for r in meta["char"] if r[0].lower().startswith("diagnosis")][0]
diag=pd.Series([v.split(":",1)[1].strip() for v in diag],index=lm.columns)
grp=pd.Series(np.where(diag.str.lower().str.contains("normal"),"Normal","Inflamed"),index=lm.columns)
detail["lacrimal"]=(lm,grp,"Inflamed","Normal","lacrimal")
aff,meta=bench.read_sm(os.path.join(D,"GSE40611_series_matrix.txt.gz")); lm=bench.collapse_genes(aff,bench.gpl570())
grp=pd.Series(["pSS" if ("patient" in t.lower() or "sjogren" in t.lower()) else "Control" for t in meta["title"]],index=lm.columns)
detail["parotid"]=(lm,grp,"pSS","Control","parotid")
aff,meta=bench.read_sm(os.path.join(D,"GSE40568_series_matrix.txt.gz")); lm=bench.collapse_genes(aff,bench.gpl570())
grp=pd.Series(["IgG4" if "igg4" in t.lower() else "SS" for t in meta["title"]],index=lm.columns)
detail["labial"]=(lm,grp,"IgG4","SS","labial")
for k,(lm,grp,dis,ctl,gland) in detail.items():
    R=m.one.__wrapped__ if hasattr(m.one,"__wrapped__") else None
    res=m.one(k.upper()+"_"+("GSE105149" if k=="lacrimal" else ("GSE40611" if k=="parotid" else "GSE40568")),lm,grp,dis,ctl,gland)
    allres.append(res[0])
A=pd.concat(allres,ignore_index=True)
A.to_csv(os.path.join(os.environ["OUT_DIR"],"method_comparison_v6.csv"),index=False)
print(A.round(3).to_string(index=False))
