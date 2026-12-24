# -*- coding: utf-8 -*-
"""S19-B：五幸存基因跨三队列 meta 分析 + 固定权重复合评分的增量预测价值"""
import os, json, importlib.util, numpy as np, pandas as pd
from scipy import stats
P3=r"D:\new-chat\paradol\bioinfo\Paper3"; ROOT=r"D:\new-chat\paradol\abpp"
os.environ["DATA_ROOT"]=ROOT
REP=os.path.join(ROOT,"D_pan_gland","replication")
spec=importlib.util.spec_from_file_location("bench", r"D:\new-chat\paradol\repo\composition-gland-workflow\code\79_D_composition_benchmark.py")
bench=importlib.util.module_from_spec(spec); spec.loader.exec_module(bench)
SURV=["CPSF2","HERPUD1","KLHL9","POU6F1","XDH"]

# ---------- A. meta ----------
COH=[("GSE23117",os.path.join(P3,"T_GSE23117_v6.csv"),14),
     ("GSE127952",os.path.join(P3,"T_GSE127952_v6.csv"),14),
     ("GSE154926",os.path.join(P3,"T_GSE154926_v61.csv"),50)]
meta_rows=[]; zs={}
for name,path,n in COH:
    T=pd.read_csv(path,index_col=0)
    for g in SURV:
        if g not in T.index: continue
        r=T.loc[g]; p=float(r["p_adj"]); d=float(r["d_adj"]) if np.isfinite(r["d_adj"]) else np.nan
        if not np.isfinite(p) or not np.isfinite(d):
            meta_rows.append(dict(gene=g,cohort=name,n=n,d_adj=np.nan,p_adj=np.nan,z=np.nan)); continue
        z=stats.norm.isf(p/2)*np.sign(d)
        meta_rows.append(dict(gene=g,cohort=name,n=n,d_adj=d,p_adj=p,z=z))
        zs.setdefault(g,[]).append((z,n))
M=pd.DataFrame(meta_rows)
summ=[]
for g,vals in zs.items():
    z=np.array([v[0] for v in vals]); nn=np.array([v[1] for v in vals],float)
    k=len(z)
    zu=float(z.sum()/np.sqrt(k)); pu=float(2*stats.norm.sf(abs(zu)))
    zw=float((z*np.sqrt(nn)).sum()/np.sqrt((nn).sum())); pw=float(2*stats.norm.sf(abs(zw)))
    chi=float((z**2).sum()); pq=float(stats.chi2.sf(chi,2*k))     # Fisher 合并
    same=int((np.sign(z)==np.sign(z[0])).sum())
    summ.append(dict(gene=g,k=k,stouffer_Z=zu,p_unweighted=pu,stouffer_Z_w=zw,p_weighted=pw,
                     fisher_chi2=chi,p_fisher=pq,same_direction=f"{same}/{k}",
                     d_range="; ".join("%.2f"%v for v in [x[0] for x in vals])))
S=pd.DataFrame(summ).sort_values("p_weighted")
print(M.pivot(index="gene",columns="cohort",values=["d_adj","p_adj"]).round(3).to_string())
print(S.round(4).to_string(index=False))

# ---------- B. 固定权重复合评分：增量预测 ----------
def gpl20995():
    rows,hdr=[],None
    import gzip
    with gzip.open(os.path.join(REP,"GPL20995_family.soft.gz"),"rt",encoding="utf-8",errors="replace") as f:
        flag=False
        for ln in f:
            if ln.startswith("!platform_table_begin"):
                hdr=f.readline().rstrip("\n").split("\t"); flag=True; continue
            if ln.startswith("!platform_table_end"): break
            if flag:
                v=ln.rstrip("\n").split("\t")
                if len(v)==len(hdr): rows.append(v)
    df=pd.DataFrame(rows,columns=hdr)
    sym="GENE_NAME" if "GENE_NAME" in df.columns else "GENE_SYMBOL"
    s=df.set_index("ID")[sym].astype(str).str.strip()
    return s.where(~s.isin(["","nan","---"]))

def scores(lm):
    out={}
    for k,gs in [("acinar",bench.ACINAR["labial"]),("duct",bench.DUCT),("myoepi",bench.MYO),("immune",bench.IMM),("stroma",bench.STR)]:
        s,_=bench.zscore(lm,gs)
        if s is not None: out[k]=s
    return pd.DataFrame(out)

WT=None
tp=pd.read_pickle(os.path.join(ROOT,"D_pan_gland","T_parotid_v6.pkl"))
WT={g:float(np.sign(tp.loc[g,"d_adj"])) for g in SURV if g in tp.index}
print("panel weights",WT)

def auc(y,s):
    o=np.argsort(s); r=np.empty(len(s)); r[o]=np.arange(1,len(s)+1)
    n1=(y==1).sum(); n0=(y==0).sum()
    return float((r[y==1].sum()-n1*(n1+1)/2)/(n1*n0))

def cv_delta(X0,X1,y,rng,rep=100,k=5):
    d=[]
    for _ in range(rep):
        idx=rng.permutation(len(y)); folds=np.array_split(idx,k); a0=[];a1=[];yy=[]
        for f in folds:
            tr=np.setdiff1d(np.arange(len(y)),f)
            for X,acc in ((X0,a0),(X1,a1)):
                Z=np.column_stack([np.ones(len(tr)),X[tr]])
                beta=np.linalg.lstsq(Z,y[tr],rcond=None)[0]
                acc.append(np.column_stack([np.ones(len(f)),X[f]])@beta)
            yy.append(y[f])
        a0=np.concatenate(a0);a1=np.concatenate(a1);yf=np.concatenate(yy)
        d.append(auc(yf,a1)-auc(yf,a0))
    return float(np.mean(d)), float(np.percentile(d,2.5)), float(np.percentile(d,97.5))

rows=[]
rng=np.random.default_rng(20261224)
# GSE23117
aff,mt=bench.read_sm(os.path.join(REP,"GSE23117_series_matrix.txt.gz"))
lm=bench.collapse_genes(aff,bench.gpl570())
ds=pd.Series([v.split(":",1)[1].strip() for v in [r for r in mt["char"] if r[0].lower().startswith("disease status")][0]],index=lm.columns)
keep=((ds=="non-SS control")|(ds.str.contains("SS")&~ds.str.contains("non-SS")&~ds.str.contains("control gland"))).values
lm=lm.loc[:,keep]; y=(~(ds[keep]=="non-SS control")).astype(float).values
C=scores(lm); C=(C-C.mean())/C.std()
z5=lm.loc[[g for g in SURV if g in lm.index]]; z5=z5.sub(z5.mean(axis=1),axis=0).div(z5.std(axis=1),axis=0)
P=sum(WT[g]*z5.loc[g] for g in z5.index)/len(z5)
X0=C.values; X1=np.column_stack([X0,P.values])
m,lo,hi=cv_delta(X0,X1,y,rng)
rows.append(dict(cohort="GSE23117",n=int(len(y)),n1=int(y.sum()),auc_comp=auc(y,np.column_stack([np.ones(len(y)),X0])@np.linalg.lstsq(np.column_stack([np.ones(len(y)),X0]),y,rcond=None)[0]),
                 auc_panel=auc(y,P.values),delta=m,lo=lo,hi=hi,p_panel=float(stats.mannwhitneyu(P[y==1],P[y==0]).pvalue)))
print(rows[-1])
# GSE127952
df,mt=bench.read_sm(os.path.join(REP,"GSE127952_series_matrix.txt.gz"))
lmb=bench.collapse_genes(df,gpl20995())
grp=pd.Series(["pSS" if t.lower().startswith("pss") else "HV" for t in mt["title"]],index=lmb.columns)
y=(grp=="pSS").astype(float).values
C=scores(lmb); C=(C-C.mean())/C.std()
z5=lmb.loc[[g for g in SURV if g in lmb.index]]; z5=z5.sub(z5.mean(axis=1),axis=0).div(z5.std(axis=1),axis=0)
P=sum(WT[g]*z5.loc[g] for g in z5.index)/len(z5)
X0=C.values; X1=np.column_stack([X0,P.values])
m,lo,hi=cv_delta(X0,X1,y,rng)
rows.append(dict(cohort="GSE127952",n=int(len(y)),n1=int(y.sum()),auc_comp=auc(y,np.column_stack([np.ones(len(y)),X0])@np.linalg.lstsq(np.column_stack([np.ones(len(y)),X0]),y,rcond=None)[0]),
                 auc_panel=auc(y,P.values),delta=m,lo=lo,hi=hi,p_panel=float(stats.mannwhitneyu(P[y==1],P[y==0]).pvalue)))
print(rows[-1])
pd.DataFrame(rows).to_csv(os.path.join(P3,"survivor_increment_auc.csv"),index=False)
M.to_csv(os.path.join(P3,"survivor_meta_long.csv"),index=False)
S.to_csv(os.path.join(P3,"survivor_meta_summary.csv"),index=False)
json.dump(dict(meta=S.to_dict("records"),increment=rows,weights=WT),
          open(os.path.join(P3,"survivor_meta_v63.json"),"w",encoding="utf-8"),ensure_ascii=False,indent=1)
print("saved")



