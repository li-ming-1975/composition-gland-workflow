# -*- coding: utf-8 -*-
"""S19-A：参考基反卷积（同器官单细胞签名 + NNLS）与跨腺体迁移检验"""
import os, json, importlib.util, numpy as np, pandas as pd
from scipy import stats
from scipy.optimize import nnls
P3=r"D:\new-chat\paradol\bioinfo\Paper3"; ROOT=r"D:\new-chat\paradol\abpp"
os.environ["DATA_ROOT"]=ROOT
spec=importlib.util.spec_from_file_location("m79", r"D:\new-chat\paradol\repo\composition-gland-workflow\code\79_D_composition_benchmark.py")
m79=importlib.util.module_from_spec(spec); spec.loader.exec_module(m79)
SC=os.path.join(ROOT,"human_data","GSE164403")
X=pd.read_csv(os.path.join(SC,"GSE164403_tissuecells.csv.gz"),index_col=0)
X.index=[i.split("__")[0] for i in X.index]; X=X.groupby(level=0).sum()
meta=pd.read_csv(os.path.join(SC,"GSE164403_metadataTissue.csv.gz"),index_col=0).set_index("CellName")
X=X.loc[:,meta.index]
MK={"acinar":["LCN1","LACRT","PRR4","SCGB2A1","SCGB1D1","ZG16B","DCD","LTF","LCN2","CST4","CST1","PIP"],
 "duct":["KRT7","KRT19","KRT8","KRT18","KRT15","PIGR","DMBT1","SLC4A4","KRT23"],
 "myoepi":["ACTA2","TAGLN","MYL9","CNN1","KRT5","KRT14","TP63","MYH11"],
 "immune":["PTPRC","CD3D","CD2","CD79A","MS4A1","MZB1","JCHAIN","CD14","C1QA","TYROBP","CD52"],
 "endothel":["PECAM1","VWF","CDH5","CLDN5","EGFL7"],
 "fibro":["COL1A1","COL1A2","DCN","LUM","PDGFRA","PDGFRB","FBLN1","COL3A1"]}
ct=["acinar","duct","myoepi","immune","endothel","fibro"]
cpy=X.div(X.sum(axis=0),axis=1)*1e4; lg=np.log1p(cpy)
S=pd.DataFrame({k: lg.loc[g].sub(lg.loc[g].mean(axis=1),axis=0).div(lg.loc[g].std(axis=1).replace(0,np.nan),axis=0).mean(axis=0) for k,g in MK.items()})
lab=S.idxmax(axis=1).where(S.max(axis=1)>0.2,"unassigned")
clusters={k:int((lab==k).sum()) for k in ct}; clusters["unassigned"]=int((lab=="unassigned").sum())
sig={}
for k in ct:
    sub=X.loc[:,lab.index[lab==k]]; m=sub.sum(axis=1); sig[k]=np.log1p(m/m.sum()*1e6)
sig=pd.DataFrame(sig)

def fractions(lm):
    genes=[g for g in sig.index if g in lm.index]
    A=sig.loc[genes].values.astype(float); A=A-A.mean(axis=0,keepdims=True)
    M=lm.loc[genes]; M=M.sub(M.mean(axis=1),axis=0)
    W=[]
    for j in range(M.shape[1]):
        w,_=nnls(A,M.values[:,j].astype(float))
        W.append(w/w.sum() if w.sum()>0 else np.full(len(ct),1/len(ct)))
    return pd.DataFrame(W,columns=ct,index=lm.columns), len(genes)

out={}
# --- 泪腺（同器官） ---
aff,mt=m79.read_sm(os.path.join(ROOT,"human_data","GSE105149","GSE105149_series_matrix.txt.gz"))
lm=m79.collapse_genes(aff,m79.gpl570())
diag=None
for row in mt["char"]:
    if row[0].lower().startswith("diagnosis"): diag=pd.Series([v.split(":",1)[1].strip() for v in row],index=lm.columns)
grp=pd.Series(np.where(diag.str.lower().str.contains("normal"),"Normal","Inflamed"),index=lm.columns)
F,nsh=fractions(lm)
ac,_=m79.zscore(lm,m79.ACINAR["lacrimal"])
rho=float(stats.spearmanr(ac,F["acinar"]).correlation)
mw=stats.mannwhitneyu(F.loc[grp=="Inflamed","acinar"],F.loc[grp=="Normal","acinar"])
X1=np.column_stack([np.ones(len(F))]+[F[c].values for c in ct])
yb=(grp=="Inflamed").astype(float).values
X2=np.column_stack([X1,yb]); Xg=np.column_stack([np.ones(len(F)),yb])
rows=[]
for g in lm.index:
    v=lm.loc[g].values.astype(float)
    if np.isnan(v).any() or v.std(ddof=1)==0: continue
    v=(v-v.mean())/v.std(ddof=1)
    b0,t0,p0=m79.fit_t(Xg,v,1); b1,t1,p1=m79.fit_t(X2,v,X2.shape[1]-1)
    sse=float(((v-X1@np.linalg.lstsq(X1,v,rcond=None)[0])**2).sum())
    r2=1-sse/float(((v-v.mean())**2).sum())
    if r2>0.8: p1=np.nan
    rows.append((g,b0,p0,r2,b1,p1))
T=pd.DataFrame(rows,columns=["gene","d_raw","p_raw","r2_ref","d_adj_ref","p_adj_ref"]).set_index("gene")
T["fdr_raw"]=stats.false_discovery_control(T.p_raw.clip(1e-300,1).values)
ok=T.p_adj_ref.notna()
T.loc[ok,"fdr_adj_ref"]=stats.false_discovery_control(T.loc[ok,"p_adj_ref"].clip(1e-300,1).values)
T.to_csv(os.path.join(P3,"refdeconv_lacrimal_GSE105149.csv"))
F.to_csv(os.path.join(P3,"refdeconv_fractions_lacrimal.csv"))
out["lacrimal_sameorgan"]=dict(n=int(len(F)), shared_genes=int(nsh), rho_acinar=rho,
    acinar_inflamed=float(F.loc[grp=="Inflamed","acinar"].mean()),
    acinar_normal=float(F.loc[grp=="Normal","acinar"].mean()),
    mw_p=float(mw.pvalue), median_r2=float(T.r2_ref.median()),
    n_p05_raw=int((T.p_raw<.05).sum()), n_p05_ref=int((T.loc[ok,"p_adj_ref"]<.05).sum()),
    n_fdr_raw=int((T.fdr_raw<.05).sum()), n_fdr_ref=int((T.loc[ok,"fdr_adj_ref"]<.05).sum()),
    top100_survive=float((T.head(100).p_adj_ref<.05).mean()),
    frac_zero_acinar=int((F["acinar"]<1e-6).sum()))
print("lacrimal:", json.dumps(out["lacrimal_sameorgan"], ensure_ascii=False))

# --- 腮腺（跨腺体迁移，预期失败） ---
aff,mt=m79.read_sm(os.path.join(ROOT,"D_pan_gland","GSE40611_series_matrix.txt.gz"))
lm2=m79.collapse_genes(aff,m79.gpl570())
F2,_=fractions(lm2)
ac2,_=m79.zscore(lm2,m79.ACINAR["parotid"])
out["parotid_transfer"]=dict(n=int(len(F2)),
    frac_zero_acinar=int((F2["acinar"]<0.01).sum()),
    acinar_median=float(F2["acinar"].median()), duct_median=float(F2["duct"].median()),
    immune_median=float(F2["immune"].median()),
    rho_acinar=float(stats.spearmanr(ac2,F2["acinar"]).correlation))
print("parotid transfer:", json.dumps(out["parotid_transfer"], ensure_ascii=False))
json.dump(dict(cells=int(X.shape[1]), donors=int(meta.PatientNumber.nunique()), clusters=clusters,
               signature_genes=int(sig.shape[0]), **out),
          open(os.path.join(P3,"refdeconv_v63.json"),"w",encoding="utf-8"), ensure_ascii=False, indent=1)
print("saved")
