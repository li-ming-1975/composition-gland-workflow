# -*- coding: utf-8 -*-
import os, json
import numpy as np, pandas as pd
from scipy import stats
P3=r"D:\new-chat\paradol\bioinfo\Paper3"
pb=pd.read_pickle(os.path.join(P3,"GSE272409_pseudobulk_bydonor.pkl"))
qc=pd.read_csv(os.path.join(P3,"GSE272409_qc_bydonor.csv"))
TG=["CPSF2","HERPUD1","KLHL9","POU6F1","XDH"]
cols=list(pb.columns)
def grp(c): return c.rsplit("_",2)[1]
def comp(c): return c.rsplit("_",2)[2]
epi=[c for c in cols if comp(c)=="epithelium"]; imm=[c for c in cols if comp(c)=="immune"]
sj=[c for c in epi if grp(c)=="SjD"]; si=[c for c in epi if grp(c)=="SICCA"]
res=[]
for lab,cs in [("epithelium",epi),("immune",imm)]:
    A=[c for c in cs if grp(c)=="SjD"]; B=[c for c in cs if grp(c)=="SICCA"]
    for t in TG:
        a=pb.loc[t,A].values.astype(float); b=pb.loc[t,B].values.astype(float)
        tt=stats.ttest_ind(a,b,equal_var=False)
        sp=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
        mde=2.8*sp*np.sqrt(1/len(a)+1/len(b))
        res.append(dict(compartment=lab,gene=t,n_SjD=len(A),n_control=len(B),SjD_log=float(a.mean()),
                        control_log=float(b.mean()),delta=float(a.mean()-b.mean()),t=float(tt.statistic),
                        p=float(tt.pvalue),MDE80=float(mde),linear_ratio=float(np.exp(a.mean()-b.mean()))))
R=pd.DataFrame(res); R.to_csv(os.path.join(P3,"GSE272409_target_case_control.csv"),index=False)
print(R.round(3).to_string(index=False))
# 全基因背景（上皮）
A=[c for c in epi if grp(c)=="SjD"]; B=[c for c in epi if grp(c)=="SICCA"]
X=pb[A].values.astype(float); Y=pb[B].values.astype(float)
ok=(X.mean(1)>0.1)|(Y.mean(1)>0.1)
pv=stats.ttest_ind(X[ok],Y[ok],axis=1,equal_var=False).pvalue
d=X.mean(1)-Y.mean(1)
bg=pd.DataFrame(dict(gene=pb.index[ok],delta=d[ok],p=pv)); bg["pct"]=bg.p.rank(pct=True)
bg.to_csv(os.path.join(P3,"GSE272409_epi_all_genes.csv"),index=False)
print("\n全基因 n=%d  p<0.05 占比 %.3f  |delta|>0.5 占比 %.3f"%(len(bg),(bg.p<0.05).mean(),(bg.delta.abs()>0.5).mean()))
print(bg[bg.gene.isin(TG)].round(4).to_string(index=False))
# 组成
qc["acinar_frac"]=qc.acinar/qc.kept; qc["immune_frac"]=qc.immune/qc.kept; qc["epi_frac"]=qc.epithelium/qc.kept
for v in ["acinar_frac","epi_frac","immune_frac"]:
    a=qc.loc[qc.group=="SjD",v]; b=qc.loc[qc.group=="SICCA",v]
    print("%-12s SjD %.3f (%.2f-%.2f)  control %.3f (%.2f-%.2f)  MW p=%.3f"%(v,a.mean(),a.min(),a.max(),b.mean(),b.min(),b.max(),stats.mannwhitneyu(a,b).pvalue))
print("\n细胞数合计 %d，去除后保留 %d"%(qc.cells.sum(),qc.kept.sum()))

