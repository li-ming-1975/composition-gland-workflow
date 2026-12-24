import os, pandas as pd
from openpyxl import load_workbook
OUT=r"D:\new-chat\paradol\bioinfo\Paper3"
src=os.path.join(OUT,"Supplementary_Table_S15_comparator_adjustment.xlsx")
A=pd.read_csv(os.path.join(OUT,"method_comparison_v6.csv"))
A["dataset"]=A["dataset"].str.capitalize().str.replace("_GSE"," (GSE",regex=False).str.replace("Lacrimal","lacrimal").str.replace("Parotid","parotid").str.replace("Labial","labial")
A["dataset"]=A["dataset"]+" )"
A["dataset"]=A["dataset"].str.replace(" )",")")
B=pd.read_excel(src,sheet_name="B_axis_vs_scores")
C=pd.read_excel(src,sheet_name="C_histology")
notes=[
("项目","说明"),
("A 表：同一指标下的四类协变量（v6 口径）","每套协变量在同一矩阵、同一模型（2.4 节）下运行；剔除规则为 v6：基因本身属五套标记之一，或残差方差占总方差不足 1%。top100/top500 为 crude 前 100/500 基因在调整后 FDR<0.05 的比例，分母固定为 100/500，未检验者计失败。shrink=显著基因 |d_raw|/|d_adj| 中位数；rho_rank=crude 与调整后 |d| 的秩相关。"),
("B 表：协变量与五室评分的 Spearman 相关","PCA 取 2000 个高变基因的前三主成分；SV 取残差矩阵前三个与分组 |r|<0.2 的奇异向量并正交化。列 n_comp_abs_r_gt_0.4 为 |rho|>0.4 的室数。该表只依赖协变量构造，与剔除规则无关。"),
("C 表：有组织学标注的腮腺系列（GSE173808）","114 例 pSS 腮腺，111 例有实测 %CD45。raw counts 转 log2(CPM+1)；PC1–PC3 取 2000 个高变基因。"),
("样本数","泪腺 49、腮腺 49、唇腺 13（本表三套 array 数据）；结膜 37 仅免疫评分，未纳入本表。校准集 114，其中 111 例有 %CD45。"),
("对照臂定义","五室评分（本方法）；PC1-3 / PC1；SV1-3 / SV1；仅免疫评分。"),
("与参考型方法的关系","CIBERSORTx、EPIC、xCell 未运行：本工作环境内无泪腺、唇腺、结膜的匹配 signature matrix。本表只回答“无参考条件下的替代协变量哪个更接近真实组成”，不构成与参考型方法的优劣比较。"),
("脚本","code/99c_D_method_comparison.py（原始实现）、code/99s_s15_newrule.py（v6 剔除规则与全分母口径重算，本表 A 即其输出 method_comparison_v6.csv）；PCA/SVD 为确定性计算，无随机种子。"),
("唇腺的一处边界","唇腺五室评分的 FDR<0.05 计数在 BH 边界上：主分析返回 1（LDHD），本表重算返回 0。两种实现只差排序并列的处理，LDHD 的 p 值距阈值不足 1%，不应作为发现。"),
]
N=pd.DataFrame(notes[1:],columns=notes[0])
with pd.ExcelWriter(src,engine="openpyxl") as w:
    A.to_excel(w,sheet_name="A_metrics",index=False)
    B.to_excel(w,sheet_name="B_axis_vs_scores",index=False)
    C.to_excel(w,sheet_name="C_histology",index=False)
    N.to_excel(w,sheet_name="D_notes",index=False)
print("S15 rebuilt", A.shape)
