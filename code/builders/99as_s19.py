# -*- coding: utf-8 -*-
"""S19：参考基反卷积与幸存基因检验"""
import os, json, pandas as pd, numpy as np
from openpyxl.styles import Font, Alignment
P3=r"D:\new-chat\paradol\bioinfo\Paper3"
rd=lambda n: json.load(open(os.path.join(P3,n),encoding="utf-8"))
R=rd("refdeconv_v63.json"); V=rd("survivor_meta_v63.json")
out=os.path.join(P3,"Supplementary_Table_S19_reference_deconvolution_and_survivors.xlsx")

A1=pd.DataFrame([
 ("单细胞来源","GSE164403 泪腺组织，%d 细胞，%d 供体"%(R["cells"],R["donors"])),
 ("聚类方式","六套 canonical marker 的细胞级 z 均值取最大，阈值 0.2"),
 ("各簇细胞数","acinar %d；duct %d；myoepi %d；immune %d；endothel %d；fibro %d；未归类 %d"%(
    R["clusters"]["acinar"],R["clusters"]["duct"],R["clusters"]["myoepi"],R["clusters"]["immune"],
    R["clusters"]["endothel"],R["clusters"]["fibro"],R["clusters"]["unassigned"])),
 ("签名矩阵","伪 bulk log1p(CPM)，%d 个基因，6 个细胞类型"%R["signature_genes"]),
 ("反卷积","NNLS，签名列与混合样本均按基因中心化；每样本一次求解后归一"),
 ("适用范围","仅泪腺 GSE105149（同器官）；跨腺体迁移见 B 表")],columns=["项目","说明"])
L=R["lacrimal_sameorgan"]
A2=pd.DataFrame([("样本数",L["n"]),("共有基因",L["shared_genes"]),
 ("NNLS 腺泡比例 vs 腺泡评分 Spearman",round(L["rho_acinar"],3)),
 ("腺泡比例：炎症组均值",round(L["acinar_inflamed"],3)),("腺泡比例：正常组均值",round(L["acinar_normal"],3)),
 ("Mann-Whitney p",round(L["mw_p"],3)),
 ("组成模型对每基因解释度中位 R²",round(L["median_r2"],3)),
 ("名义 p<0.05：粗→校正",f'{L["n_p05_raw"]}→{L["n_p05_ref"]}'),
 ("FDR<0.05：粗→校正",f'{L["n_fdr_raw"]}→{L["n_fdr_ref"]}'),
 ("top100 校正后仍显著",f'{L["top100_survive"]:.0%}'),
 ("腺泡比例估计为 0 的样本数",L["frac_zero_acinar"])],columns=["指标","数值"])
B1=pd.DataFrame([("目标队列","GSE40611 腮腺，%d 样本"%(R["parotid_transfer"]["n"])),
 ("腺泡比例中位",round(R["parotid_transfer"]["acinar_median"],3)),
 ("导管比例中位",round(R["parotid_transfer"]["duct_median"],3)),
 ("免疫比例中位",round(R["parotid_transfer"]["immune_median"],3)),
 ("三型比例均等于 1/6（退化解）","是" if abs(R["parotid_transfer"]["acinar_median"]-1/6)<1e-3 else "否"),
 ("腺泡<0.01 的样本数",R["parotid_transfer"]["frac_zero_acinar"]),
 ("NNLS 腺泡比例 vs 腺泡评分 Spearman",round(R["parotid_transfer"]["rho_acinar"],3)),
 ("结论","跨腺体迁移无效，不用于校正，仅作为边界证据")],columns=["项目","说明"])
M=pd.read_csv(os.path.join(P3,"survivor_meta_long.csv"))
S=pd.read_csv(os.path.join(P3,"survivor_meta_summary.csv"))
I=pd.read_csv(os.path.join(P3,"survivor_increment_auc.csv"))
note=pd.DataFrame([
 ("S19-A1/A2","同器官参考基反卷积。签名矩阵由 1,536 个泪腺单细胞构建，6 个细胞类型，未归类的 455 个细胞不参与伪 bulk。"),
 ("S19-B","把同一矩阵用于腮腺，NNLS 返回各型比例相同的退化解（中位恰为 1/6），故跨腺体不成立；正文据此只报同器官结果。"),
 ("S19-C","五幸存基因在三复现队列的 d_adj 与 p_adj 来自 T_GSE23117_v6.csv、T_GSE127952_v6.csv、T_GSE154926_v61.csv；合并用 Stouffer（等权与 √n 加权）与 Fisher。"),
 ("S19-D","复合评分权重取腮腺发现队列 d_adj 的符号（CPSF2/HERPUD1/KLHL9/XDH 为 +，POU6F1 为 −），在三队列内独立标准化后求均值；ΔAUC 为 5 折交叉验证重复 100 次的组成模型与组成+评分模型之差，括号内为 2.5–97.5 分位。"),
 ("样本量","GSE23117 14 例（10 SS / 4 非 SS 对照）、GSE127952 14 例（8 pSS / 6 HV）、GSE154926 50 例（43 pSS / 7 HV）。"),
 ("代码","99aq_refdeconv.py、99ar_survivor_meta.py。"),
 ("性质","本表为模拟与二次分析，不构成新的实验证据；样本量小，结论限于质量监测，不作外推。")],columns=["表","说明"])
with pd.ExcelWriter(out, engine="openpyxl") as w:
    A1.to_excel(w,sheet_name="A1_signature",index=False); A2.to_excel(w,sheet_name="A2_same_organ",index=False)
    B1.to_excel(w,sheet_name="B_cross_gland",index=False); S.to_excel(w,sheet_name="C_meta_summary",index=False)
    M.to_excel(w,sheet_name="C_meta_long",index=False); I.to_excel(w,sheet_name="D_increment_auc",index=False)
    note.to_excel(w,sheet_name="E_notes",index=False)
    for sh in w.sheets.values():
        for c in sh[1]: c.font=Font(bold=True)
        for col in sh.columns:
            ln=max(len(str(c.value or "")) for c in col)
            sh.column_dimensions[col[0].column_letter].width=min(60,max(12,ln*1.6))
        for row in sh.iter_rows(min_row=2):
            for c in row: c.alignment=Alignment(wrap_text=True,vertical="top")
print("saved",out, os.path.getsize(out))


