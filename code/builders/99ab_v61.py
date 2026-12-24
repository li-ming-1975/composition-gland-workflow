# -*- coding: utf-8 -*-
"""v6.1：把两个独立复现队列写进正文、补充表 S17、回复稿与投稿信。"""
import os, json, copy
import pandas as pd
from docx import Document
from docx.shared import Pt

OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
REPJ = json.load(open(os.path.join(OUT, "replication_results_v6.json"), encoding="utf-8"))
CAL = json.load(open(os.path.join(OUT, "replication_calibration_v6.json"), encoding="utf-8"))
A, B = REPJ["GSE23117"], REPJ["GSE127952"]
PAR = REPJ["parotid_reference"]

# ---------------- S17 ----------------
S17 = os.path.join(OUT, "Supplementary_Table_S17_replication.xlsx")
rowsA = []
for tag, r, cal, groups in [
        ("GSE23117", A, CAL["GSE23117"], "10 Sjögren (5 early, 3 moderate, 2 advanced) vs 4 non-Sjögren controls"),
        ("GSE127952", B, CAL["GSE127952"], "8 primary Sjogren vs 6 healthy volunteers, all women")]:
    rowsA.append(dict(Cohort=tag, Tissue="minor salivary gland",
                      Platform="HG-U133 Plus 2.0" if tag == "GSE23117" else "Agilent 4×44K (GPL20995)",
                      n=r["n_sample"], Groups=groups,
                      Genes_tested=f"{cal['n_tested']:,} ({r['n_excluded']} excluded)",
                      FDR_raw_to_adj=f"{r['fdr_raw']} -> {r['fdr_adj']}",
                      Nominal_raw_to_adj=f"{r['p05_raw']:,} -> {r['p05_adj']:,}",
                      Nominal_share_before_pct=round(r["p05_raw"] / r["n_tested"] * 100, 2),
                      Nominal_share_adj_pct=round(r["p05_adj_pct"], 2),
                      Null_nominal_median=round(cal["null_nominal_median"], 2),
                      Null_nominal_p95=round(cal["null_nominal_p95"], 2),
                      Null_nominal_max=round(cal["null_nominal_max"], 2),
                      Emp_p_nominal=round(cal["emp_p_nominal"], 3),
                      Null_FDR_median=int(cal["null_fdr_median"]), Null_FDR_p95=int(cal["null_fdr_p95"]),
                      Null_FDR_max=int(cal["null_fdr_max"]), Emp_p_FDR=round(cal["emp_p_fdr"], 3),
                      Top100_survival_pct=round(r["top100"] * 100, 1),
                      Rho_crude_vs_adj=round(r["rho_rank"], 3)))
sA = pd.DataFrame(rowsA)

rowsB = []
for g in ["CPSF2", "HERPUD1", "KLHL9", "POU6F1", "XDH"]:
    pa = PAR[g]
    ra = A["survivors"].get(g, {}); rb = B["survivors"].get(g, {})
    rowsB.append(dict(Gene=g, Parotid_d_adj=round(pa[0], 3), Parotid_p_adj=float(f"{pa[1]:.3g}"),
                      Parotid_FDR_adj=round(pa[2], 4),
                      GSE23117_d_adj=round(ra.get("d_adj"), 3), GSE23117_p_adj=round(ra.get("p_adj"), 3),
                      GSE23117_sign="concordant" if (ra.get("d_adj") or 0) * pa[0] > 0 else "opposite",
                      GSE127952_d_adj=round(rb.get("d_adj"), 3), GSE127952_p_adj=round(rb.get("p_adj"), 3),
                      GSE127952_sign="concordant" if (rb.get("d_adj") or 0) * pa[0] > 0 else "opposite"))
sB = pd.DataFrame(rowsB)

rowsC = []
for tag, r, cal in [("GSE23117", A, CAL["GSE23117"]), ("GSE127952", B, CAL["GSE127952"])]:
    rowsC.append(dict(Cohort=tag, Metric="nominal p<0.05 share of tested genes (%)",
                      Observed=round(r["p05_adj_pct"], 2), Null_median=round(cal["null_nominal_median"], 2),
                      Null_p95=round(cal["null_nominal_p95"], 2), Null_max=round(cal["null_nominal_max"], 2),
                      Empirical_p=round(cal["emp_p_nominal"], 4)))
    rowsC.append(dict(Cohort=tag, Metric="genes at FDR<0.05 (count)",
                      Observed=r["fdr_adj"], Null_median=int(cal["null_fdr_median"]),
                      Null_p95=int(cal["null_fdr_p95"]), Null_max=int(cal["null_fdr_max"]),
                      Empirical_p=round(cal["emp_p_fdr"], 4)))
sC = pd.DataFrame(rowsC)

notes = pd.DataFrame({"Item": [
    "Purpose", "GSE23117", "GSE127952", "Model", "Exclusion rule", "Null", "Survivor test",
    "Power", "Per-gene tables", "Raw data", "Code", "Seed"],
    "Detail": [
    "Two minor salivary gland cohorts that took no part in the benchmark, used to test whether the main result and the five parotid survivors travel.",
    "GSE23117, minor salivary gland, HG-U133 Plus 2.0: 10 Sjogren glands (5 early, 3 moderate, 2 advanced) against 4 non-Sjögren controls. One further array labelled as a control gland from a patient with Sjögren's disease was left out because its group is ambiguous.",
    "GSE127952, minor salivary gland, Agilent 4×44K (GPL20995): 8 primary Sjogren glands against 6 healthy volunteers, all women aged 30-62. Gene symbols were taken from the GENE_NAME column of the platform table.",
    "Identical to section 2.4: five compartment scores (salivary acinar marker set), standardised expression regressed on the scores and the group indicator, group coefficient tested by t statistic, BH within tested genes.",
    "Identical to section 2.4: markers of the scored compartments are not tested, and genes whose residual variance falls below 1% of total would not be tested (no gene in either cohort met that floor).",
    "200 label permutations with the scores held fixed, seed 20261224, empirical p = (1 + #>=obs) / 201. The tested set is the same one used in the per-gene tables.",
    "The five parotid survivors were judged by the sign of the adjusted coefficient and by p_adj in each cohort. The two cohorts were not pooled and no threshold was carried over from the main analysis.",
    "With 14 samples each, the cohorts can exclude transport of a large effect and cannot exclude one of the size estimated in parotid tissue.",
    "T_GSE23117_v6.csv and T_GSE127952_v6.csv hold d, p, p_adj and FDR for every gene.",
    "Series matrices and the GPL20995 platform table are kept in D_pan_gland\\replication\\ of the analysis archive.",
    "99z_replication.py produces the per-gene tables; 99z4_permrep.py produces the permutation nulls.",
    "20261224"]})

with pd.ExcelWriter(S17, engine="openpyxl") as w:
    sA.to_excel(w, sheet_name="A_replication_metrics", index=False)
    sB.to_excel(w, sheet_name="B_survivor_transport", index=False)
    sC.to_excel(w, sheet_name="C_permutation_null", index=False)
    notes.to_excel(w, sheet_name="D_notes", index=False)
print("S17", round(os.path.getsize(S17) / 1024, 1), "KB")

# ---------------- manuscript ----------------
SRC = os.path.join(OUT, "Manuscript_composition_workflow_v6_20261224.docx")
DST = os.path.join(OUT, "Manuscript_composition_workflow_v6.1_20261224.docx")
d = Document(SRC)


def find(startswith=None, contains=None, nth=0):
    hits = [p for p in d.paragraphs
            if (startswith and p.text.strip().startswith(startswith)) or (contains and contains in p.text)]
    assert hits, (startswith, contains)
    return hits[nth]


def set_text(p, text):
    if not p.runs:
        p.add_run(text); return
    p.runs[0].text = text
    for r in p.runs[1:]:
        r.text = ""


def clone_before(anchor, text, ref):
    newp = anchor.insert_paragraph_before()
    if ref._p.pPr is not None:
        newp._p.insert(0, copy.deepcopy(ref._p.pPr))
    r = newp.add_run(text)
    if ref.runs and ref.runs[0]._r.rPr is not None:
        r._r.insert(0, copy.deepcopy(ref.runs[0]._r.rPr))
    return newp


body_ref = find(startswith="Three sensitivity analyses were run.")


# 1. abstract
p_res = find(contains="The five parotid survivors (CPSF2")
old = ("The five parotid survivors (CPSF2, HERPUD1, KLHL9, POU6F1, XDH) all lay outside the crude top 100, "
       "and the single labial survivor lay inside the null.")
new = ("The five parotid survivors (CPSF2, HERPUD1, KLHL9, POU6F1, XDH) all lay outside the crude top 100, "
       "the single labial survivor lay inside the null, and none of the five replicated in two independent "
       "minor salivary gland cohorts.")
assert old in p_res.text
set_text(p_res, p_res.text.replace(old, new))
set_text(p_res, p_res.text.replace(
    "Competitor adjustments did not thin the lists: factors estimated from residuals are orthogonal to disease status and cannot move the coefficient.",
    "Variance-based adjustments did not thin the lists; factors estimated from residuals cannot move the coefficient."))
p_con = find(contains="In these series most FDR-significant")
set_text(p_con, p_con.text.replace(
    "Marker-based adjustment, checked against histology, should precede target nomination, and its output reads as a direct effect rather than a corrected total effect.",
    "Marker-based adjustment, checked against histology, should precede target nomination, and its output is a direct effect."))
i0 = [i for i, p in enumerate(d.paragraphs) if p.text.strip() == "Abstract"][0]
i1 = [i for i, p in enumerate(d.paragraphs) if p.text.strip().startswith("Keywords")][0]
ab = " ".join(p.text for p in d.paragraphs[i0 + 1:i1])
print("abstract words", len(ab.split()))

# 2. methods 2.11 before "3. Results"
anchor = find(startswith="3. Results")
m_head = "2.11 Independent replication cohorts"
m_body = ("Two series that took no part in the benchmark were analysed afterwards with the same model. "
          "GSE23117 profiles minor salivary gland on HG-U133 Plus 2.0 and holds 10 glands from Sjögren's disease "
          "(5 early, 3 moderate, 2 advanced) against 4 non-Sjögren controls; one further array, annotated as a "
          "control gland from a patient with Sjögren's disease, was left out because its group is ambiguous. "
          "GSE127952 profiles minor salivary gland on Agilent 4×44K and holds 8 glands with primary Sjögren's "
          "disease against 6 healthy volunteers, all women aged 30 to 62. Both used the salivary acinar marker set, "
          "the five scores of section 2.2, the exclusion rule of section 2.4 and Benjamini-Hochberg adjustment over "
          "tested genes, with 200 label permutations in the manner of section 2.9. Transport of the five parotid "
          "survivors was judged from the sign of the adjusted coefficient and from p_adj in each cohort. We did not "
          "pool the two cohorts or carry thresholds over from the main analysis, because each has 14 samples, a "
          "different platform and a different group contrast.")
clone_before(anchor, m_head, find(startswith="2.10 Sensitivity analyses"))
clone_before(anchor, m_body, body_ref)

# 3. results 3.8 before Table 1 caption
cap = find(startswith="Table 1. Human datasets")
res_ref = find(startswith="Adding principal components or surrogate variables")
clone_before(cap, "3.8 The collapse reproduces in two minor salivary gland cohorts, the surviving genes do not", find(startswith="3.7 Variance-based"))
r1 = ("In GSE23117, 10 Sjögren's glands against 4 controls, adjustment again removed most of the controlled list: "
      "4 genes reached FDR < 0.05 before adjustment and 1 after, and the nominal set fell from 4,457 to 2,192 of "
      "22,114 tested genes, that is from 20.1% to 9.9%. The adjusted nominal share sat above its permutation null "
      "(median 4.7%, 95th percentile 8.2%, empirical p = 0.020), while the FDR count did not (null median 0, maximum 6, "
      "p = 0.075). Rank agreement between the crude and adjusted lists was ρ = 0.36, and 97 of the crude top 100 "
      "lost p_adj < 0.05. In GSE127952, 8 primary Sjögren's glands against 6 healthy volunteers, the FDR count went "
      "from 3 to 0 and the nominal set from 2,526 to 635 of 20,631 tested genes, 12.2% to 3.1%. There the adjusted "
      "share sat on its null (median 3.0%, 95th percentile 12.1%, p = 0.50), ρ was 0.27, and 62 of the crude top "
      "100 lost significance.")
clone_before(cap, r1, res_ref)
r2 = ("The five parotid survivors did not carry over. None reached p_adj < 0.05 in either cohort. In GSE23117 XDH "
      "came closest (d_adj = +0.82, p_adj = 0.087, the same sign as in parotid), CPSF2, HERPUD1 and KLHL9 kept the "
      "parotid sign at p_adj between 0.69 and 0.92, and POU6F1 reversed (+0.40 against −1.54). In GSE127952 CPSF2 "
      "moved furthest (d_adj = +1.02, p = 0.029 before adjustment, p_adj = 0.16), HERPUD1 and KLHL9 kept the sign at "
      "p_adj 0.22 and 0.54, and POU6F1 and XDH reversed. Four of the five genes therefore agreed in direction in one "
      "cohort and three of five in the other, and none cleared a controlled threshold. A contrast of 14 samples can "
      "rule out transport of a large effect but not one of the size estimated in parotid tissue, so these cohorts "
      "speak to transportability: the five genes stay hypotheses outside the gland in which they were found. "
      "Supplementary Table S17 gives the metrics and the per-gene values.")
clone_before(cap, r2, res_ref)

# 4. limitations
lim = find(startswith="Several constraints qualify these estimates.")
old_l = ("None of the surviving genes was checked in an independent cohort; the five parotid genes and the fourteen "
         "conjunctival genes are reported as hypotheses for a replication series, and the panel gene PIK3R1 rests on "
         "one dataset.")
new_l = ("The five parotid survivors were taken to two independent minor salivary gland cohorts (section 3.8), where "
         "none reached p_adj < 0.05; with 14 samples each, those cohorts can exclude transport of a large effect and "
         "cannot exclude one of the size estimated here, so the five genes remain hypotheses outside parotid tissue. "
         "The fourteen conjunctival genes and the panel gene PIK3R1 have not been tested outside their own series.")
assert old_l in lim.text
set_text(lim, lim.text.replace(old_l, new_l))

# 5. software + data availability
sw = find(startswith="Analysis was performed in Python")
set_text(sw, sw.text + " Scripts 99z and 99z4 reproduce the replication cohorts of section 3.8.")
da = find(startswith="Data availability:")
t = da.text.replace(
    "GSE105149, GSE40611, GSE40568, GSE311496, GSE173808 and GSE199208 are available at GEO.",
    "GSE105149, GSE40611, GSE40568, GSE311496, GSE173808, GSE199208, GSE23117 and GSE127952 are available at GEO.")
t = t.replace("the denominator, permutation and sensitivity tables (Supplementary Table S16)",
              "the denominator, permutation and sensitivity tables (Supplementary Table S16) and the replication metrics (Supplementary Table S17)")
set_text(da, t)

# 6. Table 1 rows
t1 = d.tables[0]
for vals in [["GSE23117", "Minor salivary gland", "HG-U133 Plus 2.0", "14",
              "10 Sjögren's syndrome, 4 non-Sjögren controls", "Replication"],
             ["GSE127952", "Minor salivary gland", "Agilent 4×44K", "14",
              "8 primary Sjögren's syndrome, 6 healthy volunteers", "Replication"]]:
    row = t1.add_row()
    for c, val in zip(row.cells, vals):
        c.text = val
        for p in c.paragraphs:
            for r in p.runs:
                r.font.size = Pt(8)

# 7. 清掉正文段落的粗体（克隆时可能继承标题的粗体）
import re
HEAD = re.compile(r"^(\d+(\.\d+)*\.?\s|Abstract$|Keywords|References$|Declarations$|Table \d|Figure \d|Ethics|Data availability|Competing|Funding|Authors)")
for p in d.paragraphs:
    if not p.runs:
        continue
    if HEAD.match(p.text.strip()):
        continue
    if all(r.bold for r in p.runs):
        for r in p.runs:
            r.bold = False
d.save(DST)
print("saved", os.path.basename(DST), len(d.paragraphs), "paras; T1 rows", len(d.tables[0].rows))

# ---------------- response ----------------
r_src = os.path.join(OUT, "Response_to_Reviewers_Paper3_v6_中文.docx")
r_dst = os.path.join(OUT, "Response_to_Reviewers_Paper3_v6.1_中文.docx")
r = Document(r_src)


def rfind(startswith=None, contains=None, nth=0):
    hits = [p for p in r.paragraphs
            if (startswith and p.text.strip().startswith(startswith)) or (contains and contains in p.text)]
    assert hits, (startswith, contains)
    return hits[nth]


q10 = rfind(startswith="Q10")
set_text(q10, "Q10 缺独立验证　→　M7 与新增 3.8：已用两个独立小唾液腺队列（GSE23117、GSE127952，各 14 例）复现；"
              "五个腮腺幸存基因均未达 p_adj<0.05，正文改作可转移性陈述，并写明样本量对效能的上限")
bl = rfind(startswith="无独立队列复现")
set_text(bl, "结膜十四个基因仍无独立队列：小唾液腺两套复现已做（3.8），但结膜只有 579 个免疫基因的面板，无同平台第二套可比；正文只作假设表述。")

tail = r.paragraphs[-1]
h_new_style = rfind(startswith="二、主要意见").style
h2_style = rfind(startswith="M1").style
tail.insert_paragraph_before("七、v6.1 增补：两个独立小唾液腺队列（回应 M7 / Q10）", h_new_style)
paras = [
 "这一版补上了上一版明确列为做不到的第一项：外部复现。带正常对照、又能与主分析对话的小唾液腺数据并不好找，最后用了两个，均未参与原基准分析。",
 "GSE23117（HG-U133 Plus 2.0）含 10 例干燥综合征腺体与 4 例非干燥综合征对照；另有 1 例标注为干燥综合征患者的对照腺体，因分组含糊未纳入。"
 "GSE127952（Agilent 4×44K，GPL20995）含 8 例原发干燥综合征与 6 例健康志愿者，均为女性。两套均沿用 2.4 的模型与剔除规则，置换 200 次（seed 20261224）。",
 "结果分两层。第一层，崩落现象复现：GSE23117 的 FDR<0.05 由 4 降至 1，名义命中由 4,457 降至 2,192（22,114 个受检基因，20.1% 降至 9.9%），"
 "粗排前 100 有 97 个失去 p_adj<0.05；GSE127952 的 FDR 由 3 降至 0，名义命中由 2,526 降至 635（20,631 个受检基因，12.2% 降至 3.1%），前 100 有 62 个失去显著性。"
 "GSE23117 的调整后名义占比高于零分布（中位 4.7%、95 分位 8.2%，经验 p=0.020），说明仍有少量直接信号；GSE127952 的占比正落在零分布中位（p=0.50），该队列无可检出的直接信号。",
 "第二层，五个腮腺幸存基因没有转移：两套队列中无一达到 p_adj<0.05。GSE23117 里 XDH 最接近（d_adj=+0.82，p_adj=0.087，符号与腮腺一致），"
 "CPSF2、HERPUD1、KLHL9 保持符号但 p_adj 在 0.69 至 0.92，POU6F1 反向；GSE127952 里 CPSF2 变动最大（d_adj=+1.02，调整前 p=0.029，p_adj=0.16），"
 "HERPUD1、KLHL9 保持符号，POU6F1 与 XDH 反向。符号一致为一套 4/5、另一套 3/5。",
 "修改位置：新增 2.11（队列与判据）、新增 3.8（上述两层结果）、表 1 增 GSE23117 与 GSE127952 两行、5. Limitations 原“未经独立队列核对”一句改为实测结果与效能上限、"
 "Data availability 增列两个 GEO 号与 S17、2.6 增列代码 99z 与 99z4、摘要 Results 末句增“none of the five replicated in two independent minor salivary gland cohorts”。"
 "新增 Supplementary Table S17（A 指标、B 五基因逐队列、C 置换零分布、D 溯源）。",
 "这一处按如实降级处理：不复现就写不复现，不写成部分复现。14 例的对照只能排除大效应的转移，不能排除与腮腺同等大小的效应，"
 "所以正文的说法是“五个基因在腮腺之外仍是假设”，而不是“五个基因被证伪”。",
]
body_style = rfind(startswith="这一节不写辩解").style
for txt in paras:
    tail.insert_paragraph_before(txt, body_style)
r.save(r_dst)
print("response saved", os.path.basename(r_dst), len(r.paragraphs))



