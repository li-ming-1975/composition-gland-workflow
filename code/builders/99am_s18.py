# -*- coding: utf-8 -*-
"""S18：中介、正对照模拟、组成-only 零模型、阈值扫描、最小可检测效应。"""
import os, json
import pandas as pd
import numpy as np

OUT = r"D:\new-chat\paradol\bioinfo\Paper3"
rs = json.load(open(os.path.join(OUT, "revision_stats_v63.json"), encoding="utf-8"))
ns = json.load(open(os.path.join(OUT, "nullsim_v63.json"), encoding="utf-8"))

xls = os.path.join(OUT, "Supplementary_Table_S18_simulation_and_mediation.xlsx")
with pd.ExcelWriter(xls, engine="openpyxl") as w:
    # A 中介汇总
    rows = []
    for g, d in rs["datasets"].items():
        m = d["mediation"]
        rows.append(dict(dataset=g, n=d["obs"]["n"], genes_examined=m["n_boot_genes"],
                         bootstraps=m["n_boot"],
                         median_proportion_mediated=m["median_prop"],
                         iqr_low=m["iqr_prop"][0], iqr_high=m["iqr_prop"][1],
                         frac_over_half=m["frac_prop_gt_half"],
                         frac_ci_excludes_zero=m["frac_ci_excludes_zero"]))
    pd.DataFrame(rows).to_excel(w, sheet_name="A_mediation_summary", index=False)

    # A2 逐基因中介（显著基因）
    for g in rs["datasets"]:
        p = os.path.join(OUT, f"mediation_{g}.csv")
        if os.path.exists(p):
            t = pd.read_csv(p)
            t = t[t.p_raw < .05].sort_values("prop_mediated", ascending=False).head(300)
            t.to_excel(w, sheet_name=f"A2_{g}", index=False)

    # B bootstrap 区间
    for g in rs["datasets"]:
        p = os.path.join(OUT, f"mediation_boot_{g}.csv")
        if os.path.exists(p):
            pd.read_csv(p).to_excel(w, sheet_name=f"B_{g}_boot", index=False)

    # C 正对照模拟功率曲线
    rows = []
    for g, d in rs["datasets"].items():
        for s in d["sim"]:
            rows.append(dict(dataset=g, planted_delta=s["delta"],
                             fdr_adj_median=s["fdr_adj_med"], fdr_adj_lo=s["fdr_adj_lo"],
                             fdr_adj_hi=s["fdr_adj_hi"], nominal_share=s["share_med"],
                             power=s["power_med"], fdp=s["fdp_med"], bias=s["d_bias"]))
    pd.DataFrame(rows).to_excel(w, sheet_name="C_spikein_power", index=False)

    # D 组成-only 零模型
    rows = []
    for g, d in ns.items():
        rows.append(dict(dataset=g, n=d["n"], replicates=d["reps"],
                         observed_fdr=d["obs_fdr"], null_fdr_median=d["null_fdr_med"],
                         null_fdr_lo=d["null_fdr_lo"], null_fdr_hi=d["null_fdr_hi"],
                         p_fdr=d["p_fdr"],
                         observed_share=d["obs_share"], null_share_median=d["null_share_med"],
                         null_share_lo=d["null_share_lo"], null_share_hi=d["null_share_hi"],
                         p_share=d["p_share"]))
    pd.DataFrame(rows).to_excel(w, sheet_name="D_composition_only_null", index=False)

    # E 阈值扫描
    rows = []
    for g, d in rs["datasets"].items():
        for s in d["sweep"]:
            rows.append(dict(dataset=g, threshold=s["thr"],
                             nominal_raw=s["nom_raw"], nominal_adj=s["nom_adj"],
                             fdr_raw=s["fdr_raw"], fdr_adj=s["fdr_adj"]))
    pd.DataFrame(rows).to_excel(w, sheet_name="E_threshold_sweep", index=False)

    # F 最小可检测效应
    rows = [dict(series=k, n_case=v["n1"], n_control=v["n0"], d_at_80pct_power=v["d_80"])
            for k, v in rs["mde"].items()]
    pd.DataFrame(rows).to_excel(w, sheet_name="F_power_mde", index=False)

    # 说明
    note = pd.DataFrame({"note": [
        "A：中介分析以五评分的疾病轴投影为单一中介，比例中介=间接/总效应，400 次样本重抽样的百分位区间；",
        "  因五个相关评分被压成一条轴，表中比例为下限而非完整分解。",
        "C：正对照模拟在病例组给 200 个随机基因植入已知标准化直接效应，组成结构未改动，每个格点 40 次重复；",
        "  power 为植入基因达到 FDR<0.05 的比例，fdp 为显著基因中非植入基因的比例，bias 为估计系数与植入值之差的中位。",
        "D：组成-only 零模型用 wild bootstrap 生成（拟合值保留、残差随机变号，120 次），模拟矩阵只含组成结构、不含组效应。",
        "  表中 p 值为经验 p=(1+#≥观测)/(重复数+1)。",
        "E：阈值扫描报告同一模型在 p<0.05/0.01/0.001 及其对应 BH 水平下的计数。",
        "F：最小可检测效应按双侧 alpha=0.05、power=0.80 计算，d=(1.96+0.84)*sqrt(1/n1+1/n0)。",
        "注：本表计数由独立脚本重算，受检基因集按标记并集重建，与主表 2 相差最多 15 个基因；结论不依赖该差异。",
        "代码：99ak_sim_mediation.py（C、E、F 与 A）、99al_nullsim.py（D）。",
    ]})
    note.to_excel(w, sheet_name="G_notes", index=False)

print("saved", xls, round(os.path.getsize(xls) / 1024, 1), "KB")
