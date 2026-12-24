import os
import pandas as pd

SRC = r"D:\new-chat\paradol\bioinfo\Paper3"
OUT = os.path.join(SRC, "survivor_check", "data")
os.makedirs(OUT, exist_ok=True)
MDE = {"GSE23117": 1.66, "GSE127952": 1.51, "GSE154926": 1.14}

checks = pd.read_csv(os.path.join(SRC, "survivor_three_checks.csv"))
cards = checks[["gene", "comp_only"]].copy()
cards["reference_cohort"] = "GSE23117"
cards.columns = ["gene", "comp_ratio", "reference_cohort"]
cards.to_csv(os.path.join(OUT, "paper3_cards.csv"), index=False)

long = pd.read_csv(os.path.join(SRC, "survivor_meta_long.csv"))
long["mde80"] = long["cohort"].map(MDE)
long = long.rename(columns={"d_adj": "d"})[["gene", "cohort", "n", "d", "mde80", "p_adj"]]
long.to_csv(os.path.join(OUT, "paper3_cohorts.csv"), index=False)
print(cards.to_string())
print(long.to_string())
