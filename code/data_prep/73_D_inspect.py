# -*- coding: utf-8 -*-
"""检查三个数据集的样本键与分组"""
import gzip, os, re
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")

# GSE173808 counts
p = os.path.join(D, "GSE173808_gene_counts.csv.gz")
with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
    head = f.readline()
    row = f.readline()
print("GSE173808 header cols:", head.count(",") + 1)
print(" first 6 cols:", head.split(",")[:6])
print(" first row:", row.split(",")[:4], "...", row.split(",")[-2:])

for acc in ["GSE40611", "GSE40568"]:
    p = os.path.join(D, f"{acc}_series_matrix.txt.gz")
    with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
        lines = [f.readline() for _ in range(45)]
    n = None
    for ln in lines:
        if ln.startswith("!Sample_title"):
            n = ln.rstrip("\n").split("\t")[1:]
        if ln.startswith("!Sample_characteristics_ch1"):
            print(acc, "char:", ln.rstrip("\n")[:200])
    print(f"\n{acc}: n={len(n) if n else '?'}")
    print("  titles:", (n or [])[:8])
