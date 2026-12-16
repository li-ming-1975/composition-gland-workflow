# -*- coding: utf-8 -*-
"""下载颌下腺 bulk，并检查结膜 nCounter 结构"""
import requests, os, gzip
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
H = os.path.join(ROOT, "human_data")
S = requests.Session(); S.headers["User-Agent"] = "Mozilla/5.0"

url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199208/suppl/GSE199208_DESeq2_normalizedCounts.csv.gz"
dst = os.path.join(D, "GSE199208_SMG_normalizedCounts.csv.gz")
if not os.path.exists(dst):
    r = S.get(url, timeout=180)
    r.raise_for_status()
    open(dst, "wb").write(r.content)
print("GSE199208 size", os.path.getsize(dst) / 1e6, "MB")
df = pd.read_csv(dst, compression="gzip")
print("shape", df.shape, "cols", list(df.columns)[:6])

# 结膜 nCounter
p = os.path.join(H, "GSE311496_series_matrix.txt.gz")
with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith(("!Sample_title", "!Sample_characteristics", "!series_matrix_table_begin")):
            print("CONJ:", ln[:300])
