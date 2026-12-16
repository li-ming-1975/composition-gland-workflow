# -*- coding: utf-8 -*-
"""方案D：下载跨腺体 bulk 数据集"""
import requests, os, sys, time

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

D = os.path.join(ROOT, "D_pan_gland")
os.makedirs(D, exist_ok=True)
S = requests.Session()
S.headers["User-Agent"] = "Mozilla/5.0"

FILES = [
    ("GSE173808_gene_counts.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE173nnn/GSE173808/suppl/GSE173808_Raw_gene_counts_matrix.csv.gz"),
    ("GSE40611_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40611/matrix/GSE40611_series_matrix.txt.gz"),
    ("GSE40568_series_matrix.txt.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40568/matrix/GSE40568_series_matrix.txt.gz"),
]


def get(url, dst):
    for attempt in range(3):
        try:
            with S.get(url, stream=True, timeout=180) as r:
                r.raise_for_status()
                total = int(r.headers.get("Content-Length", 0))
                tmp = dst + ".part"
                n = 0
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1024 * 512):
                        f.write(chunk)
                        n += len(chunk)
                os.replace(tmp, dst)
                print(f"  ok {os.path.basename(dst)} {n/1e6:.1f} MB (hdr {total/1e6:.1f})")
                return True
        except Exception as e:
            print("  retry", attempt, str(e)[:80])
            time.sleep(3)
    return False


for name, url in FILES:
    dst = os.path.join(D, name)
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        print("  exists", name, f"{os.path.getsize(dst)/1e6:.1f} MB")
        continue
    print("downloading", name)
    get(url, dst)
