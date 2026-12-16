# -*- coding: utf-8 -*-
"""97_D_meta_download.py — fetch series matrices (and small suppl matrices) for the meta-benchmark."""
import os, re, time, sys
import requests

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

RAW = os.path.join(ROOT, "D_meta", "raw")
os.makedirs(RAW, exist_ok=True)
S = requests.Session()
S.headers['User-Agent'] = 'Mozilla/5.0 (research reanalysis)'

GSES = [
    'GSE105149', 'GSE40611', 'GSE40568', 'GSE311496',
    'GSE23705', 'GSE24383', 'GSE106961', 'GSE20436', 'GSE176510', 'GSE77361',
    'GSE51995', 'GSE83627', 'GSE23117', 'GSE127952', 'GSE84844', 'GSE7451',
    'GSE154926', 'GSE157159', 'GSE208260', 'GSE135455', 'GSE183153', 'GSE147449',
]


def stem(gse):
    num = gse[3:]
    return 'GSE%snnn' % num[:-3] if len(num) > 3 else 'GSE' + num


def grab(url, dest, maxmb=120):
    try:
        r = S.get(url, stream=True, timeout=180)
        if r.status_code != 200:
            return False, 'HTTP %d' % r.status_code
        size = 0
        with open(dest, 'wb') as f:
            for chunk in r.iter_content(1 << 16):
                size += len(chunk)
                if size > maxmb * 1e6:
                    f.close(); os.remove(dest)
                    return False, 'too big'
                f.write(chunk)
        return True, '%.1f MB' % (size / 1e6)
    except Exception as e:
        return False, str(e)[:80]


log = []
for g in GSES:
    sm = os.path.join(RAW, '%s_series_matrix.txt.gz' % g)
    ok, msg = grab('https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/%s_series_matrix.txt.gz'
                   % (stem(g), g, g), sm)
    log.append((g, 'matrix', ok, msg))
    print(g, 'matrix', ok, msg, flush=True)
    # supplementary listing
    try:
        url = 'https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/' % (stem(g), g)
        r = S.get(url, timeout=90)
        files = re.findall(r'href="([^"]+)"', r.text)
        files = [f for f in files if not f.startswith('?') and not f.endswith('/')]
        print('   suppl:', files[:8], flush=True)
        for f in files:
            if re.search(r'(count|matrix|fpkm|tpm|expr|rpkm)', f, re.I) and re.search(r'\.(txt|csv|tsv)(\.gz)?$', f, re.I):
                dest = os.path.join(RAW, '%s__%s' % (g, f))
                if os.path.exists(dest):
                    continue
                ok2, msg2 = grab(url + f, dest, maxmb=150)
                log.append((g, f, ok2, msg2))
                print('   ', f, ok2, msg2, flush=True)
    except Exception as e:
        print('   suppl list fail', e, flush=True)
    time.sleep(0.5)

with open(os.path.join(RAW, '_download_log.txt'), 'w', encoding='utf-8') as f:
    for row in log:
        f.write('\t'.join(str(x) for x in row) + '\n')
print('done')
