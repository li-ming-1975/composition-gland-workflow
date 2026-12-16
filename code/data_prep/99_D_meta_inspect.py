# -*- coding: utf-8 -*-
"""99_D_meta_inspect.py — dump sample annotations for each series so group rules can be written."""
import os, gzip, re, io

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..', '..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

RAW = os.path.join(ROOT, "D_meta", "raw")
OUT = os.path.join(ROOT, "D_meta", "annotation_dump.txt")
GSES = ['GSE105149', 'GSE40611', 'GSE40568', 'GSE311496', 'GSE23705', 'GSE24383', 'GSE106961',
        'GSE20436', 'GSE176510', 'GSE77361', 'GSE51995', 'GSE83627', 'GSE23117', 'GSE127952',
        'GSE84844', 'GSE7451', 'GSE154926', 'GSE157159', 'GSE208260', 'GSE147449']

buf = []
for g in GSES:
    fn = os.path.join(RAW, '%s_series_matrix.txt.gz' % g)
    if not os.path.exists(fn) or os.path.getsize(fn) < 5000:
        buf.append('### %s : matrix missing or empty' % g)
        continue
    titles, chars = [], []
    with gzip.open(fn, 'rt', encoding='utf-8', errors='replace') as f:
        for line in f:
            if line.startswith('!Sample_title'):
                titles.append([x.strip('"') for x in line.rstrip('\n').split('\t')[1:]])
            elif line.startswith('!Sample_characteristics_ch1'):
                chars.append([x.strip('"') for x in line.rstrip('\n').split('\t')[1:]])
            elif line.startswith('!series_matrix_table_begin'):
                break
    buf.append('### %s  n=%d' % (g, len(titles[0]) if titles else 0))
    if titles:
        buf.append('  titles: ' + ' | '.join(titles[0][:12]))
    for c in chars:
        vals = {}
        for v in c:
            vals[v] = vals.get(v, 0) + 1
        if len(vals) <= 12:
            buf.append('  chars: ' + '; '.join('%s(%d)' % (k, v) for k, v in vals.items()))
        else:
            buf.append('  chars(%d distinct): %s ...' % (len(vals), '; '.join(list(vals)[:6])))
    buf.append('')

with open(OUT, 'w', encoding='utf-8') as f:
    f.write('\n'.join(buf))
print('\n'.join(buf))
