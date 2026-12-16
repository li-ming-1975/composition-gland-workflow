# -*- coding: utf-8 -*-
"""98_D_simulation.py — does composition confounding break FDR, and does adjustment fix it?

Design
------
G = 5,000 genes, five compartments (acinar, ductal, myoepithelial, immune, stromal).
Each gene has a baseline level and, for a fifth of the genes, a compartment-specific
loading; 40 marker genes per compartment carry a large loading and are what the
analysis actually sees (the scores are estimated from them, not from the truth).
Sample composition p_i is drawn from a Dirichlet; cases differ from controls by an
acinar-to-immune shift of size delta. 200 genes carry a genuine disease effect that is
independent of composition. Per replicate we run (i) a Welch t-test on group and
(ii) the same test after regressing out the five *estimated* compartment scores, and
apply Benjamini-Hochberg to both. We record the realised false discovery proportion,
power, and the number of rejections.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..']))
ROOT = os.environ.get("DATA_ROOT", REPO)

OUT = os.path.join(ROOT, "D_meta")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261216)

G = 5000
NC = 5
N_MARK = 10
FRAC_COMP = 0.20
N_TRUE = 200
EFFECT = 0.55          # true disease effect, in noise SD
DELTAS = [0.0, 0.10, 0.15, 0.20, 0.30, 0.40]
NS = [8, 15, 30, 50]
NREP = 100


def bh(p):
    p = np.asarray(p)
    n = p.size
    o = np.argsort(p)
    ps = p[o]
    q = ps * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def make_biology(seed):
    r = np.random.default_rng(seed)
    base = r.normal(7.0, 1.3, G)
    load = np.zeros((NC, G))
    comp_gene = r.random(G) < FRAC_COMP
    which = r.integers(0, NC, G)
    load[which[comp_gene], np.where(comp_gene)[0]] = r.normal(0, 1.0, comp_gene.sum())
    markers = {}
    for c in range(NC):
        idx = r.choice(G, N_MARK, replace=False)
        load[c, idx] = r.normal(2.2, 0.3, N_MARK)
        markers[c] = idx
    true_de = r.choice(G, N_TRUE, replace=False)
    return base, load, markers, true_de


def simulate(base, load, markers, true_de, delta, n, seed):
    r = np.random.default_rng(seed)
    alpha = np.array([0.45, 0.15, 0.10, 0.10, 0.20]) * 40.0
    p_ctl = r.dirichlet(alpha, n)
    p_case = r.dirichlet(alpha, n)
    # acinar -> immune shift of size delta (fraction of cells), clipped
    p_case[:, 0] = np.clip(p_case[:, 0] - delta, 0.02, None)
    p_case[:, 3] = p_case[:, 3] + delta
    P = np.vstack([p_ctl, p_case])
    grp = np.r_[np.zeros(n), np.ones(n)]

    mu = base[None, :] + P @ load
    sd = 0.9
    y = mu + r.normal(0, sd, mu.shape)
    y[:, true_de] += EFFECT * sd * grp[:, None]

    # standardise each gene across samples, as in the manuscript
    y = (y - y.mean(0)) / y.std(0, ddof=1)

    # compartment scores from marker genes only (mean z), then z-scored
    scores = np.column_stack([y[:, markers[c]].mean(1) for c in range(NC)])
    scores = (scores - scores.mean(0)) / scores.std(0, ddof=1)

    # naive Welch t-test
    a, b = y[grp == 0], y[grp == 1]
    t_naive = stats.ttest_ind(b, a, axis=0, equal_var=False)
    p_naive = t_naive.pvalue

    # adjusted: OLS y ~ scores + group, gene by gene via residualisation
    def adj_test(cov):
        X0 = np.column_stack([np.ones(len(grp)), cov])
        Q, _ = np.linalg.qr(X0)
        resid = y - Q @ (Q.T @ y)
        g = grp - X0 @ np.linalg.lstsq(X0, grp, rcond=None)[0]
        g = g / np.linalg.norm(g)
        beta = g @ resid
        dof = len(grp) - X0.shape[1] - 1
        rss = ((resid - np.outer(g, beta)) ** 2).sum(0)
        se = np.sqrt(rss / dof)
        return 2 * stats.t.sf(np.abs(beta / se), dof)

    p_adj = adj_test(scores)
    p_orc = adj_test(P)

    is_true = np.zeros(G, bool)
    is_true[true_de] = True
    out = []
    for name, p in (('naive', p_naive), ('adjusted', p_adj), ('oracle', p_orc)):
        q = bh(p)
        rej = q < 0.05
        nrej = int(rej.sum())
        nfalse = int((rej & ~is_true).sum())
        out.append(dict(method=name, nrej=nrej, nfalse=nfalse,
                        fdp=nfalse / nrej if nrej else 0.0,
                        power=int((rej & is_true).sum()) / N_TRUE,
                        delta=delta, n=n))
    return out


rows = []
for delta in DELTAS:
    for n in NS:
        for rep in range(NREP):
            seed = 100000 * (1 + int(delta * 100)) + 100 * n + rep
            base, load, markers, true_de = make_biology(seed // 7 + 11)
            rows += simulate(base, load, markers, true_de, delta, n, seed)
    print('delta', delta, 'done', flush=True)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, 'simulation_raw.csv'), index=False)

agg = df.groupby(['delta', 'n', 'method']).agg(
    fdp_mean=('fdp', 'mean'), fdp_median=('fdp', 'median'),
    power=('power', 'mean'), nrej=('nrej', 'mean'), nfalse=('nfalse', 'mean')).reset_index()
agg.to_csv(os.path.join(OUT, 'simulation_summary.csv'), index=False)
print(agg.pivot_table(index=['delta', 'n'], columns='method',
                      values=['fdp_mean', 'power']).round(3).to_string())
