#!/usr/bin/env python3
"""Perovskite population: tier shares (article, Table IV) and linked statistics
(Supplementary Tables X, XI and Section S-V).
Usage: python perovskite_statistics.py Perovskite_database_content_all_data.csv
"""
import sys
import numpy as np
from scipy.optimize import minimize
import null_test as n

voc, jsc, ff, eg = n.load(sys.argv[1])
fv, fj, fr, es = n.factors(voc, jsc, ff, eg)
N = len(eg)
F = np.stack([fv, fj, fr])                       # voltage, current, residual FF
G = lambda x: np.maximum(0, (1 - x) / x)
gain = G(F)
dom = gain.argmax(axis=0)
eta = es * fv * fj * fr
o = np.argsort(-eta, kind='stable')
k = lambda q: int(round(q * N))

print('Table IV: share (%) voltage / residual FF / current')
for name, a, b in n.TIERS:
    s = dom[o][int(a * N):max(int(round(b * N)), 1)]
    print(f'  {name:11s} n={len(s):6d}', [round(float(100 * (s == c).mean()), 1) for c in (0, 2, 1)])

print('Tables X and XI: median margin 1-F (V, J, R), median gap, near ties')
srt = np.sort(gain, axis=0)
gap = 100 * (srt[2] - srt[1])
for name, a, b in [('All', 0, N), ('Bottom 50%', k(.5), N), ('50-75', k(.25), k(.5)),
                   ('75-90', k(.1), k(.25)), ('90-95', k(.05), k(.1)), ('Top 5%', 0, k(.05))]:
    i = o[a:b]
    print(f'  {name:11s} n={b - a:6d}', np.round(np.median(100 * (1 - F[:, i]), axis=1), 1),
          round(float(np.median(gap[i])), 1), f'{100 * (gap[i] <= 2).mean():.0f}%')

pce = voc * jsc * ff
def logit(y, label):
    X = np.c_[np.ones(N), pce]
    nll = lambda b: -(y * (X @ b) - np.logaddexp(0, X @ b)).sum()
    r = minimize(nll, [0, 0], jac=lambda b: -X.T @ (y - 1 / (1 + np.exp(-X @ b))), method='BFGS')
    p = y.mean()
    ll0 = N * (p * np.log(p) + (1 - p) * np.log(1 - p))
    print(f'{label}: logistic slope {r.x[1]:.3f}, McFadden R2 {1 + r.fun / ll0:.3f}')

logit((dom == 0).astype(float), 'four factors')
jsq, vsq = n.sq_reference(eg)
d3 = G(np.stack([voc / vsq, fj, ff / n.ff0(vsq)])).argmax(axis=0)
print('three factors, bottom 50% / top 5%:',
      round(float(100 * (d3[o][k(.5):] == 0).mean()), 1), round(float(100 * (d3[o][:k(.05)] == 0).mean()), 1))
logit((d3 == 0).astype(float), 'three factors')

rng = np.random.default_rng(n.SEED)
same = []
for _ in range(50):
    s = rng.choice(N, 6000, replace=False)
    V = voc[s] * (1 + .005 * rng.standard_normal(6000))
    J = jsc[s] * (1 + .03 * rng.standard_normal(6000))
    Ff = ff[s] * (1 + .02 * rng.standard_normal(6000))
    a, b, c, _ = n.factors(V, J, Ff, eg[s])
    same.append((G(np.stack([a, b, c])).argmax(axis=0) == dom[s]).mean())
print(f'assignments unchanged under measurement noise: {100 * np.mean(same):.1f}%')

# resampling of whole publications
import pandas as pd
d = pd.read_csv(sys.argv[1], low_memory=False)
num = lambda c: pd.to_numeric(d[c], errors='coerce')
V, J, Ff, P = (num('JV_default_' + x) for x in ('Voc', 'Jsc', 'FF', 'PCE'))
E = num('Perovskite_band_gap')
gr = d['Perovskite_band_gap_graded'].astype(str).str.lower().isin(['true', '1'])
m = ((V > 0) & (J > 0) & (Ff > 0) & (P > 0) & E.notna() & ~gr & E.between(1, 2.5) & (V > .3) & (V < 2)
     & (J > 1) & (J < 40) & (Ff > .1) & (Ff < .95) & ((P - V * J * Ff).abs() <= 1))
assert m.sum() == N
pub = pd.factorize(d.loc[m, 'Ref_DOI_number'].astype(str))[0]
idx = [np.flatnonzero(pub == i) for i in range(pub.max() + 1)]
rng = np.random.default_rng(n.SEED)
T, dip = [], []
for _ in range(1000):
    s = np.concatenate([idx[i] for i in rng.integers(0, len(idx), len(idx))])
    x = (dom[s] == 0)[np.argsort(-eta[s], kind='stable')]
    L = len(x)
    top5 = x[:int(.05 * L)].mean()
    T.append(100 * (top5 - x[L // 2:].mean()))
    dip.append(100 * (x[:int(.01 * L)].mean() - top5))
print('publications', len(idx))
print('top 5% minus bottom half, 95% interval:', np.percentile(T, [2.5, 97.5]).round(1))
print('top 1% minus top 5%, 95% interval:', np.percentile(dip, [2.5, 97.5]).round(1))
