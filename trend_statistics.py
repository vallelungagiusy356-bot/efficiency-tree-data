#!/usr/bin/env python3
"""
Descriptive statistics for Datasets A and C, computed from the two CSV files:
Kendall tau, first crossing of each closure threshold, and a two-segment
(Chow) test on the voltage ratio. p-values are nominal (break chosen on the data).
Run from the repository folder:  python trend_statistics.py
"""
import numpy as np
import pandas as pd
from scipy.stats import kendalltau, f as fdist

V, FF, FSC = 'VOC/VOC,SQ (%)', 'FF/FF0 (%)', 'F_SC (%)'


def rss(x, y):
    return ((y - np.polyval(np.polyfit(x, y, 1), x)) ** 2).sum()


def chow(df):
    x, y = df.Year.to_numpy(float), df[V].to_numpy()
    n = len(x)
    splits = range(3, n - 2)          # at least three records per segment
    i = min(splits, key=lambda k: rss(x[:k], y[:k]) + rss(x[k:], y[k:]))
    s = rss(x[:i], y[:i]) + rss(x[i:], y[i:])
    F = ((rss(x, y) - s) / 2) / (s / (n - 4))
    a = np.polyfit(x[:i], y[:i], 1)[0]
    b = np.polyfit(x[i:], y[i:], 1)[0]
    print(f"Chow: break {int(x[i])}, F = {F:.2f}, p = {fdist.sf(F, 2, n - 4):.2g}, "
          f"slopes {a:.2f} / {b:.2f} points per year, {len(splits)} positions")


for name, path in [('GaAs', 'dataset_A_gaas_16_records.csv'),
                   ('c-Si', 'dataset_C_csi_19_envelope_points.csv')]:
    df = pd.read_csv(path)
    env = df[df['PCE (%)'] >= df['PCE (%)'].cummax()]   # record envelope
    print(f"\n{name}: {len(df)} records, envelope {len(env)}")
    for col in (FSC, V, FF):
        t, p = kendalltau(env.Year, env[col])
        print(f"tau {col}: {t:+.3f} (p = {p:.2g})")
    for th in (90, 92.5, 95, 97.5):
        first = {c: next(iter(df.Year[df[c] >= th]), 'never') for c in (FF, FSC, V)}
        print(f"threshold {th}%: " + ", ".join(f"{c} {y}" for c, y in first.items()))
    chow(env)
