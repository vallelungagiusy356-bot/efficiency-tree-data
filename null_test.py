#!/usr/bin/env python3
"""
Structural null test for the performance dependence of the dominant channel.

Factors F_V (voltage x inherited FF0), F_J (current), F_R (residual FF) are
permuted independently within bandgap bins; efficiency is rebuilt from their
product and devices are ranked again.  T = voltage share(top 5%) - share(bottom 50%).
References: ASTM G-173 AM1.5G, 300 K, Green FF0 with n = 1.

Usage:  python null_test.py Perovskite_database_content_all_data.csv
"""
import sys
import numpy as np
import pandas as pd
from pvlib.spectrum import get_reference_spectra

Q, H, C, KB, T = 1.602176634e-19, 6.62607015e-34, 2.99792458e8, 1.380649e-23, 300.0
KT = KB * T / Q
SEED, N_PERM = 20261227, 2000
TIERS = [('All', 0, 1), ('Top 50%', 0, .5), ('Top 25%', 0, .25), ('Top 10%', 0, .10),
         ('Top 5%', 0, .05), ('Top 1%', 0, .01), ('Bottom 50%', .5, 1)]


def ff0(voc):
    v = voc / KT
    return (v - np.log(v + 0.72)) / (v + 1)


def sq_reference(eg):
    """J_SC (mA/cm2), V_OC (V) of the radiative limit for an array of gaps (eV)."""
    sp = get_reference_spectra(standard='ASTM G173-03')['global']
    wl, irr = sp.index.to_numpy(float), sp.to_numpy(float)       # nm, W/m2/nm
    flux = irr * (wl * 1e-9) / (H * C)                           # photons/m2/s/nm
    cum = np.concatenate([[0], np.cumsum((flux[1:] + flux[:-1]) / 2 * np.diff(wl))])
    jsc = Q * np.interp(1239.841984 / eg, wl, cum) * 0.1
    grid = np.unique(eg)
    j0 = []
    for g in grid:
        e = np.linspace(g, g + 1.0, 4000)
        f = (e * Q) ** 2 / np.expm1(e / KT)
        integral = ((f[1:] + f[:-1]) / 2 * np.diff(e * Q)).sum()
        j0.append(Q * 2 * np.pi / (H ** 3 * C ** 2) * integral * 0.1)
    j0 = np.interp(eg, grid, j0)
    return jsc, KT * np.log(jsc / j0 + 1)


def load(path):
    """Same seven filters as perovskite_filter.py."""
    d = pd.read_csv(path, low_memory=False)
    num = lambda c: pd.to_numeric(d[c], errors='coerce')
    voc, jsc, ff, pce = (num('JV_default_' + k) for k in ('Voc', 'Jsc', 'FF', 'PCE'))
    eg = num('Perovskite_band_gap')
    graded = d['Perovskite_band_gap_graded'].astype(str).str.lower().isin(['true', '1'])
    m = ((voc > 0) & (jsc > 0) & (ff > 0) & (pce > 0) & eg.notna() & ~graded
         & eg.between(1.0, 2.5) & (voc > .3) & (voc < 2) & (jsc > 1) & (jsc < 40)
         & (ff > .10) & (ff < .95) & ((pce - voc * jsc * ff).abs() <= 1.0))
    return tuple(x[m].to_numpy(float) for x in (voc, jsc, ff, eg))


def factors(voc, jsc, ff, eg):
    jsq, vsq = sq_reference(eg)
    fv = voc / vsq * ff0(voc) / ff0(vsq)
    eta_sq = jsq * vsq * ff0(vsq)          # % at 100 mW/cm2
    return fv, jsc / jsq, ff / ff0(voc), eta_sq


def shares(fv, fj, fr, eta_sq):
    """Voltage-dominated share (%) in each efficiency tier."""
    gain = np.maximum(0, (1 - np.stack([fv, fj, fr])) / np.stack([fv, fj, fr]))
    isv = (gain.argmax(axis=0) == 0)[np.argsort(-eta_sq * fv * fj * fr, kind='stable')]
    n = len(isv)
    return np.array([100 * isv[int(a * n):max(int(round(b * n)), 1)].mean() for _, a, b in TIERS])


def null_distribution(fv, fj, fr, eta_sq, eg, width, rng, n_perm=N_PERM):
    bins = np.zeros(len(eg), int) if width is None else np.floor(eg / width + 1e-9).astype(int)
    groups = [np.flatnonzero(bins == b) for b in np.unique(bins)]
    out = np.empty((n_perm, len(TIERS)))
    for k in range(n_perm):
        new = [f.copy() for f in (fv, fj, fr)]
        for f, src in zip(new, (fv, fj, fr)):
            for g in groups:
                f[g] = src[rng.permutation(g)]
        out[k] = shares(*new, eta_sq)
    return out, len(groups), sum(len(g) for g in groups if len(g) < 30)


def main(path):
    voc, jsc, ff, eg = load(path)
    fv, fj, fr, eta_sq = factors(voc, jsc, ff, eg)
    obs = shares(fv, fj, fr, eta_sq)
    t_obs = obs[4] - obs[6]
    print(f"devices: {len(eg)}   seed: {SEED}   permutations: {N_PERM}")
    print(f"factors above 1:  V {np.mean(fv > 1):.2%}  J {np.mean(fj > 1):.2%}  R {np.mean(fr > 1):.2%}")
    rows = []
    for width in (0.05, 0.02, 0.10, None):
        rng = np.random.default_rng(SEED)
        nd, nbins, small = null_distribution(fv, fj, fr, eta_sq, eg, width, rng)
        t = nd[:, 4] - nd[:, 6]
        p_hi = (1 + (t >= t_obs).sum()) / (len(t) + 1)
        p_lo = (1 + (t <= t_obs).sum()) / (len(t) + 1)
        print(f"\nbin width: {width} eV  ({nbins} bins, {small} devices in bins < 30)")
        for i, (name, _, _) in enumerate(TIERS):
            lo, med, hi = np.percentile(nd[:, i], [2.5, 50, 97.5])
            print(f"  {name:11s} observed {obs[i]:5.1f}   null {med:5.1f} [{lo:5.1f}, {hi:5.1f}]")
            rows.append((width, name, obs[i], med, lo, hi))
        print(f"  T observed {t_obs:.1f}   null {np.median(t):.1f}   "
              f"p(null >= obs) {p_hi:.4f}   p(null <= obs) {p_lo:.4f}")
    pd.DataFrame(rows, columns=['bin_eV', 'tier', 'observed', 'null_median', 'null_2.5', 'null_97.5']
                 ).to_csv('null_test_results.csv', index=False)


if __name__ == '__main__':
    main(sys.argv[1])
