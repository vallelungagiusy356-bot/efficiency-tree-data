#!/usr/bin/env python3
"""
Bandgap sensitivity of the dominant-channel classification
(Supplementary Tables XIII and XIV).

Usage:  python bandgap_sensitivity.py Perovskite_database_content_all_data.csv
Needs null_test.py in the same folder.
"""
import sys
import numpy as np
import null_test as n

# name, Eg (from the cell's EQE), F_SC, V ratio, FF0 ratio, residual FF (article, Table II)
RECORDS = [
    ('GaAs', 1.42, 0.9291, 0.9747, 0.9976, 0.9713),
    ('c-Si', 1.10, 0.9803, 0.8711, 0.9834, 1.0232),
    ('Perovskite', 1.55, 0.9782, 0.9414, 0.9948, 0.9322),
    ('CIGS', 1.09, 0.8922, 0.8653, 0.9824, 0.9445),
    ('CdTe', 1.42, 0.9438, 0.7574, 0.9721, 0.9129),
    ('Organic', 1.45, 0.8532, 0.7886, 0.9769, 0.9030),
]
OFFSETS = (-0.04, -0.02, 0.0, 0.02, 0.04)


def main(path):
    voc, jsc, ff, eg = n.load(path)
    rng = np.random.default_rng(1)
    cases = [(f'{d * 1000:+.0f} meV', d) for d in OFFSETS]
    cases.append(('random +/-40 meV', rng.uniform(-0.04, 0.04, len(eg))))
    print('offset | ' + ' | '.join(t[0] for t in n.TIERS))
    for name, d in cases:
        print(name, '|', ' | '.join(f'{x:.1f}' for x in n.shares(*n.factors(voc, jsc, ff, eg + d))))

    print('\nnull test, T = top 5% - bottom 50% (0.05 eV bins, 500 permutations)')
    for d in OFFSETS:
        f = n.factors(voc, jsc, ff, eg + d)
        s = n.shares(*f)
        nd, _, _ = n.null_distribution(*f, eg + d, 0.05, np.random.default_rng(n.SEED), 500)
        t, med = s[4] - s[6], np.median(nd[:, 4] - nd[:, 6])
        print(f'{d * 1000:+.0f} meV  observed {t:.1f}  null {med:.1f}  excess {t - med:.1f}')

    print('\nsix record devices: dominant channel')
    for name, g, fj, rv, r0, fr in RECORDS:
        j0, v0 = n.sq_reference(np.array([g]))
        out = []
        for d in OFFSETS:
            j1, v1 = n.sq_reference(np.array([g + d]))
            ratio_v = rv * v0[0] / v1[0]
            ratio_0 = r0 * n.ff0(v0[0]) / n.ff0(v1[0])
            ratios = {'voltage': ratio_v * ratio_0, 'current': fj * j0[0] / j1[0], 'residual FF': fr}
            gain = {k: max(0, (1 - x) / x) for k, x in ratios.items()}
            out.append(max(gain, key=gain.get))
        print(name, out)


if __name__ == '__main__':
    main(sys.argv[1])
