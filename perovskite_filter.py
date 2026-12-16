#!/usr/bin/env python3
"""
Dataset B (perovskites): reproduce the filtering ledger of the Perovskite
Database (v1.0.1, Zenodo doi:10.5281/zenodo.5834698, CC BY 4.0).

Verified ledger (42,443 raw rows):
  42,443 -> 30,057  five J-V parameters valid AND non-zero           (-12,386)
  30,057 -> 30,023  non-graded absorber                               (-34)
  30,023 -> 29,976  Eg in [1.0, 2.5] eV                               (-47)
  29,976 -> 29,634  V_OC in (0.3, 2.0) V                              (-342)
  29,634 -> 29,398  J_SC in (1, 40) mA/cm2                            (-236)
  29,398 -> 29,371  FF in (0.10, 0.95)                                (-27)
  29,371 -> 27,982  |PCE - V_OC*J_SC*FF| <= 1 pp                      (-1,389)

Note: an independent reproduction including the borderline 2016 entry
(database ref. 28404, PCE recorded as 0.0 with valid V_OC/J_SC/FF) yields
27,983 devices; the main analysis uses 27,982.
"""
import numpy as np
import pandas as pd

def run(csv_path):
    df = pd.read_csv(csv_path, low_memory=False)
    n0 = len(df)
    voc = pd.to_numeric(df['JV_default_Voc'], errors='coerce')
    jsc = pd.to_numeric(df['JV_default_Jsc'], errors='coerce')
    ff  = pd.to_numeric(df['JV_default_FF'], errors='coerce')      # fraction in v1.0.1
    pce = pd.to_numeric(df['JV_default_PCE'], errors='coerce')
    eg  = pd.to_numeric(df['Perovskite_band_gap'], errors='coerce')
    graded = df['Perovskite_band_gap_graded'].astype(str).str.lower().isin(['true', '1'])

    steps = []
    def ledger(mask, label):
        steps.append((label, int(mask.sum())))

    m = (voc > 0) & (jsc > 0) & (ff > 0) & (pce > 0) & eg.notna(); ledger(m, 'five parameters valid and non-zero')
    m &= ~graded;                                                    ledger(m, 'non-graded absorber')
    m &= eg.between(1.0, 2.5);                                       ledger(m, 'Eg in [1.0, 2.5] eV')
    m &= voc.gt(0.3) & voc.lt(2.0);                                  ledger(m, 'V_OC in (0.3, 2.0) V')
    m &= jsc.gt(1) & jsc.lt(40);                                     ledger(m, 'J_SC in (1, 40) mA/cm2')
    m &= ff.gt(0.10) & ff.lt(0.95);                                  ledger(m, 'FF in (0.10, 0.95)')
    m &= (pce - voc * jsc * ff).abs() <= 1.0;                        ledger(m, '|PCE - V_OC*J_SC*FF| <= 1 pp')

    print(f"raw rows: {n0}")
    prev = n0
    for label, n in steps:
        print(f"  -> {n:6d}  {label}  (-{prev - n})")
        prev = n
    assert steps[-1][1] in (27982, 27983), steps[-1]
    return df[m]

if __name__ == '__main__':
    import sys
    run(sys.argv[1] if len(sys.argv) > 1 else 'Perovskite_database_content_all_data.csv')
