#!/usr/bin/env python3
"""
Dataset A (GaAs): rebuild the 16-record one-sun GaAs sample from the NREL/PIP
Best Research-Cell Efficiency Chart and compute the four-factor decomposition.

Input : 'PIP & NREL data' sheet of the chart workbook (cell-efficiency-data-table.xlsx)
Output: rebuilt_dataset_A.csv + printed decomposition table

Reference set (Guillemoles et al., Nat. Photonics 13, 501 (2019), Eg = 1.42 eV):
    etaSQ = 33.25 %, jscSQ = 32.1 mA/cm2, vocSQ = 1.157 V
"""
import numpy as np
import pandas as pd

JSC_SQ, VOC_SQ, KT = 32.1, 1.157, 25.692e-3
ETA_SQ = JSC_SQ * VOC_SQ * (VOC_SQ/KT - np.log(VOC_SQ/KT + 0.72)) / (VOC_SQ/KT + 1)   # 33.25 %

def FF0(voc):
    v = voc / KT
    return (v - np.log(v + 0.72)) / (v + 1)

FF0_SQ = FF0(VOC_SQ)

def build_sample(xlsx_path, sheet='PIP & NREL data'):
    df = pd.read_excel(xlsx_path, sheet_name=sheet)
    g = df[df['Eff. Chart Material Class'].astype(str).str.strip() == 'Single-Junction GaAs'].copy()
    suns = pd.to_numeric(g['  Suns'], errors='coerce')
    desc = g['Detailed description'].astype(str)
    voc = pd.to_numeric(g['VOC (V)'], errors='coerce')

    conc     = suns.notna() & (suns != 1)                                   # 13 concentrator rows
    inp      = desc.str.contains('InP', case=False) & ~conc & ~desc.str.contains('GaInP', case=False)
    gainp    = desc.str.contains('GaInP', case=False) & ~conc & (voc > 1.4)  # 3 GaInP-misclassified
    gainp_hj = desc.str.contains('GaInP', case=False) & ~conc & ~(voc > 1.4) # 2 heterojunctions
    rti      = desc.str.contains('multicrystalline', case=False) & ~conc     # RTI 1995
    keep = ~(conc | inp | gainp | gainp_hj | rti)
    assert keep.sum() == 16, f"expected 16 records, got {keep.sum()}"
    print(f"Exclusion ledger: concentrators {conc.sum()}, InP {inp.sum()}, GaInP {gainp.sum()}, "
          f"GaInP/GaAs heterojunctions {gainp_hj.sum()}, multicrystalline {rti.sum()} -> retained {keep.sum()}")
    return g[keep].copy()

def decompose(A):
    rows = []
    for _, r in A.iterrows():
        pce = float(r['Combined efficiency (%)'])
        voc = float(r['VOC (V)'])
        ff = float(r['FF (%)'])
        ff = ff / 100 if ff > 1.5 else ff
        jsc = pce / (voc * ff)                      # uniform rule: JSC from the PCE identity
        rows.append(dict(Year=int(r['Year']), Group=str(r['Group(s)']), PCE=pce,
                         VOC=voc, JSC=jsc, FF=ff,
                         F_SC=100 * jsc / JSC_SQ, VOC_ratio=100 * voc / VOC_SQ,
                         FF0_ratio=100 * FF0(voc) / FF0_SQ, FF_FF0=100 * ff / FF0(voc),
                         eta_etaSQ=100 * pce / ETA_SQ))
    return pd.DataFrame(rows)

if __name__ == '__main__':
    import sys
    A = build_sample(sys.argv[1] if len(sys.argv) > 1 else 'cell-efficiency-data-table.xlsx')
    df = decompose(A)
    resid = (df.eta_etaSQ - df.F_SC/100 * df.VOC_ratio/100 * df.FF0_ratio/100 * df.FF_FF0/100 * 100).abs()
    print(f"Max algebraic-closure residual: {resid.max():.3f} pp")
    print(df.round(2).to_string(index=False))
    df.round(4).to_csv('rebuilt_dataset_A.csv', index=False)
