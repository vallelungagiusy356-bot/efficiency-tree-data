#!/usr/bin/env python3
"""
Dataset C (c-Si): rebuild the 19-point record envelope (1977-2026).

127 'Crystalline Si Cells' rows -> 118 one-sun non-concentrator rows ->
per-year maximum -> 17-point running-maximum envelope (1977-2023)
+ 2 ISFH-certified LONGi HIBC records (2025: 27.9 %, 2026: 28.1 %; refs [30, 31]).

Reference set (Eg = 1.12 eV): etaSQ = 33.6 %, jscSQ = 43.5 mA/cm2, vocSQ = 0.886 V.
"""
import numpy as np
import pandas as pd

ETA_SQ, JSC_SQ, VOC_SQ, KT = 33.6, 43.5, 0.886, 25.692e-3

def FF0(voc):
    v = voc / KT
    return (v - np.log(v + 0.72)) / (v + 1)

FF0_SQ = FF0(VOC_SQ)

ISFH = [  # Year, PCE, F_SC (%), VOC ratio (%)  — as compiled in the paper's Supplementary Table 5
    (2025, 27.90, 98.86, 84.05),
    (2026, 28.10, 98.71, 83.69),
]

def build_envelope(xlsx_path, sheet='PIP & NREL data'):
    df = pd.read_excel(xlsx_path, sheet_name=sheet)
    si = df[df['Eff. Chart Material Class'].astype(str).str.strip() == 'Crystalline Si Cells'].copy()
    suns = pd.to_numeric(si['  Suns'], errors='coerce')
    ct = si['Eff. Chart Cell Type'].astype(str)
    one_sun = (suns.isna()) | (suns == 1)
    concentrator = ct.str.contains('concentrator', case=False) & ~ct.str.contains('non-concentrator', case=False)
    o = si[one_sun & ~concentrator].copy()
    print(f"Ledger: 127 -> {len(o)} one-sun non-concentrator")
    o['PCE'] = pd.to_numeric(o['Combined efficiency (%)'], errors='coerce')
    o = o.dropna(subset=['PCE']).sort_values('Year')
    best = o.loc[o.groupby('Year')['PCE'].idxmax()]
    env = best[best.PCE >= best.PCE.cummax() - 1e-9]
    assert len(env) == 17, f"expected 17 envelope points, got {len(env)}"
    print(f"Envelope: 17 points (1977-2023) + 2 ISFH records = 19")
    return env

def decompose(env):
    rows = []
    for _, r in env.iterrows():
        pce = float(r['PCE']); voc = float(r['VOC (V)'])
        ff = float(r['FF (%)']); ff = ff / 100 if ff > 1.5 else ff
        jsc = pce / (voc * ff)
        rows.append(dict(Year=int(r['Year']), Group=str(r['Group(s)']), PCE=pce,
                         VOC=voc, JSC=jsc, FF=ff, Provenance='NREL/PIP chart'))
    for yr, pce, fsc, vr in ISFH:
        voc = VOC_SQ * vr / 100
        jsc = JSC_SQ * fsc / 100
        rows.append(dict(Year=yr, Group='LONGi (ISFH-certified HIBC)', PCE=pce,
                         VOC=voc, JSC=jsc, FF=pce / (voc * jsc),
                         Provenance='ISFH via refs [30,31]'))
    df = pd.DataFrame(rows)
    df['F_SC (%)'] = (100 * df.JSC / JSC_SQ).round(2)
    df['VOC/VOC,SQ (%)'] = (100 * df.VOC / VOC_SQ).round(2)
    df['FF0/FF0,SQ (%)'] = (100 * df.VOC.apply(FF0) / FF0_SQ).round(2)
    df['FF/FF0 (%)'] = (100 * df.FF / df.VOC.apply(FF0)).round(2)
    df['eta/etaSQ (%)'] = (100 * df.PCE / ETA_SQ).round(2)
    return df

if __name__ == '__main__':
    import sys
    env = build_envelope(sys.argv[1] if len(sys.argv) > 1 else 'cell-efficiency-data-table.xlsx')
    df = decompose(env)
    print(df.round(2).to_string(index=False))
    df.round(4).to_csv('../data/dataset_C_csi_19_envelope_points.csv', index=False)
