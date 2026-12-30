#!/usr/bin/env python3
"""
Dataset C (c-Si): rebuild the 19-point record envelope (1977-2026).

127 'Crystalline Si Cells' rows -> 118 one-sun non-concentrator rows ->
per-year maximum -> 17-point running-maximum envelope (1977-2023)
+ 2 ISFH-certified LONGi records (2025: 27.9 %, 2026: 28.3 %, efficiency tables Version 69).

Reference set (Eg = 1.12 eV): etaSQ = 33.59 %, jscSQ = 43.5 mA/cm2, vocSQ = 0.886 V.
"""
import numpy as np
import pandas as pd

JSC_SQ, VOC_SQ, KT = 43.5, 0.886, 25.692e-3
ETA_SQ = JSC_SQ * VOC_SQ * (VOC_SQ/KT - np.log(VOC_SQ/KT + 0.72)) / (VOC_SQ/KT + 1)   # 33.59 %

def FF0(voc):
    v = voc / KT
    return (v - np.log(v + 0.72)) / (v + 1)

FF0_SQ = FF0(VOC_SQ)

ISFH = [  # Year, PCE, VOC (V), JSC (mA/cm2), FF, group: certified values
    (2025, 27.90, 0.7447, 43.00, 0.8712, 'LONGi (ISFH-certified HIBC)'),
    (2026, 28.30, 0.7472, 43.36, 0.873, 'LONGi (ISFH-certified HTBC)'),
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
    assert len(env) == 17, f"expected 17 envelope points, got {len(env)}: use the chart release with 127 c-Si rows (see README)"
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
    for yr, pce, voc, jsc, ff, group in ISFH:
        rows.append(dict(Year=yr, Group=group, PCE=pce, VOC=voc, JSC=jsc, FF=ff,
                         Provenance='ISFH-certified record'))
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
    df.round(4).to_csv('rebuilt_dataset_C.csv', index=False)
