"""Closure order: year from which each channel stays at or above a threshold on the record envelope (Tables XV-XVI).
Usage: python closure_order.py   (run in the folder with the dataset CSV files; needs pandas)"""
import pandas as pd
for f in ['dataset_A_gaas_16_records.csv','dataset_C_csi_19_envelope_points.csv']:
    a=pd.read_csv(f); d=a[a['PCE (%)']>=a['PCE (%)'].cummax()-1e-9].reset_index(drop=True); Y=d['Year']
    x={'F_SC':d['F_SC (%)']/100,'V_OC with FF0':d['VOC/VOC,SQ (%)']*d['FF0/FF0,SQ (%)']/1e4,'residual FF':d['FF/FF0 (%)']/100}
    print(f,len(d),'envelope points')
    for th in (.90,.925,.95,.975):
        print(' ',th,{k:next((int(Y[i]) for i in range(len(v)) if (v[i:]>=th).all()),None) for k,v in x.items()})
