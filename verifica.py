"""Runs the analysis scripts and compares their output with the numbers in the article and supplement.
Usage: python verifica.py [perovskite_database.csv[.gz]] [cell-efficiency-data-table.xlsx]"""
import sys, subprocess, re
args = sys.argv[1:]
db = next((a for a in args if a.endswith(('.csv', '.csv.gz'))), None)
xl = next((a for a in args if a.endswith('.xlsx')), None)
ok, bad = 0, []

def run(script, *a):
    print(f'\n=== {script}', flush=True)
    r = subprocess.run([sys.executable, script, *a], capture_output=True, text=True)
    if r.returncode:
        print(r.stderr[-1500:])
    return ' '.join(r.stdout.split())

def check(out, label, expected):
    global ok
    good = ' '.join(expected.split()) in out
    print(('  OK  ' if good else '  NO  ') + label)
    if good: ok += 1
    else: bad.append(label)

o = run('record_devices.py')
for name, row in [('GaAs', 'gains V 2.8 J 7.6 FF 2.9'), ('c-Si', 'gains V 16.7 J 2.0 FF 0.0'),
                  ('Perovskite', 'gains V 6.8 J 2.2 FF 7.3'), ('CIGS', 'gains V 17.6 J 12.1 FF 5.9'),
                  ('CdTe', 'gains V 35.8 J 6.0 FF 9.5'), ('Organic', 'gains V 29.8 J 17.2 FF 10.7')]:
    seg = o[o.find(name + ': Eg'):][:200]
    check(seg, f'Table III, {name}', row)
for name, row in [('GaAs', 'J 13.1 | J 10.4 | J 7.6 | J 4.9 | V 6.5'), ('CIGS', 'J 15.4 | V 14.7 | V 17.6 | V 20.6 | V 23.5'),
                  ('Perovskite', 'J 7.4 | FF 7.3 | FF 7.3 | V 8.5 | V 10.2')]:
    check(o, f'Table XIV, {name}', row)

o = run('trend_statistics.py')
check(o, 'c-Si Kendall tau, voltage', '+0.906')
check(o, 'c-Si break year 1994', 'break 1994, F = 59.56')

o = run('closure_order.py')
check(o, 'GaAs closure at 95%', "0.95 {'F_SC': None, 'V_OC with FF0': 2010, 'residual FF': 2011}")
check(o, 'c-Si closure at 95%', "0.95 {'F_SC': 1987, 'V_OC with FF0': None, 'residual FF': 1994}")

if db:
    o = run('perovskite_filter.py', db)
    check(o, 'filter: 27982 devices', '-> 27982')
    o = run('null_test.py', db)
    check(o, 'Table XII, observed T', 'T observed 44.3')
    o = run('bandgap_sensitivity.py', db)
    check(o, 'Table XIII, +40 meV', '+40 meV observed 50.8 null 49.3 excess 1.5')
    o = run('perovskite_statistics.py', db)
    check(o, 'three factors, 19.8 -> 56.4', '19.8 56.4')
    check(o, 'noise test 92.3%', '92.3%')
    check(o, 'bootstrap 40.4-48.3', '[40.4 48.3]')
    o = run('perovskite_within_publication.py', db)
    check(o, 'within publications, observed 20.9', '20.9 points')
    check(o, 'within publications, method only 22.2', 'median 22.2')
else:
    print('\nDatabase perovskiti non caricato: controlli sulle perovskiti saltati.')

if xl:
    import pandas as pd
    for script, new, old in [('gaas_decomposition.py', 'rebuilt_dataset_A.csv', 'dataset_A_gaas_16_records.csv'),
                             ('csi_envelope.py', 'rebuilt_dataset_C.csv', 'dataset_C_csi_19_envelope_points.csv')]:
        run(script, xl)
        try:
            n, m = pd.read_csv(new), pd.read_csv(old)
            print(f'  righe ricostruite {len(n)}, righe pubblicate {len(m)}')
            same = len(n) == len(m) and abs(n['PCE'].values - m['PCE (%)'].values).max() < 0.01 if 'PCE' in n else \
                   len(n) == len(m) and abs(n['PCE (%)'].values - m['PCE (%)'].values).max() < 0.01
            print(('  OK  ' if same else '  NO  ') + f'{old} ricostruito dal file NREL')
            if same: ok += 1
            else: bad.append(old)
        except Exception as e:
            print('  NO ', e); bad.append(old)

print(f'\n===== RISULTATO: {ok} controlli superati, {len(bad)} non superati')
for b in bad: print('  da controllare:', b)
