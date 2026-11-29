#!/usr/bin/env python3
"""QSG4 grade: route labels per footing, the overall word for the fold seed, MUTATE check, E3 summaries.

    nice -n 15 env OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 qsg4_grade.py -> qsg4_grade.out / qsg4_grade.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, re, time
from pathlib import Path
import qsg4_lib as L

T0 = time.time()
H = L.HERE
P = L.Log(H / 'qsg4_grade.out')
J = lambda n: json.load(open(H / n))
KA, E1, E2, E3 = J('qsg4_ka.json'), J('qsg4_e1.json'), J('qsg4_e2.json'), J('qsg4_e3.json')
E1M, E3M = J('qsg4_e1_MUTATE.json'), J('qsg4_e3_MUTATE.json')
P('QSG4 grade. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P(f'Known answers all pass: {KA["all_pass"]} (KA1-KA7). Criteria sha256 {KA["provenance"]["criteria_sha256"][:16]}...; '
  f'QSG3 library copy identical: {KA["copy_identical"]}.')
RES = {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.', 'ka_pass': KA['all_pass'],
       'footings': {}}
for f in L.FOOTINGS:
    lab = {'E1': E1['footings'][f]['label'], 'E2': E2['footings'][f]['label'], 'E3': E3['footings'][f]['label']}
    if not KA['all_pass']:
        lab = {k: 'NO VERDICT' for k in lab}
    words = [v.split(' [')[0].split(' (')[0] for v in lab.values()]
    if any(w == 'ROUTE OPEN' for w in words):
        overall = 'CONSISTENT'
    elif any(w.startswith('OPEN ONLY IF') for w in words):
        overall = 'ALLOWED ONLY IF ' + ' | '.join(v for v in lab.values() if v.startswith('OPEN ONLY IF'))
    elif all(w.startswith('ROUTE CLOSED') for w in words):
        overall = 'H-FOLD+ EXCLUDED'
    else:
        overall = 'NO VERDICT'
    mut = {'MUT-1 (E3)': (E3['footings'][f]['label'], E3M['footings'][f]['label']),
           'MUT-2 (E1)': (E1['footings'][f]['label'], E1M['footings'][f]['label'])}
    P(f'\n== {f} ==')
    for k, v in lab.items():
        P(f'  {k}: {v}')
    P(f'  OVERALL (fold seed): {overall} (NOT ADOPTED).')
    for k, (a, b) in mut.items():
        P(f'  {k}: {a}  ->  {b}  : {"BITES (label changes)" if a != b else "DOES NOT BITE"}')
    # E3 summaries for the record
    rows = [r for r in E3['footings'][f]['rows'] if r.get('fold_specific') and 'variants' in r and r['prof'] == 'U']
    gate = [(r, t, v) for r in rows for t, v in r['variants'].items() if t in ('S1', 'S2')]
    by_s = {}
    for r, t, v in gate:
        b = by_s.setdefault(r['s'], {'n': 0, 'n10': 0, 'max_dv': 0.0, 'max_ratio': 0.0, 'n_pre_range': [1e99, 0]})
        b['n'] += 1
        b['n10'] += int(v['eta_v4'] >= 0.25 or v['eta_phi4'] * min(1, v['dt_fold_myr'] / v['t_sc_myr']) >= 0.1)
        b['max_dv'] = max(b['max_dv'], v['dv4']); b['max_ratio'] = max(b['max_ratio'], v['dv4'] / v['v_trig'])
        b['n_pre_range'] = [min(b['n_pre_range'][0], v['n_pre4']), max(b['n_pre_range'][1], v['n_pre4'])]
    P('  E3 gate rows (U, S1/S2) by core size s: ' + '; '.join(
        f's {s:g}: {b["n"]} rows, {b["n10"]} at the 10 % level, max dv(r_4) {b["max_dv"]:.3g} km/s, max dv/v_trig '
        f'{b["max_ratio"]:.3g}, n_pre {b["n_pre_range"][0]:.2g}-{b["n_pre_range"][1]:.2g} cm^-3' for s, b in sorted(by_s.items())))
    sup = {}
    for r, t, v in gate:
        sup[t] = sup.get(t, 0) + 1
    P(f'  E3 gate rows by supply: {sup}; SHARED rows (mu_K r_b > 0.3, TIED with LCDM): {E3["footings"][f]["n_shared"]}.')
    RES['footings'][f] = {'labels': lab, 'overall': overall, 'mutate': {k: {'primary': a, 'mutated': b, 'bites': a != b}
                                                                         for k, (a, b) in mut.items()}, 'E3_by_s': by_s}
# compute tally from every stage log (real seconds), including superseded runs
tally = {}
for p in sorted(H.glob('*.err')):
    m = re.search(r'([\d.]+) real', p.read_text())
    if m:
        tally[p.name] = float(m.group(1))
RES['compute_s'] = tally
P('\nCompute (real seconds, every stage log in this folder): ' + ', '.join(f'{k} {v:.1f}' for k, v in tally.items())
  + f'; sum {sum(tally.values()):.1f} s. Not in a log: one superseded E3 rerun (2.5 s, console) and this grade.')
RES['wall_s'] = time.time() - T0
P(f'Wall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P.close()
L.json_dump(RES, H / 'qsg4_grade.json')
