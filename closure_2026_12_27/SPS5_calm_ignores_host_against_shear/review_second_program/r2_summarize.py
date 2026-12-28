"""SPS5 blind second program: collect fits into r2_result.json (and the tables used by r2_RESULT.md)."""
import os
import json
import numpy as np
import r2_halo as h

HERE = os.path.dirname(os.path.abspath(__file__))
F = json.load(open(os.path.join(HERE, 'r2_fits.json')))
R = np.load(os.path.join(HERE, 'cache_r2', 'r2_R_tables.npz'))
diag = json.load(open(os.path.join(HERE, 'r2_R_diag.json')))


def d_of(label):
    fit = label.split('|')[0]
    base = F.get(f'{fit}|newton')
    if label not in F or base is None:
        return None
    return F[label]['chi2'] - base['chi2']


def word(d, robust):
    rob = [r for r in robust if r is not None]
    if d >= 9 and all(r >= 9 for r in rob):
        return 'EXCLUDED'
    if d >= 4:
        return 'STRAINED'
    if d < 4 and all(r < 9 for r in rob):
        return 'ALLOWED'
    return 'CANNOT TELL'


out = {'newton': {k: F[k] for k in F if k.endswith('|newton')}, 'rows': {}, 'R_z0.3': {}, 'verdict': {}}
iz = int(np.argmin(abs(R['z'] - 0.3)))
for key in R.files:
    if '|' in key or key == 'zero':
        out['R_z0.3'][key] = {str(k): float(np.interp(np.log(k), np.log(R['k']), R[key][iz])) for k in (0.1, 0.3, 1, 3)}
for lab in F:
    if lab.endswith('|newton'):
        continue
    out['rows'][lab] = dict(d=d_of(lab), sigma8=F[lab]['sigma8'], logT=F[lab]['logT'], A_IA=F[lab]['A_IA'],
                            chi2=F[lab]['chi2'], chi2_data=F[lab]['chi2_data'], chi2_dz=F[lab]['chi2_dz'],
                            chi2_s8=F[lab]['chi2_s8'], sigma8_on_lower_edge=bool(F[lab]['sigma8'] < 0.1501))
for foot in ['canonical', 'alt']:
    for v in ['a1', 'a3_eps0.1']:
        d = d_of(f'lowered|{foot}|{v}')
        rob = {r: d_of(f'lowered_{r}|{foot}|{v}') for r in ['ampfree', 'noIA', 'nzwide']}
        rob['half'] = d_of(f'lowered|{foot}|{v}_half')
        if d is None:
            continue
        w = word(d, list(rob.values()))
        others = {'floored': d_of(f'floored|{foot}|{v}'), 'V12': d_of(f'lowered|{foot}|{v}_V12')}
        if v.startswith('a3'):
            others['eps0.01'] = d_of(f'lowered|{foot}|a3_eps0.01')
            others['eps1'] = d_of(f'lowered|{foot}|a3_eps1')
        ow = {k: word(x, list(rob.values()) if k != 'floored' else []) for k, x in others.items() if x is not None}
        frag = any(x != w for x in ow.values())
        out['verdict'][f'{foot}|{v}'] = dict(d_lowered=d, robust_d=rob, word=w + (' (FRAGILE by my rows)' if frag else ''),
                                             other_rows_d=others, other_rows_word=ow,
                                             robust_rows_not_done=['large scales only'],
                                             rows_of_frozen_fragile_list_not_done=['V1 to V10', 'DES Y1'])
out['K3_point_host_step'] = h.k3_check()
out['R_diag'] = diag
out['zero_mutation_d'] = d_of('lowered|zero_mutation')
json.dump(out, open(os.path.join(HERE, 'r2_result.json'), 'w'), indent=1)
print(json.dumps(out['verdict'], indent=1))
print('zero mutation d', out['zero_mutation_d'])
