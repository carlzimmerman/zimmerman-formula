#!/usr/bin/env python3
"""QSG3R grader: labels per footing from the frozen rules (FROZEN_CRITERIA.md section 5), first kill per reading, and
the MUTATE arms (MUT-P, MUT-I, MUT-L) in separate files.

    python3 grade.py -> grade.out / .json and grade_MUTATE.out / .json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
"""
import json
import qsg3r_lib as L

J = lambda n: json.load(open(L.HERE / f'{n}.json'))
s1, s1m, s1b, s2, s2m, s3 = (J('s1_fold_bound'), J('s1_fold_bound_MUTATE'), J('s1b_dust_ka3'), J('s2_shape_spin'),
                             J('s2_shape_spin_MUTATE'), J('s3_growth_kills'))


def grade(f, s1x, s2x, kills_on=True):
    ka1 = s1['ka'][f'KA1_{f}']['pass']; ka3 = s1b['pass']; ka6 = s1['ka']['KA6']['pass']
    ka2 = s2['ka'][f'KA2_{f}']['pass']; ka4 = s2['ka'][f'KA4_{f}']['pass']; ka5 = s3['ka']['KA5']['pass']
    P_bites = s1x['P'][f]['K4_bites_S0']
    I_bites = s2x['I'][f]['K4_bites']
    k = s3[f]['I0']
    fk_hole = k['first_kill_s'] if kills_on else 'none'          # kill tests for a hole = the S0 core charge
    fP = 'K4' if P_bites else fk_hole
    fI = 'K4' if I_bites else fk_hole
    if not ka1:
        label = 'NO VERDICT (KA1)'
    elif not (ka3 and ka6):
        label = 'NO VERDICT (P: KA3/KA6)'
    elif P_bites and I_bites:
        label = 'H-FOLD EXCLUDED'
    elif P_bites:
        label = 'H-FOLD EXCLUDED' if fI != 'none' else 'H-FOLD ALLOWED ONLY IF a term beyond action (A) lifts the flux cap and the dust pressure'
    else:
        label = 'H-FOLD CONSISTENT' if fP == 'none' else 'H-FOLD EXCLUDED'
    return {'label': label + ' (NOT ADOPTED)', 'first_kill': {'P': fP, 'I': fI, 'I0_seed_only': k['first_kill_s'],
            'I0_radial': k['first_kill_r']}, 'K4_bites': {'P': P_bites, 'I': I_bites},
            'ka': {'KA1': ka1, 'KA2': ka2, 'KA3': ka3, 'KA4': ka4, 'KA5': ka5, 'KA6': ka6}}


res = {}
out = [f'QSG3R grade. {L.HEAD}', '']
for f in L.FOOTS:
    g = grade(f, s1, s2); res[f] = g
    P = s1['P'][f]['eps1.0_zi10']
    pmax = max(v['mu'][str(mu)]['K4']['1000.0']['max_ratio'] for v in P.values() for mu in L.MU_MPC)
    p104 = P['10.45']['mu'][str(8.9e6)]['cells']
    I = s2['I'][f]['10.45']
    imax = max(s2['I'][f][str(l)]['K4']['1000.0']['max_ratio'] for l in L.LOGMB)
    g['deciding'] = {
        'P_max_Mcap_over_M_C1e3_all_mu_mass': pmax,
        'P_mu8.9e6_logMb10.45_M_in_1e3Rs(1e4)': p104['1e3Rs(1.00e+04)']['cap_gen'],
        'P_mu8.9e6_logMb10.45_M_in_1pc_0.01pc': [p104['1pc']['cap_gen'], p104['0.01pc']['cap_gen']],
        'P_mu_needed_perMpc_range': [min(v['mu_needed_perMpc'] for v in P.values()), max(v['mu_needed_perMpc'] for v in P.values())],
        'I_max_Mcap_over_M_C1e3': imax,
        'I_logMb10.45_M_in_1e3Rs(1e4)': {k_: I['table'][k_]['1e3Rs(1.00e+04)'] for k_ in ('I-a', 'I-b', 'I-c')},
        'I_logMb10.45_M_in_1pc': {k_: I['table'][k_]['1pc'] for k_ in ('I-a', 'I-b', 'I-c')},
        'M_core': I['M_core'], 'I0_hole_seed': s3[f]['I0']['M_seed']}
    d = g['deciding']
    out.append(f'{f}: **{g["label"]}**')
    out.append(f'  first kill: P {g["first_kill"]["P"]}, I {g["first_kill"]["I"]}, I0 (reported, no label) seed only '
               f'{g["first_kill"]["I0_seed_only"]}, with radial infall {g["first_kill"]["I0_radial"]}')
    out.append(f'  P: max over mu_K, mass and M of M_cap(1e3 Rs(M))/M = {pmax:.1e}; at mu_K 8.9e6, log M_b 10.45: '
               f'{d["P_mu8.9e6_logMb10.45_M_in_1e3Rs(1e4)"]:.2f} Msun inside 1e3 Rs(1e4) (need 1e4); mu_K needed '
               f'{d["P_mu_needed_perMpc_range"][0]:.1e}-{d["P_mu_needed_perMpc_range"][1]:.1e} per Mpc')
    out.append(f'  I: max M_cap(1e3 Rs(M))/M = {imax:.1e}; inside 1e3 Rs(1e4) at log M_b 10.45: ' + ', '.join(
        f'{k_} {v:.1e}' for k_, v in d['I_logMb10.45_M_in_1e3Rs(1e4)'].items()) + ' Msun; inside 1 pc: ' + ', '.join(
        f'{k_} {v:.0f}' for k_, v in d['I_logMb10.45_M_in_1pc'].items()))
    out.append(f'  known answers: ' + ', '.join(f'{k_} {"PASS" if v else "FAIL"}' for k_, v in g['ka'].items()))
out += ['', L.HEAD]
L.write('grade', out, res)
print('\n'.join(out))

# MUTATE arms
mres = {}
mo = [f'QSG3R grade, MUTATE arms. {L.HEAD}', '']
for f in L.FOOTS:
    prim = res[f]
    mp = grade(f, s1m, s2)          # MUT-P
    mi = grade(f, s1, s2m)          # MUT-I
    ml = grade(f, s1m, s2m, kills_on=False)   # MUT-L
    chk = {'MUT-P flips K4 in P': prim['K4_bites']['P'] and not mp['K4_bites']['P'],
           'MUT-P moves P first kill off K4': prim['first_kill']['P'] == 'K4' and mp['first_kill']['P'] != 'K4',
           'MUT-I flips K4 in I': prim['K4_bites']['I'] and not mi['K4_bites']['I'],
           'MUT-L flips the label to CONSISTENT': prim['label'] != ml['label'] and ml['label'].startswith('H-FOLD CONSISTENT')}
    mres[f] = {'MUT-P': mp, 'MUT-I': mi, 'MUT-L': ml, 'checks': chk}
    mo.append(f'{f}: primary {prim["label"]}; MUT-P {mp["label"]} (P first kill {mp["first_kill"]["P"]}); '
              f'MUT-I {mi["label"]} (I first kill {mi["first_kill"]["I"]}); MUT-L {ml["label"]}')
    mo.append('  ' + '; '.join(f'{k_}: {"BITES (as required)" if v else "DOES NOT BITE"}' for k_, v in chk.items()))
mo += ['', L.HEAD]
L.write('grade_MUTATE', mo, mres)
print('\n'.join(mo))
