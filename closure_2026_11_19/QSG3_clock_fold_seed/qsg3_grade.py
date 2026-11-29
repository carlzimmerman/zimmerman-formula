#!/usr/bin/env python3
"""QSG3 T3 and the kill tests K4, K1, K2, K3; labels per footing (FROZEN_CRITERIA.md sections 4-5, AMENDMENT_A1).

    nice -n 15 env OMP_NUM_THREADS=1 python3 qsg3_grade.py -> qsg3_grade.out / qsg3_grade.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
from pathlib import Path
import numpy as np
import qsg3_lib as L

HERE = Path(__file__).resolve().parent
T0 = time.time()
OUT = []
KA = json.load(open(HERE / 'qsg3_ka.json'))
FO = json.load(open(HERE / 'qsg3_focus.json'))
SH = json.load(open(HERE / 'qsg3_shape.json'))
QSO1 = (10 ** 6.9, 10 ** 7.3, 10 ** 7.7)
M33_LIM, M33_MB = 1500.0, 8.6e9
RHO_BH_MAX = 6.5e5 * (0.674 / 0.7) ** 2         # Marconi et al. 2004 upper end, h-scaled (h of the fit files, 0.674)
LRD_LO = 1e-5


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)


P('QSG3 grade. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P(f'Known answers: KA1 {KA["KA1"]["pass"]}, KA2 {KA["KA2"]["pass"]}, KA3 {KA["KA3"]["pass"]} (bound clause holds in every read; '
  f'attainment clause fails at alt 3 pc, AMENDMENT_A1: labels rest on the bound), KA4 {KA["KA4"]["pass"]}, KA5 {KA["KA5"]["pass"]}.')
ka3_bound = all(v['ratio'] <= 1 + 1e-3 for f in KA['KA3']['rows'] for v in KA['KA3']['rows'][f]['reads'].values())
ka_ok = KA['KA1']['pass'] and KA['KA2']['pass'] and KA['KA4']['pass'] and KA['KA5']['pass'] and ka3_bound
RES = {'ka_labels_rest_on_pass': ka_ok, 'footings': {}}
tedd = L.t_edd_gyr()
P(f't_Edd = {tedd:.4f} Gyr; Salpeter e-fold at eps 0.1: {tedd * 0.1 / 0.9 * 1e3:.1f} Myr.')

for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    t7 = cos.t_of_a(1 / 8.04) * L.TU
    rows = [r for r in FO['rows'] if r['footing'] == f]
    srows = [r for r in SH['rows'] if r['footing'] == f]
    fs, ss = FO['summary'][f], SH['summary'][f]
    # ---------------- K4 (V-action) ----------------
    k4_ns1 = fs['action_hole_any_NS1']           # T2's V-action = min(triaxial naive, ceiling) <= both; neither makes a hole
    k4_ns1000 = fs['action_hole_any_NS1000'] or False
    k4 = 'SURVIVES' if k4_ns1 else 'FAILS'
    big1 = [(r, k, a) for r in rows for k, a in r['action'].items() if a['deliver_1pc'] >= 1e4]
    P(f'\n== {f} == (t at z 7.04 = {t7:.3f} Gyr)')
    P(f'K4 (V-action): {k4} at N_S 1; hole at N_S 1e3 anywhere: {k4_ns1000}. Most the fold delivers inside the would-be hole: '
      f'{fs["action_max_deliver_over_M_at_RS_NS1"]:.1e} of the needed mass (N_S 1), {fs["action_max_deliver_over_M_at_RS_NS1000"]:.1e} '
      f'(N_S 1e3); max compactness {fs["action_max_compactness"]:.1e}. Flux cap alone: {fs["pol_cap_1pc"]:.0f} Msun inside 1 pc, '
      f'{fs["pol_cap_0.01pc"]:.3g} inside 0.01 pc; a cap-held charge fits in its own Schwarzschild radius only above '
      f'{fs["pol_only_Mcrit_NS1"]:.2e} Msun. Inside 1 pc the ceiling allows up to {fs["action_max_1pc"]:.3g} Msun '
      f'({len(big1)} row x mu cells >= 1e4, all from the dust energy ceiling at mu_K >= 198; mu_K <= 1: '
      f'{max(a["deliver_1pc"] for r in rows for k, a in r["action"].items() if float(k) <= 1):.0f}), not a hole.')
    P(f'    V-naive (no cap, no dust pressure): holes only for the exactly uniform spherical core (U); realistic P / B cores '
      f'reach compactness <= {fs["naive_max_compactness_PB"]:.1e}; triaxial uniform cores: hole in any of {SH["NSHAPE"]} sampled shapes per row: '
      f'{ss["hole_any_NS1"]} / {ss["hole_any_NS1000"]} (N_S 1 / 1e3); impact-parameter fraction < 1 pc '
      f'{ss["am_frac_1pc_range"][0]:.1e}-{ss["am_frac_1pc_range"][1]:.1e}.')
    # Hubble volume: comoving particle horizon of this background (matter + Lambda; the shape script's own line used a
    # radius 4.4 x too large, which only inflates its count; disclosed in RESULT.md)
    aa = np.logspace(-8, 0, 20001)
    chi = L.C_KMS / (cos.H0 * 1e3) * np.trapz(1 / (aa ** 2 * np.sqrt(cos.Om * aa ** -3 + cos.OL)), aa)   # Mpc
    VH = 4 / 3 * math.pi * chi ** 3
    tl = [dict(t, log10_expected_corrected=t['log10_P_e_lt_ereq'] + math.log10(max(t['n_sys_per_Mpc3'] * VH, 1e-300)))
          for t in SH['tails'][f]]
    bt = max(tl, key=lambda t: t['log10_expected_corrected'])
    bt['chi_H_Mpc'] = chi
    P(f'    Tail: a near-point focus inside R_S needs eccentricity e < {bt["e_req"]:.0e}; P ~ 10^{bt["log10_P_e_lt_ereq"]:.0f}; '
      f'expected such folds in the Hubble volume (radius {chi / 1e3:.1f} Gpc) ~ 10^{bt["log10_expected_corrected"]:.0f}.')
    # ---------------- T3 growth and K1-K3 on the systems that make holes ----------------
    # V-action makes none. V-naive U spherical (idealized) rows are graded for the record.
    U = [r for r in rows if r['profile'] == 'U']
    grow_rows = []
    for r in U:
        tseed = cos.t_of_a(1 / (1 + r['zc'])) * L.TU + r['t_focus_gyr']
        m1 = L.grow(r['M_harm'], tseed, t7, 1.0); m05 = L.grow(r['M_harm'], tseed, t7, 0.5)
        grow_rows.append({'Mb': r['Mb'], 'zc': r['zc'], 's': r['s'], 'seed': r['M_harm'], 'f': r['M_harm'] / r['Mb'],
                          't_seed_gyr': tseed, 'M_z7_duty1': m1, 'M_z7_duty05': m05,
                          'gate_duty1': [m1 >= q for q in QSO1], 'gate_duty05': [m05 >= q for q in QSO1]})
    npass1 = [sum(g['gate_duty1'][i] for g in grow_rows) for i in range(3)]
    npass05 = [sum(g['gate_duty05'][i] for g in grow_rows) for i in range(3)]
    # K1: seed fraction f x M33's baryon mass against its limit
    fmin = min(g['f'] for g in grow_rows)
    k1_kill_all = all(g['f'] * M33_MB > M33_LIM for g in grow_rows)
    # K2: comoving density of systems whose fold seed reaches 10^6.9 by z 7.04 at duty 1 (smallest grid M_b per z_c, s)
    k2 = {}
    for zc in sorted({g['zc'] for g in grow_rows}):
        for s in sorted({g['s'] for g in grow_rows}):
            ok = [g for g in grow_rows if g['zc'] == zc and g['s'] == s and g['gate_duty1'][0]]
            if ok:
                Mmin = min(g['Mb'] for g in ok)
                k2[f'{zc:g}|{s:g}'] = {'Mb_min': Mmin, 'n_cMpc3': cos.ps_n_above(Mmin / cos.fb, 1 / (1 + zc))}
            else:
                k2[f'{zc:g}|{s:g}'] = {'Mb_min': None, 'n_cMpc3': 0.0}
    nmax = max(v['n_cMpc3'] for v in k2.values())
    # K3: rho_seed = f rho_b F_coll(>1e5/f_b at z 10), per s (f from the grid's U rows at that s)
    Fc = cos.ps_fcoll(1e5 / cos.fb, 1 / 11.0)
    rhob = cos.rhob0 * 1e9
    k3 = {}
    for s in sorted({g['s'] for g in grow_rows}):
        fs_ = [g['f'] for g in grow_rows if g['s'] == s]
        k3[f'{s:g}'] = {'f_range': [min(fs_), max(fs_)], 'rho_seed_min': min(fs_) * rhob * Fc,
                        'kills': min(fs_) * rhob * Fc > RHO_BH_MAX}
    P(f'T3 growth (V-naive U rows, idealized; eps 0.1): rows reaching 10^6.9 / 7.3 / 7.7 by z 7.04: duty 1 {npass1}, duty 0.5 '
      f'{npass05} of {len(grow_rows)}. V-action: no hole, so 0 rows (gate FAILS at every mass).')
    P(f'K1 (V-naive U): seed fraction f = {fmin:.1e} to {max(g["f"] for g in grow_rows):.1e}; f x M33 ({M33_MB:.1e}) >= '
      f'{fmin * M33_MB:.2g} > {M33_LIM:.0f}: kills every row: {k1_kill_all}.')
    P(f'K2 (V-naive U): max density of fold holes reaching 10^6.9 by z 7.04 (duty 1): {nmax:.2e} cMpc^-3 (threshold {LRD_LO:.0e}); '
      + '; '.join(f'z_c|s {k}: M_b,min {v["Mb_min"]}, n {v["n_cMpc3"]:.1e}' for k, v in k2.items()))
    P(f'K3 (V-naive U): F_coll(>1e5/f_b, z 10) = {Fc:.3f}; rho_seed (Msun/Mpc^3) by s: '
      + '; '.join(f's {k}: >= {v["rho_seed_min"]:.2e} (kills {v["kills"]})' for k, v in k3.items()) + f'; limit {RHO_BH_MAX:.2e}.')
    # ---------------- label ----------------
    if not ka_ok:
        label = 'NO VERDICT'
    elif k4 == 'FAILS':
        label = 'H-FOLD EXCLUDED'
    else:
        label = 'see criteria (not reached)'
    bite = 'K4' if k4 == 'FAILS' else None
    P(f'LABEL {f}: {label} (NOT ADOPTED). First kill test to bite: {bite} (the law sector\'s flux cap; the dust term\'s pressure). '
      f'In the idealized V-naive reading (no cap, exact sphere, exactly uniform core) K1 bites (M33).')
    RES['footings'][f] = {'label': label, 'K4': k4, 'K4_NS1000_hole': k4_ns1000, 'first_bite': bite,
                          'action_max_ratio_NS1': fs['action_max_deliver_over_M_at_RS_NS1'],
                          'action_max_ratio_NS1000': fs['action_max_deliver_over_M_at_RS_NS1000'],
                          'action_max_compactness': fs['action_max_compactness'], 'action_max_1pc': fs['action_max_1pc'],
                          'action_max_0.01pc': fs['action_max_0.01pc'], 'pol_cap_1pc': fs['pol_cap_1pc'],
                          'pol_only_Mcrit_NS1': fs['pol_only_Mcrit_NS1'], 'n_cells_1pc_ge_1e4': len(big1),
                          'naive_U_growth': grow_rows, 'naive_gate_counts_duty1': npass1, 'naive_gate_counts_duty05': npass05,
                          'K1_naive_kills_all': k1_kill_all, 'K2_naive': k2, 'K2_naive_max_n': nmax, 'K3_naive': k3,
                          'Fcoll_z10': Fc, 'tail_best': bt, 't_z7_gyr': t7}
RES['wall_s'] = time.time() - T0
RES['stage_wall_s'] = {'ka': KA['wall_s'], 'focus': FO['wall_s'], 'shape': SH['wall_s'], 'grade': RES['wall_s']}
P(f'\nWall time {RES["wall_s"]:.1f} s; stages ka {KA["wall_s"]:.1f} s, focus {FO["wall_s"]:.1f} s, shape {SH["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
json.dump(RES, open(HERE / 'qsg3_grade.json', 'w'), indent=1, default=float)
(HERE / 'qsg3_grade.out').write_text('\n'.join(OUT) + '\n')
