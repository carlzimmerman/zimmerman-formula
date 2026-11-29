#!/usr/bin/env python3
"""QSG4 known answers KA1-KA7 (FROZEN_CRITERIA.md section 5).

    nice -n 15 env OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 qsg4_ka.py -> qsg4_ka.out / qsg4_ka.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
import numpy as np
from scipy.integrate import solve_ivp
import qsg4_lib as L

Q = L.Q
T0 = time.time()
P = L.Log(L.HERE / 'qsg4_ka.out')
RES = {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.', 'provenance': L.provenance()}
P('QSG4 known answers. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P('Provenance:', json.dumps(RES['provenance']))
RES['copy_identical'] = RES['provenance']['qsg3_lib_copy_sha256'] == RES['provenance']['qsg3_lib_original_sha256']

# KA1: TOV Gamma = 2, K_p = 100 (scaling: rho -> rho K, lengths and masses -> K^(1/2))
t14 = L.tov(1.28e-3 * 100)
seq, top = L.tov_sequence()
M14, Mmax100 = 10 * t14['M'], 10 * top['M']
ka1 = {'M_rho1.28e-3': M14, 'R_rho1.28e-3': 10 * t14['R'], 'M_max': Mmax100, 'rho0c_max_K100': top['rho0c'] / 100,
       'pass': abs(M14 - 1.400) <= 0.005 and abs(Mmax100 - 1.637) <= 0.01}
P(f'KA1 TOV K_p 100: M(rho0c 1.28e-3) = {M14:.4f} (R {10 * t14["R"]:.3f}); M_max = {Mmax100:.4f} at rho0c '
  f'{top["rho0c"] / 100:.4e} (FROM MEMORY 1.400, 1.637) -> {"PASS" if ka1["pass"] else "FAIL"}')
RES['KA1'] = ka1

# KA2: Newtonian limit
tn = L.tov(1e-8)
Rle = math.pi * math.sqrt(1 / (2 * math.pi)); Mle = 4 * math.pi ** 2 * 1e-8 * (1 / (2 * math.pi)) ** 1.5
ka2 = {'R': tn['R'], 'R_LE': Rle, 'M': tn['M'], 'M_LE': Mle,
       'pass': abs(tn['R'] / Rle - 1) <= 1e-3 and abs(tn['M'] / Mle - 1) <= 1e-3}
P(f'KA2 Newtonian limit: R {tn["R"]:.6f} vs {Rle:.6f}; M {tn["M"]:.6e} vs {Mle:.6e} -> {"PASS" if ka2["pass"] else "FAIL"}')
RES['KA2'] = ka2

# KA3: Buchdahl
cmax = max(2 * s['M'] / s['R'] for s in seq)
RES['KA3'] = {'max_2M_over_R': cmax, 'pass': cmax < 8 / 9}
P(f'KA3 largest 2M/R on the sequence (rho0c 1e-3..30): {cmax:.4f} < 8/9 -> {"PASS" if cmax < 8 / 9 else "FAIL"}')

# KA4: the copied QSG3 library
COL1 = {9.4: 0.1533, 10.45: 0.0824, 10.7: 0.0712, 10.9: 0.0633}
ka4 = {'col1': {}, 'cap': {}, 'rows': {}}
for f in L.FOOTINGS:
    cos = Q.Cosmo.from_kd1(f)
    ti = cos.t_of_a(1 / 11); H = cos.H_of_a(1 / 11)
    for lM, tc in COL1.items():
        Mb = 10 ** lM; r0 = 0.01

        def rhs(t, y):
            a = cos.a_of_t(t); M = Mb * float(Q.smoothstep((t - ti) / (1 / Q.TU)))
            g = -Q.G * M * y[0] / (y[0] ** 2 + 1.0) ** 1.5 + (-(4 * math.pi / 3) * Q.G * (cos.nbar0 + cos.rhob0) * a ** -3
                                                            + cos.OL * cos.H0 ** 2) * y[0]
            return [y[1], g]
        ev = lambda t, y: y[0] - 1e-6 * r0; ev.terminal = True; ev.direction = -1
        sol = solve_ivp(rhs, (ti, ti + 1 / Q.TU), [r0, H * r0], events=ev, rtol=1e-10, atol=1e-14, max_step=1e-4)
        tg = (sol.t_events[0][0] - ti) * Q.TU
        ka4['col1'][f'{f}|{lM}'] = {'t': tg, 'COL1': tc, 'pass': abs(tg - tc) <= 2e-4}
    a0 = Q.a0_kpc(f)
    cap = a0 * 1e-6 / Q.G; mc = Q.C_KMS ** 4 / (4 * Q.G * a0)
    tgt = {'canonical': (671, 1.63e23), 'alt': (815, 1.34e23)}[f]
    ka4['cap'][f] = {'cap_1pc': cap, 'Mcrit': mc, 'pass': abs(cap - tgt[0]) <= 1.0 and abs(mc / tgt[1] - 1) <= 0.01}
QF = json.load(open(L.REPO / 'closure_2026_11_19' / 'QSG3_clock_fold_seed' / 'qsg3_focus.json'))
worst = 0.0
for r in QF['rows']:
    if r['profile'] != 'U' or r['zc'] != 15:
        continue
    cos = Q.Cosmo.from_fit(r['footing'])
    s = Q.System(cos, r['Mb'], r['zc'], r['s'], 'U')
    fo = s.focus()
    Mh = (4 * math.pi / 3) * s.nbar_i * (s.rb / fo['fmax']) ** 3
    worst = max(worst, abs(fo['dt_focus_gyr'] / r['t_focus_gyr'] - 1), abs(Mh / r['M_harm'] - 1))
ka4['rows_worst_rel'] = worst
ka4['pass'] = all(v['pass'] for v in ka4['col1'].values()) and all(v['pass'] for v in ka4['cap'].values()) and worst < 1e-6
P('KA4 copied QSG3 library: COL1 times', '; '.join(f'{k} {v["t"]:.4f}' for k, v in ka4['col1'].items()),
  f'| cap 1 pc {ka4["cap"]["canonical"]["cap_1pc"]:.1f} / {ka4["cap"]["alt"]["cap_1pc"]:.1f}, c^4/4Ga0 '
  f'{ka4["cap"]["canonical"]["Mcrit"]:.3e} / {ka4["cap"]["alt"]["Mcrit"]:.3e} | QSG3 z_c 15 U rows (t_focus, M_harm) worst rel '
  f'{worst:.1e} -> {"PASS" if ka4["pass"] else "FAIL"}')
RES['KA4'] = ka4

# KA5: law-on static core at a high surface field reproduces pi/mu
ka5 = {}
for f in L.FOOTINGS:
    a0 = Q.a0_kpc(f); mu = 1e3
    rho_c = 1e6 * a0 * (mu / 1e3) / (4 * Q.G)
    c_on = L.static_core(rho_c, mu, a0, law=True)
    ka5[f] = {'R_mu_over_pi': c_on['R'] * (mu / 1e3) / math.pi, 'gR_over_a0': c_on['gR_over_a0'],
              'pass': abs(c_on['R'] * (mu / 1e3) / math.pi - 1) <= 1e-3}
RES['KA5'] = {'rows': ka5, 'pass': all(v['pass'] for v in ka5.values())}
P('KA5 law-on n = 1 core, surface field ~1e6 a0: R mu/pi =',
  ' / '.join(f'{v["R_mu_over_pi"]:.6f} (g_R {v["gR_over_a0"]:.2e} a0)' for v in ka5.values()), '->',
  'PASS' if RES['KA5']['pass'] else 'FAIL')

# KA6: S1 impulse, numeric vs homologous formula, naive, small r
ka6 = {}
for f in L.FOOTINGS:
    cos = Q.Cosmo.from_fit(f)
    s = Q.System(cos, 1e8, 15.0, 1.0, 'U')
    fo = s.focus()
    RL = s.rb / fo['fmax']; Mh = (4 * math.pi / 3) * s.nbar_i * RL ** 3; vf = RL * abs(fo['fp'])
    r = 1e-3 * RL
    tau = np.concatenate([[0.0], np.logspace(-14, math.log10(fo['tf'] - s.ti), 4000)])
    R = RL * np.abs(fo['sol'].sol(fo['tf'] - tau)[0])
    gacc = Q.G * Mh * np.minimum(1.0, (r / np.maximum(R, 1e-300)) ** 3) / r ** 2
    dv_num = 2 * np.trapz(gacc, tau)
    dv_form = 3 * Q.G * Mh / (r * vf)
    ka6[f] = {'ratio': dv_num / dv_form, 'pass': abs(dv_num / dv_form - 1) <= 0.10}
RES['KA6'] = {'rows': ka6, 'pass': all(v['pass'] for v in ka6.values())}
P('KA6 S1 impulse numeric/formula at r = 1e-3 R_L (M_b 1e8, z_c 15, s 1):',
  ' / '.join(f'{v["ratio"]:.4f}' for v in ka6.values()), '->', 'PASS' if RES['KA6']['pass'] else 'FAIL')

# KA7: dissipative harmonic oscillator
w, A0 = 1.3, 1.0
ka7 = {}
for eps in (0.01, 0.1, 0.3):
    N = 25
    t, x, v, tt = 0.0, A0, 0.0, 0.0
    for k in range(N):
        ev = lambda t, y: y[0]; ev.terminal = True; ev.direction = 0
        sol = solve_ivp(lambda t, y: [y[1], -w * w * y[0]], (tt, tt + 10), [x, v], events=ev, rtol=1e-12, atol=1e-14,
                        first_step=1e-6)
        tt = sol.t_events[0][0]; x = 0.0; v = sol.y_events[0][0][1] * math.sqrt(1 - eps)
        x = math.copysign(1e-15, v)
    A_num = abs(v) / w
    A_cf = A0 * (1 - eps) ** (N / 2)
    T_cf = math.pi / (2 * w) + (N - 1) * math.pi / w
    ka7[str(eps)] = {'A_ratio': A_num / A_cf, 'T_ratio': tt / T_cf,
                     'pass': abs(A_num / A_cf - 1) <= 0.01 and abs(tt / T_cf - 1) <= 0.01}
RES['KA7'] = {'rows': ka7, 'pass': all(v['pass'] for v in ka7.values())}
P('KA7 dissipative oscillator, 25 crossings: A and T ratios',
  '; '.join(f'eps {k}: {v["A_ratio"]:.5f}, {v["T_ratio"]:.5f}' for k, v in ka7.items()), '->',
  'PASS' if RES['KA7']['pass'] else 'FAIL')

RES['all_pass'] = all(RES[k]['pass'] for k in ('KA1', 'KA2', 'KA3', 'KA4', 'KA5', 'KA6', 'KA7'))
RES['wall_s'] = time.time() - T0
P(f'All known answers pass: {RES["all_pass"]}. Copy of qsg3_lib identical to the original: {RES["copy_identical"]}. '
  f'Wall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P.close()
L.json_dump(RES, L.HERE / 'qsg4_ka.json')
