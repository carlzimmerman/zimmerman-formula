#!/usr/bin/env python3
"""QSG3R stage 1: KA1 (S0 focus time vs COL1), KA6 (n = 1 Lane-Emden radius), and derivation 1: the action's bound on
clock charge inside r at the fold (reading P), K4 in P, both footings, five mu_K, eps / z_i brackets.

    python3 s1_fold_bound.py            -> s1_fold_bound.out / .json
    python3 s1_fold_bound.py --mutate   -> s1_fold_bound_MUTATE.out / .json  (MUT-P: dust energy 0, a0 x 1e30)
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
"""
import math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import qsg3r_lib as L

MUT = '--mutate' in sys.argv
T0 = time.time()
out = [f'QSG3R stage 1 (fold capacity, reading P){" MUTATE MUT-P" if MUT else ""}. {L.HEAD}', '']
data = {'mutate': MUT, 'ka': {}, 'P': {}}

# ---------------- KA6: Lane-Emden n = 1 in physical units, p = 2 pi G n^2 / mu^2, radius pi/mu
mu_t = 3.7; kap = 2 * math.pi * L.G / mu_t ** 2; nc = 1e7


def he(r, y):  # y = [n, M]
    n, M = y
    if n <= 0:
        return [0.0, 0.0]
    dpdr = -L.G * M * n / r ** 2
    return [dpdr / (2 * kap * n), 4 * math.pi * r * r * n]


ev = lambda r, y: y[0] - 1e-9 * nc; ev.terminal = True   # surface: n falls linearly there, so 1e-9 n_c moves R by ~1e-9
r_s = 1e-8
s = solve_ivp(he, (r_s, 10.0), [nc, 4 / 3 * math.pi * r_s ** 3 * nc], events=ev, rtol=1e-12, atol=1e-20, max_step=1e-3)
R_LE = s.t_events[0][0]
ka6 = abs(R_LE * mu_t / math.pi - 1)
data['ka']['KA6'] = {'R_mu_over_pi': R_LE * mu_t / math.pi, 'rel': ka6, 'pass': ka6 <= 1e-4}
out.append(f'KA6 Lane-Emden n = 1: R mu/pi = {R_LE * mu_t / math.pi:.7f} (rel {ka6:.1e}, line 1e-4) -> '
           f'{"PASS" if ka6 <= 1e-4 else "FAIL"}')

# ---------------- KA1 and the S0 quantities
for f in L.FOOTS:
    cos = L.Cosmo(f); a0k = L.a0_kpc(f) * (1e30 if MUT else 1.0)
    dP = data['P'][f] = {}
    ka1 = []
    for lM, tcol in zip(L.LOGMB, L.COL1_T[f]):
        Mb = 10 ** lM
        t_sh, v_sh = L.shell(cos, Mb, 1.0, 10.0, 0.001)
        tt, ff, gg, fd = L.linear_modes(cos, L.G * Mb / 1.0 ** 3, 10.0)
        t_h = L.first_root(tt, ff)
        rel = abs(t_sh * L.TU / tcol - 1)
        ka1.append({'logMb': lM, 't_shell_Gyr': t_sh * L.TU, 't_hom_Gyr': t_h * L.TU, 'COL1': tcol, 'rel': rel})
    p1 = all(k['rel'] <= 0.01 for k in ka1)
    data['ka'][f'KA1_{f}'] = {'rows': ka1, 'pass': p1}
    out.append(f'KA1 {f}: S0 test shell (r0 1 pc) / homogeneous-core mode vs COL1 event (Gyr): ' + '; '.join(
        f'{k["logMb"]}: {k["t_shell_Gyr"]:.4f} / {k["t_hom_Gyr"]:.4f} vs {k["COL1"]} ({k["rel"]:.1e})' for k in ka1)
        + f' -> {"PASS" if p1 else "FAIL"}')

    t7 = cos.t_of_z(7.04)
    for eps in (0.3, 1.0, 3.0):
        for zi in (10.0, 20.0):
            key = f'eps{eps}_zi{int(zi)}'
            ti = cos.t_of_z(zi)
            Mcore = cos.nd(zi) * 4 / 3 * math.pi * eps ** 3
            rows = {}
            for lM in L.LOGMB:
                Mb = 10 ** lM
                # M_all: charge whose shell reaches r = 0 by z 7.04
                tf = lambda r0: L.shell(cos, Mb, eps, zi, r0, t_end=t7 + 0.01)[0]
                hi = eps
                while not np.isnan(tf(hi)) and tf(hi) < t7 - ti and hi < 5e3:
                    hi *= 2
                lo = hi / 2 if hi > eps else eps * 0.5
                g = lambda r0: (tf(r0) if not np.isnan(tf(r0)) else 1e9) - (t7 - ti)
                r7 = brentq(g, lo, hi, xtol=1e-4 * lo) if g(lo) < 0 < g(hi) else float('nan')
                Mall = cos.nd(zi) * 4 / 3 * math.pi * r7 ** 3
                e_pri = L.G * Mb / eps + 0.5 * (cos.H_of_z(zi) * eps) ** 2
                e_gen = 1.0e6
                tab = {}
                for mu in L.MU_MPC:
                    mk = mu / L.MPC
                    rad = {'1pc': L.PC, '0.01pc': 0.01 * L.PC}
                    for M in (1e4,) + L.TARGETS:
                        rad[f'Rs({M:.2e})'] = L.Rs(M); rad[f'1e3Rs({M:.2e})'] = 1e3 * L.Rs(M)
                    cells = {}
                    for nm, r in rad.items():
                        cells[nm] = {'pol': a0k * r * r / L.G,
                                     'cap_gen': L.M_cap_P(r, Mcore, Mall, e_gen, mk, a0k, dust_on=not MUT),
                                     'cap_pri': L.M_cap_P(r, Mcore, Mall, e_pri, mk, a0k, dust_on=not MUT),
                                     'dust_local_gen': L.M_dust_local(r, e_gen, mk)}
                    # K4: any M in [1e4, Mcore] with M_cap(C Rs(M)) >= M
                    k4 = {}
                    for C in (1e3, 1.0):
                        if Mcore < 1e4:
                            k4[str(C)] = {'bites': True, 'max_ratio': 0.0, 'note': 'M_core < 1e4'}
                            continue
                        Ms = np.logspace(4, math.log10(Mcore), 300)
                        rat = np.array([L.M_cap_P(C * L.Rs(M), Mcore, Mall, e_gen, mk, a0k, dust_on=not MUT) / M
                                        for M in Ms])
                        k4[str(C)] = {'bites': bool(rat.max() < 1), 'max_ratio': float(rat.max()),
                                      'M_at_max': float(Ms[rat.argmax()])}
                    # mu_K needed for M_cap(1e3 Rs(1e4)) >= 1e4 (closed form, polarization neglected)
                    r = 1e3 * L.Rs(1e4)
                    tab[str(mu)] = {'cells': cells, 'K4': k4}
                r = 1e3 * L.Rs(1e4)
                Umax_unit = lambda mk: 2 * Mall * e_gen + 1.5 * L.G * Mall ** 2 * mk
                fneed = lambda lmk: math.sqrt((2 / 3) * (10 ** lmk) ** 2 * r ** 3 * Umax_unit(10 ** lmk) / L.G) - 1e4
                try:
                    mu_need = 10 ** brentq(fneed, -6, 30) * L.MPC
                except ValueError:
                    mu_need = float('nan')
                rows[str(lM)] = {'M_core': Mcore, 'r7_kpc': r7, 'M_all': Mall, 'eps_pri': e_pri, 'eps_gen': e_gen,
                                 'mu_needed_perMpc': mu_need, 'mu': tab}
            dP[key] = rows

    # n = 1 hydrostatic compactness at radius pi/mu for the QSO1 masses (reported)
    dP['polytrope_compactness'] = {str(mu): {f'{M:.2e}': L.G * M / (math.pi / (mu / L.MPC)) / L.CKMS ** 2
                                             for M in L.TARGETS} for mu in L.MU_MPC}

# ---------------- report
for f in L.FOOTS:
    out.append('')
    out.append(f'== {f}: a0 = {L.A0[f]:.4e} m/s^2{" (x1e30, MUT-P)" if MUT else ""}')
    for key in ('eps1.0_zi10', 'eps3.0_zi20', 'eps0.3_zi10'):
        rows = data['P'][f][key]
        r0 = rows['10.45']
        out.append(f'-- {key}: M_core {r0["M_core"]:.3e} Msun; per log M_b: M_all (to z 7.04) / r7 / eps_pri: ' + '; '.join(
            f'{k}: {v["M_all"]:.2e} / {v["r7_kpc"]:.1f} kpc / ({math.sqrt(v["eps_pri"]):.0f} km/s)^2'
            for k, v in rows.items()))
        if key != 'eps1.0_zi10':
            out.append('   K4 (C 1e3, generous eps) bites at every mu and mass: ' + str(all(
                v['mu'][str(mu)]['K4']['1000.0']['bites'] for v in rows.values() for mu in L.MU_MPC)))
            continue
        out.append('   M_cap,P (generous eps (1000 km/s)^2), log M_b 10.45; columns: 1 pc | 0.01 pc | Rs(1e4) | 1e3 Rs(1e4) | '
                   'Rs(10^6.9) | 1e3 Rs(10^6.9) | 1e3 Rs(10^7.7); polarization part at 1 pc / 0.01 pc')
        for mu in L.MU_MPC:
            c = r0['mu'][str(mu)]['cells']
            nm = ['1pc', '0.01pc', 'Rs(1.00e+04)', '1e3Rs(1.00e+04)', f'Rs({10**6.9:.2e})', f'1e3Rs({10**6.9:.2e})',
                  f'1e3Rs({10**7.7:.2e})']
            out.append(f'   mu {mu:>9g}/Mpc: ' + ' | '.join(f'{c[n]["cap_gen"]:.2e}' for n in nm)
                       + f'   pol {c["1pc"]["pol"]:.0f} / {c["0.01pc"]["pol"]:.3f}')
        out.append('   K4 in P (C = 1e3 graded / C = 1 reported): max over M of M_cap/M, per mass and mu:')
        for k, v in rows.items():
            out.append(f'   log M_b {k}: ' + '; '.join(
                f'{mu:g}: {v["mu"][str(mu)]["K4"]["1000.0"]["max_ratio"]:.1e} / {v["mu"][str(mu)]["K4"]["1.0"]["max_ratio"]:.1e}'
                for mu in L.MU_MPC) + f'   (mu_K needed for 1e4 Msun inside 1e3 Rs(1e4): {v["mu_needed_perMpc"]:.2e}/Mpc)')
        allb = all(v['mu'][str(mu)]['K4']['1000.0']['bites'] for v in rows.values() for mu in L.MU_MPC)
        data['P'][f]['K4_bites_S0'] = allb
        out.append(f'   K4 in P bites at every mu_K and mass (S0): {allb}')
    pc = data['P'][f]['polytrope_compactness']
    out.append('   n = 1 hydrostatic compactness G M/(R c^2) at R = pi/mu_K for 10^6.9 / 10^7.7: ' + '; '.join(
        f'{mu:g}: {pc[str(mu)][f"{L.TARGETS[0]:.2e}"]:.1e} / {pc[str(mu)][f"{L.TARGETS[2]:.2e}"]:.1e}' for mu in L.MU_MPC))

ka_ok = all(v['pass'] for v in data['ka'].values())
data['ka_all_pass'] = ka_ok
data['seconds'] = time.time() - T0
out += ['', f'known answers all pass: {ka_ok}', f'wall time {data["seconds"]:.1f} s', '', L.HEAD]
L.write('s1_fold_bound' + ('_MUTATE' if MUT else ''), out, data)
print('\n'.join(out))
