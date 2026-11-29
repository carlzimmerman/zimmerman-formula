#!/usr/bin/env python3
"""QSG3 T1: spherical focus. Per footing, baryon core (M_b, z_c, s), profile U / P / B and mu_K bracket: the clock mass
the first central fold delivers inside 1 pc, 0.01 pc and inside its own N_S Schwarzschild radii, in V-naive (test
particles, no cap, no dust pressure) and V-action (min of V-naive and the ceiling a0 r^2/G + dust energy ceiling).

    nice -n 15 env OMP_NUM_THREADS=1 python3 qsg3_focus.py -> qsg3_focus.out / qsg3_focus.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
from pathlib import Path
import numpy as np
import qsg3_lib as L

HERE = Path(__file__).resolve().parent
T0 = time.time()
OUT = []
MBS = (1e5, 1e6, 1e7, 1e8, 1e9)
ZCS = (10.0, 15.0, 20.0, 30.0)
SS = (1.0, 0.1, 0.03)
MUS = (0.1, 1.0, 198.0, 2.512e4)
RC1, RC2 = 1e-3, 1e-5          # 1 pc, 0.01 pc in kpc
rng = np.random.default_rng(1911)


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)


def bbks_b(cos, Mh, nu, s, zc):
    """Anharmonic coefficient b of the shell-freeze BBKS mean profile (rho = rho_c (1 + b r^2) near the centre)."""
    mom = cos.gauss_moments(Mh)
    H, T, w = L.sample_peaks(nu, mom['gamma'], 40000, rng)
    _, _, x = L.shape_ep(H[w > 0]); xm = float((x * w[w > 0]).sum() / w[w > 0].sum())
    s0, s1, s2 = mom['s0'], mom['s1'], mom['s2']
    C = np.array([[s0 * s0, -s1 * s1], [-s1 * s1, s2 * s2]])
    coef = np.linalg.solve(C, np.array([nu * s0, -xm * s2]))
    RG = mom['RG']
    r = np.linspace(1e-4, 0.3, 600) * RG                   # Mpc comoving
    xi, lxi = cos.xi_pair(Mh, r)
    d = coef[0] * xi + coef[1] * lxi                       # mean profile per unit D
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (d[1:] * r[1:] ** 2 + d[:-1] * r[:-1] ** 2) * np.diff(r))])
    dbar = 3 * (cum + d[0] * r[0] ** 3 / 3) / r ** 3
    sel = (r > 0.02 * RG) & (r < 0.15 * RG)
    ac = np.array([cos.a_of_D(1.686 / db) for db in dbar[sel]])
    q = r[sel] * 1e3                                        # kpc comoving
    rf = s * q * ac / 178.0 ** (1 / 3)                     # kpc physical
    ac0 = cos.a_of_D(1.686 / (nu * s0))
    dens = (ac0 / ac) ** 3                                 # mean density inside r_f over its central value
    slope = np.polyfit(rf ** 2, dens - 1, 1)[0]            # = (3/5) b
    return slope * 5 / 3, xm, abs(ac0 - 1 / (1 + zc)) / (1 / (1 + zc))


rows = []
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    for Mb in MBS:
        Mh = Mb / cos.fb
        mom = cos.gauss_moments(Mh)
        for zc in ZCS:
            nu = 1.686 / (mom['s0'] * cos.D(1 / (1 + zc)))
            for s in SS:
                for prof in ('U', 'P', 'B'):
                    b = None; xm = None; zchk = None
                    if prof == 'B':
                        b, xm, zchk = bbks_b(cos, Mh, nu, s, zc)
                    S = L.System(cos, Mb, zc, s, prof, b)
                    fo = S.focus()
                    naive = lambda R, S=S, fo=fo: S.naive_mass(R, fo)[0]
                    Mharm = S.naive_mass(RC1, fo)[1]
                    Cn = (math.inf if S.b == 0.0 else
                          L.G * (10 * math.pi / 3) * S.nbar_i / (abs(fo['g']) * L.C_KMS ** 2))
                    row = {'footing': f, 'Mb': Mb, 'zc': zc, 's': s, 'profile': prof, 'nu': nu,
                           'nu_in_2_4': 2 <= nu <= 4, 'rb_kpc': S.rb, 'vc_kms': S.vc, 'b_rb2': S.b * S.rb ** 2,
                           'x_mean': xm, 'zc_check_rel': zchk, 't_focus_gyr': fo['dt_focus_gyr'], 'fmax': fo['fmax'],
                           'M_harm': Mharm, 'naive_1pc': float(naive(RC1)[0]), 'naive_0.01pc': float(naive(RC2)[0]),
                           'naive_compactness': Cn}
                    for NS in (1, 1000):
                        sv, Mbest, rat = L.hole_test(naive, NS, Mmax=Mharm)
                        row[f'naive_hole_NS{NS}'] = sv
                        row[f'naive_hole_ratio_NS{NS}'] = rat
                    act = {}
                    for mu in MUS:
                        valid = (mu / 1000.0) * S.rb <= 0.3
                        _, pol1, d1, Minf = S.ceiling(RC1, f, mu)

                        def deliver(R, S=S, mu=mu, valid=valid, naive=naive):
                            c, _, _, Minf = S.ceiling(R, f, mu)
                            d = np.minimum(c, Minf)
                            return np.minimum(d, naive(R)) if valid else d
                        a = {'naive_valid': valid, 'pol_1pc': float(pol1[0]), 'dust_1pc': float(d1[0]),
                             'deliver_1pc': float(deliver(RC1)[0]), 'deliver_0.01pc': float(deliver(RC2)[0]), 'M_inf': Minf}
                        for NS in (1, 1000):
                            sv, Mbest, rat = L.hole_test(deliver, NS, Mmax=Minf)
                            a[f'hole_NS{NS}'] = sv; a[f'hole_ratio_NS{NS}'] = rat
                            a[f'Mcrit_ceiling_NS{NS}'] = L.mcrit(lambda R, S=S, mu=mu: S.ceiling(R, f, mu)[0], NS)
                        Rg = np.logspace(-13, math.log10(S.rb), 400)
                        a['max_compactness'] = float((deliver(Rg) * L.G / (Rg * L.C_KMS ** 2)).max())
                        act[f'{mu:g}'] = a
                    row['action'] = act
                    rows.append(row)

# ---------------- report ----------------
P('QSG3 T1 spherical focus. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P('Masses in Msun; t_focus in Gyr after the core appears; compactness = G M(<r)/(r c^2); hole = compactness >= 1/2 with M >= 1e4.')
for f in L.FOOTINGS:
    R = [r for r in rows if r['footing'] == f]
    P(f'\n== {f} (a0 = {L.A0_SI[f]:.4e} m/s^2; flux cap a0/G = {L.a0_kpc(f) / L.G * 1e-6:.1f} Msun/pc^2) ==')
    P('M_b    z_c  s     nu   prof t_foc   M_harm    naive@1pc naive@.01pc C_naive   | action@1pc (mu 0.1/1/198/2.5e4)          | act hole NS1/NS1e3 any mu')
    for r in R:
        a = r['action']
        P(f'{r["Mb"]:.0e} {r["zc"]:4.0f} {r["s"]:<5g} {r["nu"]:4.2f} {r["profile"]:>4} {r["t_focus_gyr"]:6.4f} {r["M_harm"]:9.3g} '
          f'{r["naive_1pc"]:9.3g} {r["naive_0.01pc"]:9.3g} {r["naive_compactness"]:9.2e} | '
          + ' / '.join(f'{a[k]["deliver_1pc"]:.3g}' for k in a) + ' | '
          + f'{any(a[k]["hole_NS1"] for k in a)}/{any(a[k]["hole_NS1000"] for k in a)}')
summ = {}
for f in L.FOOTINGS:
    R = [r for r in rows if r['footing'] == f]
    acts = [(r, k, r['action'][k]) for r in R for k in r['action']]
    summ[f] = {
        'action_hole_any_NS1': any(a['hole_NS1'] for _, _, a in acts),
        'action_hole_any_NS1000': any(a['hole_NS1000'] for _, _, a in acts),
        'action_max_deliver_over_M_at_RS_NS1': max(a['hole_ratio_NS1'] for _, _, a in acts),
        'action_max_deliver_over_M_at_RS_NS1000': max(a['hole_ratio_NS1000'] for _, _, a in acts),
        'action_max_1pc': max(a['deliver_1pc'] for _, _, a in acts),
        'action_max_1pc_mu_le_198': max(a['deliver_1pc'] for _, k, a in acts if float(k) <= 198),
        'action_max_0.01pc': max(a['deliver_0.01pc'] for _, _, a in acts),
        'action_max_compactness': max(a['max_compactness'] for _, _, a in acts),
        'action_min_Mcrit_ceiling_NS1': min(a['Mcrit_ceiling_NS1'] for _, _, a in acts),
        'action_min_Mcrit_ceiling_NS1000': min(a['Mcrit_ceiling_NS1000'] for _, _, a in acts),
        'max_M_inf': max(a['M_inf'] for _, _, a in acts),
        'pol_cap_1pc': L.a0_kpc(f) * RC1 ** 2 / L.G, 'pol_cap_0.01pc': L.a0_kpc(f) * RC2 ** 2 / L.G,
        'pol_only_Mcrit_NS1': L.C_KMS ** 4 / (4 * L.G * L.a0_kpc(f)),
        'naive_hole_rows_NS1': sorted({r['profile'] for r in R if r['naive_hole_NS1']}),
        'naive_hole_rows_NS1000': sorted({r['profile'] for r in R if r['naive_hole_NS1000']}),
        'naive_max_compactness_PB': max(r['naive_compactness'] for r in R if r['profile'] != 'U'),
        'naive_U_Mharm_range': [min(r['M_harm'] for r in R if r['profile'] == 'U'), max(r['M_harm'] for r in R if r['profile'] == 'U')],
        'naive_U_seed_fraction_range': [min(r['M_harm'] / r['Mb'] for r in R if r['profile'] == 'U'),
                                        max(r['M_harm'] / r['Mb'] for r in R if r['profile'] == 'U')],
        'b_rb2_B_range': [min(r['b_rb2'] for r in R if r['profile'] == 'B'), max(r['b_rb2'] for r in R if r['profile'] == 'B')],
        't_focus_range_gyr': [min(r['t_focus_gyr'] for r in R), max(r['t_focus_gyr'] for r in R)],
        'nu_range': [min(r['nu'] for r in R), max(r['nu'] for r in R)],
        'max_zc_check_rel_B': max(r['zc_check_rel'] for r in R if r['profile'] == 'B'),
    }
    s = summ[f]
    P(f'\nSUMMARY {f}: V-action hole (N_S 1 / 1e3) anywhere: {s["action_hole_any_NS1"]} / {s["action_hole_any_NS1000"]}; '
      f'max delivered/M at R_S: {s["action_max_deliver_over_M_at_RS_NS1"]:.2e} (N_S 1), {s["action_max_deliver_over_M_at_RS_NS1000"]:.2e} (N_S 1e3); '
      f'max delivered inside 1 pc: {s["action_max_1pc"]:.3g} (mu <= 198: {s["action_max_1pc_mu_le_198"]:.3g}); inside 0.01 pc: {s["action_max_0.01pc"]:.3g}; '
      f'max compactness {s["action_max_compactness"]:.2e}; smallest ceiling M_crit {s["action_min_Mcrit_ceiling_NS1"]:.2e} (N_S 1), '
      f'{s["action_min_Mcrit_ceiling_NS1000"]:.2e} (N_S 1e3) against max M_inf {s["max_M_inf"]:.2e}; '
      f'flux cap alone: {s["pol_cap_1pc"]:.0f} Msun in 1 pc, {s["pol_cap_0.01pc"]:.3g} in 0.01 pc, hole needs >= {s["pol_only_Mcrit_NS1"]:.2e}.')
    P(f'  V-naive holes (N_S 1 / 1e3) only in profiles {s["naive_hole_rows_NS1"]} / {s["naive_hole_rows_NS1000"]}; max naive compactness '
      f'for P and B {s["naive_max_compactness_PB"]:.2e}; U seed M_harm {s["naive_U_Mharm_range"][0]:.3g}-{s["naive_U_Mharm_range"][1]:.3g} '
      f'(fraction of M_b {s["naive_U_seed_fraction_range"][0]:.2e}-{s["naive_U_seed_fraction_range"][1]:.2e}); BBKS b r_b^2 '
      f'{s["b_rb2_B_range"][0]:.2f} to {s["b_rb2_B_range"][1]:.2f}; t_focus {s["t_focus_range_gyr"][0]:.4f}-{s["t_focus_range_gyr"][1]:.4f} Gyr; '
      f'nu {s["nu_range"][0]:.2f}-{s["nu_range"][1]:.2f}.')
wall = time.time() - T0
P(f'\nWall time {wall:.1f} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
json.dump({'rows': rows, 'summary': summ, 'wall_s': wall,
           'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'},
          open(HERE / 'qsg3_focus.json', 'w'), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating,)) else str(o))
(HERE / 'qsg3_focus.out').write_text('\n'.join(OUT) + '\n')
