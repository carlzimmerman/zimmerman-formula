#!/usr/bin/env python3
"""QSG4 T-E1: the K(Q) dust core (FROZEN_CRITERIA.md section 3, E1; labels section 4).

    nice -n 15 env OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 qsg4_e1.py [--mutate] -> qsg4_e1(.MUTATE).out/json
--mutate plants MUT-2: m* -> 1e-12 m*.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import math, sys, time
import numpy as np
import qsg4_lib as L

Q = L.Q
MUT = '--mutate' in sys.argv
SCALE = 1e-12 if MUT else 1.0
TAG = '_MUTATE' if MUT else ''
T0 = time.time()
P = L.Log(L.HERE / f'qsg4_e1{TAG}.out')
P('QSG4 E1 dust core. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'
  + (' MUTATE MUT-2: m* x 1e-12.' if MUT else ''))

seq, top = L.tov_sequence()
mstar = top['M'] * SCALE
Ccrit = top['C']
x_r = top['R']                                   # GR radius at the maximum, units K_p^(1/2)
P(f'TOV Gamma = 2 (K_p = 1, G = c = 1): M_max = {top["M"]:.5f} K_p^1/2 at rho0c = {top["rho0c"]:.4f}, R = {x_r:.4f}, '
  f'compactness GM/(Rc^2) at the maximum (onset of radial instability) C_crit = {Ccrit:.4f}; Newtonian R = '
  f'{math.pi / math.sqrt(2 * math.pi):.4f}.')


def Mmax(mu):          # Msun
    return mstar * L.units_mu(mu)[1]


def mu_need(M):        # per Mpc
    return mstar * L.units_mu(1.0)[1] / M


Rgr = lambda mu: x_r * L.units_mu(mu)[0]        # m
P(f'Physical: M_max = {mstar * L.units_mu(1.0)[1]:.4e} Msun / (mu_K per Mpc) = {mstar * math.sqrt(2 * math.pi):.4f} '
  f'c^2/(G mu_K); GR radius at the maximum {x_r * math.sqrt(2 * math.pi):.3f}/mu_K (Newtonian pi/mu_K).')
need = {f'{m:.3g}': mu_need(m) for m in (1e4, 1e5, 1e6, 10 ** 6.9, 10 ** 7.7)}
W = (mu_need(L.SEED_HI), mu_need(L.SEED_LO))
P('mu_K a hole needs (per Mpc): ' + '; '.join(f'M {k}: {v:.3e}' for k, v in need.items())
  + f'. Window W = [{W[0]:.3e}, {W[1]:.3e}].')

RES = {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.', 'mutate': MUT,
       'provenance': L.provenance(), 'tov': {'mstar': mstar, 'C_crit': Ccrit, 'x_R': x_r, 'rho0c_max': top['rho0c']},
       'mu_need': need, 'W': W, 'footings': {}}
for f in L.FOOTINGS:
    cos = Q.Cosmo.from_fit(f)
    a0 = Q.a0_kpc(f); a0_si = Q.A0_SI[f]
    up, lo = L.s_rec(f)
    share = cos.Om_d / cos.Om_b
    grid_share_max = share * 1e9
    a7 = 1 / 8.0451
    P(f'\n== {f} == share Omega_d/Omega_b = {share:.3f}; largest QSG3-grid share {grid_share_max:.2e} Msun')
    P(' line | mu_K /Mpc | M_max (Msun) | R_GR | pi/mu | host M_h for share >= M_max | n_PS(>M_h, z 7.04) cMpc^-3 | in range')
    rows = {}
    for name, mu in {**up, **lo}.items():
        Mm = Mmax(mu)
        Mh = Mm * (cos.Om_d + cos.Om_b) / cos.Om_d
        n7 = L.n_ps(cos, Mh, a7)
        inr = L.SEED_LO <= Mm <= L.SEED_HI
        host = (Mm <= grid_share_max) or (n7 >= L.LRD_LO)
        rows[name] = {'mu': mu, 'upper': name in up, 'M_max': Mm, 'R_GR_pc': Rgr(mu) / L.KPC_M * 1e3,
                      'pi_over_mu_pc': math.pi / mu * 1e6, 'Mh_host': Mh, 'n_host_z7': n7, 'in_range': inr,
                      'host_ok': host, 'gate': inr and host}
        P(f' {name:24s} | {mu:9.3e} | {Mm:9.3e} | {Rgr(mu) / L.KPC_M * 1e3:9.3e} pc | {math.pi / mu * 1e6:9.3e} pc | '
          f'{Mh:9.3e} | {n7:9.2e} | {inr}')
    gate = any(r['gate'] for r in rows.values())
    upmax = max(up.values()); recmax = max(lo.values())
    # law-on bracket
    lob = []
    for mu in (198.25, 2.512e4, 8.89e6, W[0], W[1]):
        sat = a0 * (2 / (mu / 1e3)) ** 2 / Q.G                            # Msun: saturation mass at r = 2/mu
        capadd = a0_si * Rgr(mu) ** 2 / L.G_SI / L.MSUN                  # cap at the GR radius
        lob.append({'mu': mu, 'M_sat_2_over_mu': sat, 'cap_at_RGR_over_Mmax': capadd / Mmax(mu),
                    'Mmax_over_Msat': Mmax(mu) / sat})
    # static Newtonian law-on vs law-off cores at mu = 2.512e4 (compactness at fixed mass)
    stat = []
    mu = 2.512e4
    for gsurf in (1e-3, 1e-1, 1e1, 1e3, 1e6):
        rho_c = gsurf * a0 * (mu / 1e3) / (4 * Q.G)
        on = L.static_core(rho_c, mu, a0, True)
        # law-off core of the same mass: R = pi/mu, compactness G M mu/(pi c^2)
        Coff = Q.G * on['M'] * (mu / 1e3) / (math.pi * Q.C_KMS ** 2)
        stat.append({'g_surface_over_a0_lawoff_target': gsurf, 'M': on['M'], 'R_on_mu_over_pi': on['R'] * (mu / 1e3) / math.pi,
                     'C_on_over_C_off': on['C'] / Coff})
    P('Law-on bracket: static Newtonian n = 1 core at mu_K 2.512e4 (law on vs off, same mass): '
      + '; '.join(f'g~{s["g_surface_over_a0_lawoff_target"]:.0e} a0: R mu/pi {s["R_on_mu_over_pi"]:.4f}, C_on/C_off '
                  f'{s["C_on_over_C_off"]:.4f}' for s in stat))
    P('  cap addition a0 R_GR^2/G relative to M_max, and the saturation mass a0 (2/mu)^2/G (below it TPA1 suppression holds): '
      + '; '.join(f'mu {b["mu"]:.3g}: cap/M_max {b["cap_at_RGR_over_Mmax"]:.1e}, M_sat {b["M_sat_2_over_mu"]:.2e} Msun '
                  f'(M_max/M_sat {b["Mmax_over_Msat"]:.1e})' for b in lob))
    # K1 at the window (QSG3 frozen f-scaling, grid hosts); K3-type and K2 reported
    k1w = []
    for m in (1e4, 1e5, 1e6, 10 ** 6.9, 10 ** 7.7):
        Mb_min = m / share                        # smallest baryon mass whose share can supply it
        Mb_host = max(Mb_min, 1e5)
        fmax_ = m / Mb_host
        fmin_ = m / 1e9 if m <= grid_share_max else None
        k1w.append({'M': m, 'mu': mu_need(m), 'f_range': [fmin_, fmax_],
                    'K1_kills_all_grid_hosts': (fmin_ is None) or (fmin_ * L.M33_MB > L.M33_LIM)})
    P('  K1 at W (QSG3 f = M_seed/M_b over the grid hosts able to supply the core): '
      + '; '.join(f'M {k["M"]:.2g}: f >= {k["f_range"][0]:.1e}, kills {k["K1_kills_all_grid_hosts"]}' for k in k1w))
    if gate:
        word = 'OPEN-GATE'
        gk = [r for r in rows.values() if r['gate']]
        fmin = min(r['M_max'] / min(1e9, max(r['M_max'] / share, 1e5)) for r in gk)
        k1 = fmin * L.M33_MB > L.M33_LIM
        label = 'ROUTE CLOSED [K1]' if k1 else 'ROUTE OPEN'
    elif W[0] <= 10 * upmax:
        label = f'OPEN ONLY IF mu_K in [{W[0]:.2e}, {W[1]:.2e}] per Mpc'
    else:
        label = 'ROUTE CLOSED [EOS]'
    P(f'Gate (in-range hole at a recorded mu_K with a host): {gate}. W lower end / largest recorded upper row (Saturn '
      f'{upmax:.3g}) = {W[0] / upmax:.2e}; / KiDS = {W[0] / up["KiDS"]:.2e}; / largest recorded line ({recmax:.3g}) = '
      f'{W[0] / recmax:.2e}; / BBN = {W[0] / 8.89e6:.2e}.')
    P(f'Smallest dust core that can collapse at a recorded line: {min(r["M_max"] for r in rows.values()):.2e} Msun '
      f'(at {recmax:.3g} per Mpc); at BBN {rows["BBN"]["M_max"]:.2e}; at the CMB-lensing line {rows["CMB_lensing"]["M_max"]:.2e}.')
    P(f'LABEL E1 {f}: {label} (NOT ADOPTED).')
    RES['footings'][f] = {'rows': rows, 'gate': gate, 'label': label, 'law_on': {'stat': stat, 'bracket': lob},
                          'K1_window': k1w, 'W_over_upper': W[0] / upmax, 'W_over_KiDS': W[0] / up['KiDS'],
                          'W_over_recmax': W[0] / recmax}
RES['wall_s'] = time.time() - T0
P(f'\nWall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P.close()
L.json_dump(RES, L.HERE / f'qsg4_e1{TAG}.json')
