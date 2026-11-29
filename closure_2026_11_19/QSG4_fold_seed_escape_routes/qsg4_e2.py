#!/usr/bin/env python3
"""QSG4 T-E2: beyond the fold with a dissipating completion (FROZEN_CRITERIA.md section 3, E2; labels section 4).

    nice -n 15 env OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 qsg4_e2.py -> qsg4_e2.out / qsg4_e2.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import math, time
import numpy as np
import qsg4_lib as L

Q = L.Q
T0 = time.time()
P = L.Log(L.HERE / 'qsg4_e2.out')
P('QSG4 E2 beyond the fold (dissipative completion). kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
EPS = (0.01, 0.1, 0.3, 1.0)
seq, top = L.tov_sequence()
mstar = top['M']
tab = L.m_stab_table(top)
ecmax = top['ec']
Mmax = lambda mu: mstar * L.units_mu(mu)[1]
mu_need = lambda M: mstar * L.units_mu(1.0)[1] / M
stab_C = float(np.max(tab[1] / tab[0]))
P(f'Stable TOV branch: largest G m(<r)/(r c^2) over every stable model and radius = {stab_C:.4f} (a hole needs 0.5).')

RES = {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.', 'provenance': L.provenance(),
       'stable_branch_max_compactness': stab_C, 'footings': {}}
MSEED = np.logspace(4, 7.7, 75)
for f in L.FOOTINGS:
    cos = Q.Cosmo.from_fit(f)
    a0 = Q.a0_kpc(f); a0_si = Q.A0_SI[f]
    up, lo = L.s_rec(f)
    mus = {**up, **lo}
    mus.update({f'W_M{m:.2g}': mu_need(m) for m in (1e4, 1e5, 1e6, 10 ** 6.9, 10 ** 7.7)})
    share = cos.Om_d / cos.Om_b
    t7 = cos.t_of_a(1 / 8.0451) * Q.TU
    P(f'\n== {f} == (t at z 7.04 = {t7:.3f} Gyr)')
    # ---- theorem part: what the cap does not cover
    RS = 2 * L.G_SI * MSEED * L.MSUN / L.C_SI ** 2
    u = L.G_SI * MSEED * L.MSUN / RS ** 2 / a0_si
    Wfac = np.log1p(u) - u / (1 + u)
    C_W = RS ** 2 * a0_si ** 2 * Wfac / (3 * L.C_SI ** 4)
    Lst = L.LSTAR_PC[f] * L.KPC_M / 1e3
    C_F = a0_si ** 2 * Lst ** 2 / L.C_SI ** 4
    C_cap = a0_si * RS / L.C_SI ** 2
    P(f'Cap theorem: polarization compactness at R_S <= a0 R_S/c^2 = {C_cap.min():.1e}-{C_cap.max():.1e}; W energy '
      f'(u at R_S used everywhere) <= {C_W.max():.1e}; quadratic-F hedgehog stiffness energy a0^2 Lstar^2/c^4 = {C_F:.1e} '
      f'(Lstar {L.LSTAR_PC[f]} pc; blend not evaluated). A hole needs 0.5.')
    # ---- delivered mass under any eps_d: cap + stable dust (capped by the largest grid share)
    shmax = share * 1e9
    deliv = {}
    for name, mu in mus.items():
        def D(R_kpc, mu=mu):
            R_m = np.atleast_1d(R_kpc) * L.KPC_M
            # AMENDMENT_A1: the share bounds the sum (polarization charge is clock charge too)
            return np.minimum(a0 * np.atleast_1d(R_kpc) ** 2 / Q.G + L.m_stab_phys(R_m, mu, tab, ecmax), shmax)
        h1 = Q.hole_test(D, 1, Mmin=1e4)
        h3 = Q.hole_test(D, 1e3, Mmin=1e4)
        Rk1 = 2 * Q.G * MSEED / Q.C_KMS ** 2; Rk3 = 1e3 * Rk1
        r1 = float(np.max(D(Rk1) / MSEED)); r3 = float(np.max(D(Rk3) / MSEED))
        deliv[name] = {'mu': mu, 'hole_NS1': h1[0], 'hole_NS1e3': h3[0], 'best_M_NS1e3': h3[1],
                       'max_deliver_over_M_RS_seedrange': r1, 'max_deliver_over_M_1e3RS_seedrange': r3}
    P('What can sit inside R_S / 1e3 R_S of a 1e4-10^7.7 hole (cap + stable dust, any eps_d): '
      + '; '.join(f'{k} ({v["mu"]:.3g}): {v["max_deliver_over_M_RS_seedrange"]:.1e} / {v["max_deliver_over_M_1e3RS_seedrange"]:.1e}'
                  f'{" hole@1e3RS M<=" + format(v["best_M_NS1e3"], ".1e") if v["hole_NS1e3"] else ""}'
                  for k, v in deliv.items()))
    hole_ns1_any = any(v['hole_NS1'] for v in deliv.values())
    P(f'Hole test N_S = 1 (graded): any mu_K: {hole_ns1_any}.')
    # ---- sinking and the unstable route on QSG3's grid
    rows = []
    for Mb in (1e5, 1e6, 1e7, 1e8, 1e9):
        for zc in (10.0, 15.0, 20.0, 30.0):
            for s in (1.0, 0.1, 0.03):
                sy = Q.System(cos, Mb, zc, s, 'U')
                fo = sy.focus()
                RL = sy.rb / fo['fmax']
                om = math.sqrt(4 * math.pi / 3 * Q.G * sy.rhoc)
                tz = cos.t_of_a(1 / (1 + zc)) * Q.TU
                Minf = Mb * share
                rows.append({'Mb': Mb, 'zc': zc, 's': s, 'RL_kpc': RL, 'half_period_gyr': math.pi / om * Q.TU,
                             'dt_focus_gyr': fo['dt_focus_gyr'], 't_avail_gyr': t7 - tz, 'Minf': Minf, 't_zc': tz})
    cells = []
    for name, mu in mus.items():
        Rt = math.pi / (mu / 1e3)
        Mm = Mmax(mu)
        for r in rows:
            for eps in EPS:
                if Rt >= r['RL_kpc']:
                    N, Ts = None, None
                else:
                    N = 1 if eps >= 1 else math.ceil(2 * math.log(r['RL_kpc'] / Rt) / (-math.log(1 - eps)))
                    Ts = r['dt_focus_gyr'] + (N - 1) * r['half_period_gyr']
                sinks = Ts is not None and Ts <= r['t_avail_gyr']
                hole = sinks and r['Minf'] >= Mm
                cells.append({'line': name, 'mu': mu, 'Mb': r['Mb'], 'zc': r['zc'], 's': r['s'], 'eps': eps, 'N': N,
                              'T_sink_gyr': Ts, 'sinks_by_z7': sinks, 'hole': hole, 'M_seed': Mm if hole else 0.0,
                              'in_range': hole and L.SEED_LO <= Mm <= L.SEED_HI, 'recorded': not name.startswith('W_')})
    rec_holes = [c for c in cells if c['recorded'] and c['in_range']]
    win_holes = [c for c in cells if not c['recorded'] and c['in_range']]
    P(f'Sinking on QSG3 grid (60 U rows x {len(mus)} mu_K x {len(EPS)} eps_d): cells where the share sinks to pi/mu_K by z 7.04: '
      f'{sum(c["sinks_by_z7"] for c in cells)}; recorded-mu cells making an in-range hole: {len(rec_holes)}; '
      f'window cells making an in-range hole: {len(win_holes)}.')
    for eps in EPS:
        sub = [c for c in cells if c['eps'] == eps and c['sinks_by_z7']]
        P(f'  eps_d {eps}: sinking cells {len(sub)}; recorded mu_K reached {sorted({c["line"] for c in sub if c["recorded"]})}; '
          f'window holes {sum(c["in_range"] for c in sub if not c["recorded"])}')
    # K1-K3 on window holes (QSG3 frozen forms)
    k = {}
    if win_holes:
        fmin = min(c['M_seed'] / c['Mb'] for c in win_holes)
        k['K1_fmin'] = fmin; k['K1_kills_all'] = all(c['M_seed'] / c['Mb'] * L.M33_MB > L.M33_LIM for c in win_holes)
        best = None
        for c in win_holes:
            tseed = cos.t_of_a(1 / (1 + c['zc'])) * Q.TU + c['T_sink_gyr']
            if Q.grow(c['M_seed'], tseed, t7, 1.0) >= 10 ** 6.9:
                n = L.n_ps(cos, c['Mb'] / cos.fb, 1 / (1 + c['zc']))
                best = n if best is None else max(best, n)
        k['K2_max_n'] = best or 0.0; k['K2_kills'] = (best or 0.0) < L.LRD_LO
        cmin = min(win_holes, key=lambda c: c['M_seed'] / c['Mb'])
        Fc = cos.ps_fcoll(cmin['Mb'] / cos.fb, 1 / 11.0)
        k['K3_rho'] = cmin['M_seed'] / cmin['Mb'] * cos.rhob0 * 1e9 * Fc; k['K3_kills'] = k['K3_rho'] > L.RHO_BH_MAX
        P(f'K1-K3 at the window holes: K1 f >= {fmin:.1e} (f x 8.6e9 >= {fmin * L.M33_MB:.2g}): kills all {k["K1_kills_all"]}; '
          f'K2 max n {k["K2_max_n"]:.1e}: kills {k["K2_kills"]}; K3 rho >= {k["K3_rho"]:.2e}: kills {k["K3_kills"]}.')
    # M33-like z = 0 system, reported
    om33 = math.sqrt(4 * math.pi / 3 * Q.G * 1e8)
    m33 = {}
    for m in (1e4, 1e6, 10 ** 7.7):
        mu = mu_need(m); Rt = math.pi / (mu / 1e3)
        m33[f'{m:.2g}'] = {eps: (1 if eps >= 1 else math.ceil(2 * math.log(3.0 / Rt) / (-math.log(1 - eps)))) * math.pi / om33 * Q.TU
                           for eps in EPS}
    P('M33-like z 0 system (core 0.1 Msun/pc^3, R_L 3 kpc; FROM MEMORY scale), sink time to pi/mu_need (Gyr): '
      + '; '.join(f'M {kk}: ' + ', '.join(f'eps {e}: {t:.3g}' for e, t in v.items()) for kk, v in m33.items()))
    upmax = max(up.values())
    W0 = mu_need(L.SEED_HI)
    if rec_holes:
        label = 'GATE OPEN AT RECORDED mu (see K)'
    elif win_holes and W0 <= 10 * upmax and not (k.get('K1_kills_all') or k.get('K3_kills')):
        label = f'OPEN ONLY IF mu_K in W and eps_d as listed'
    else:
        label = 'ROUTE CLOSED [EOS]' + (' (K1 also kills every window hole)' if k.get('K1_kills_all') else '')
    P(f'LABEL E2 {f}: {label} (NOT ADOPTED). The cap is a theorem the flow cannot beat; the dust is held by its '
      f'zero-temperature EOS; holes need a gathered share >= M_max(mu_K) >= {min(Mmax(m) for m in lo.values()):.2e} Msun at '
      f'every recorded line.')
    RES['footings'][f] = {'deliver': deliv, 'hole_NS1_any': hole_ns1_any, 'theorem': {'C_cap_RS': [C_cap.min(), C_cap.max()],
                          'C_W_max': C_W.max(), 'C_F_hedgehog': C_F}, 'rows': rows, 'n_cells': len(cells),
                          'n_sinking': sum(c['sinks_by_z7'] for c in cells), 'recorded_holes': rec_holes,
                          'window_holes_n': len(win_holes), 'window_holes_sample': win_holes[:20], 'K': k, 'M33_like': m33,
                          'label': label}
RES['wall_s'] = time.time() - T0
P(f'\nWall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P.close()
L.json_dump(RES, L.HERE / 'qsg4_e2.json')
