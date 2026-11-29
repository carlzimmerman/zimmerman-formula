#!/usr/bin/env python3
"""QSG4 T-E3: the fold as a trigger for baryonic direct collapse (FROZEN_CRITERIA.md section 3, E3; labels section 4).

    nice -n 15 env OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 qsg4_e3.py [--mutate] -> qsg4_e3(_MUTATE).out/json
--mutate plants MUT-1: S1's supply replaced by the full clock share (Omega_d/Omega_b) M_b focusing at once.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import math, sys, time
import numpy as np
from scipy.optimize import brentq
import qsg4_lib as L

Q = L.Q
MUT = '--mutate' in sys.argv
TAG = '_MUTATE' if MUT else ''
T0 = time.time()
P = L.Log(L.HERE / f'qsg4_e3{TAG}.out')
P('QSG4 E3 fold as a trigger. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'
  + (' MUTATE MUT-1: S1 supply = full clock share.' if MUT else ''))
CS = L.cs_iso()
MDOT_SHARED = (CS * 1e3) ** 3 / L.G_SI * L.YR / L.MSUN
P(f'Gas: T {L.T_GAS:.0f} K, mu {L.MU_GAS}: c_s,iso = {CS:.3f} km/s; shared inflow c_s^3/G = {MDOT_SHARED:.4f} Msun/yr. '
  f'IO12 shock speeds: 5000 K -> {L.v_shock_for(5000):.2f} km/s, 6000 K -> {L.v_shock_for(6000):.2f} km/s.')
K4PI = 4 * math.pi * Q.G
NFWC = 4.0
SEED_DC = 1e5


def gas_radius(prof, Mb, rb, Mgas):
    if Mgas > Mb:
        return None
    if prof == 'U':
        return rb * (Mgas / Mb) ** (1 / 3)
    return brentq(lambda r: Mb * r ** 3 / (r * r + rb * rb) ** 1.5 - Mgas, 1e-12 * rb, 1e6 * rb)


def gas_rho(prof, Mb, rb, r):
    if prof == 'U':
        return Mb / (4 * math.pi / 3 * rb ** 3)
    return 3 * Mb / (4 * math.pi * rb ** 3) * (1 + r * r / (rb * rb)) ** -2.5


def make_Cf(a0, mu_k, Msup, vf):
    Ef = 0.3 * Msup * vf * vf
    return lambda r: a0 * r * r / Q.G + np.minimum(np.sqrt(2 * mu_k ** 2 * (4 * math.pi / 3) * np.asarray(r) ** 3 * Ef / K4PI), Msup)


def r_cross(C, Min, lo, hi):
    """Largest r in [lo, hi] with C(r) < Min(r) (0 if none)."""
    rr = np.logspace(math.log10(lo), math.log10(hi), 2000)
    bad = C(rr) < Min(rr)
    return float(rr[np.nonzero(bad)[0][-1]]) if bad.any() else 0.0


RES = {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.', 'mutate': MUT,
       'provenance': L.provenance(), 'cs_kms': CS, 'mdot_shared': MDOT_SHARED, 'footings': {}}
for f in L.FOOTINGS:
    cos = Q.Cosmo.from_fit(f)
    a0 = Q.a0_kpc(f)
    mus = L.e3_mus(f)
    share = cos.Om_d / cos.Om_b
    clockfrac = cos.Om_d / cos.Om
    t7 = cos.t_of_a(1 / 8.0451) * Q.TU
    systems = []
    for zc in (10.0, 15.0, 20.0):
        M4 = L.M_of_T(1e4, zc, cos.h, cos.Om, cos.OL)
        for mult in (1, 10, 100):
            Mh = mult * M4; Mb = cos.fb * Mh
            R178 = cos.R178(Mh, zc)
            for s in (1.0, 0.1, 0.03):
                for prof in ('U', 'P'):
                    sy = Q.System(cos, Mb, zc, s, prof)
                    fo = sy.focus()
                    RL = sy.rb / fo['fmax']
                    Mharm = (4 * math.pi / 3) * sy.nbar_i * RL ** 3
                    vf1 = RL * abs(fo['fp'])
                    S = {'zc': zc, 'mult': mult, 'M4': M4, 'Mh': Mh, 'Mb': Mb, 's': s, 'prof': prof, 'rb': sy.rb,
                         'R178': R178, 'RL': RL, 'Mharm': Mharm, 'vf1': vf1, 'dt_focus_gyr': fo['dt_focus_gyr'],
                         'r4': gas_radius(prof, Mb, sy.rb, 1e4), 'r5': gas_radius(prof, Mb, sy.rb, 1e5)}
                    if prof == 'U':
                        # naive homologous impulse vs radius, by direct integration over the focus solution (mirror after t_f)
                        tau = np.concatenate([[0.0], np.logspace(-14, math.log10(fo['tf'] - sy.ti), 4000)])
                        Rt = RL * np.abs(fo['sol'].sol(fo['tf'] - tau)[0])
                        Rg = np.logspace(math.log10(1e-7 * RL), math.log10(sy.rb), 240)
                        enc = np.minimum(1.0, (Rg[:, None] / np.maximum(Rt[None, :], 1e-300)) ** 3)
                        dv = 2 * Q.G * Mharm * np.trapz(enc, tau, axis=1) / Rg ** 2
                        S['dv_naive_tab'] = (Rg, dv)
                    else:
                        S['band'] = lambda r, sy=sy, fo=fo: sy.naive_mass(np.atleast_1d(r), fo)[0]
                    systems.append(S)
    # S1 numeric / formula ratio at r_4 (U rows) -> factor for formula rows
    ratios = []
    for S in systems:
        if S['prof'] == 'U' and S['r4'] is not None:
            Rg, dv = S['dv_naive_tab']
            R = max(S['r4'], 1e-7 * S['RL'])
            if R < S['rb']:
                num = float(np.exp(np.interp(math.log(R), np.log(Rg), np.log(dv))))
                ratios.append(num / (3 * Q.G * S['Mharm'] / (R * S['vf1'])))
    FAC = max(1.0, max(ratios))
    P(f'\n== {f} == S1 numeric/formula impulse ratio at r_4 over U rows: {min(ratios):.3f}-{max(ratios):.3f}; formula '
      f'rows use x {FAC:.3f}.')
    rows = []
    for S in systems:
        for name, mu in mus.items():
            mu_k = mu / 1e3
            spec = mu_k * S['rb'] <= 0.3
            r = {'line': name, 'mu': mu, 'zc': S['zc'], 'mult': S['mult'], 'Mh': S['Mh'], 'Mb': S['Mb'], 's': S['s'],
                 'prof': S['prof'], 'rb_pc': S['rb'] * 1e3, 'fold_specific': spec, 'host_flag': mu < 5.6e3}
            if not spec or S['r4'] is None:
                r['supply'] = 'SHARED' if not spec else 'no r4'
                rows.append(r); continue
            rs = S['R178'] / NFWC
            mnorm = S['Mh'] / (4 * math.pi * rs ** 3 * L.nfw_m(NFWC))
            variants = []
            if S['R178'] <= 1 / mu_k:
                if MUT:
                    variants.append(('S1', share * S['Mb'], S['vf1']))
                else:
                    variants.append(('S1', S['Mharm'], S['vf1']))
            else:
                x = (1 / mu_k) / rs
                rho_cl = clockfrac * mnorm / (x * (1 + x) ** 2)
                Ms2 = 4 * math.pi / 3 * S['rb'] ** 3 * rho_cl
                variants.append(('S2', Ms2, math.sqrt(Q.G * (S['Mb'] + Ms2) / S['rb'])))
                Ms2c = clockfrac * S['Mh'] * L.nfw_m(S['rb'] / rs) / L.nfw_m(NFWC)
                variants.append(('S2c', Ms2c, math.sqrt(Q.G * (S['Mb'] + Ms2c) / S['rb'])))
            out = {}
            for tag, Msup, vf in variants:
                Cf = make_Cf(a0, mu_k, Msup, vf)
                if S['prof'] == 'U':
                    rc = brentq(lambda rr: Cf(rr) - Msup, 1e-15, 1e8)
                    Min = lambda rr, Msup=Msup: np.full_like(np.atleast_1d(rr), Msup, dtype=float)
                else:
                    Mh_ = S['Mharm']
                    Min = lambda rr, Msup=Msup, S=S, Mh_=Mh_: Msup * np.minimum(1.0, S['band'](rr) / Mh_)
                    rc = r_cross(Cf, Min, 1e-9 * S['rb'], S['rb'])

                def dv_at(rr, tag=tag, Msup=Msup, vf=vf, rc=rc, Min=Min):
                    R = max(rr, rc)
                    if S['prof'] == 'U' and tag == 'S1':
                        Rg, dv = S['dv_naive_tab']
                        if R >= Rg[-1]:
                            base = dv[-1] * Rg[-1] / R
                        else:
                            base = float(np.exp(np.interp(math.log(max(R, Rg[0])), np.log(Rg), np.log(dv))))
                        return base * Msup / S['Mharm']
                    return FAC * 3 * Q.G * float(Min(R)[0]) / (R * vf)

                def dphi_at(rr, Msup=Msup, rc=rc, Cf=Cf, Min=Min):
                    R = max(rr, rc)
                    val = Q.G * float(Min(R)[0]) / R
                    if rr < R:
                        xs = np.logspace(math.log10(rr), math.log10(R), 400)
                        val += np.trapz(Q.G * Cf(xs) / xs ** 2, xs)
                    return val
                r4, r5 = S['r4'], S['r5']
                dv4 = dv_at(r4); dv5 = dv_at(r5) if r5 else None
                ph4 = dphi_at(r4)
                rho4 = gas_rho(S['prof'], S['Mb'], S['rb'], r4)
                ntot, nH = L.n_of_rho(rho4)
                npost = 4 * ntot
                Treq = L.io12_T_req(npost)
                vtrig = L.v_shock_for(Treq)
                trig = dv4 >= vtrig
                R4 = max(r4, rc)
                e_need = R4 * dv4 / (S['rb'] * vtrig) if trig else 0.0
                p = min(1.0, 0.5 * (e_need / L.E_MED) ** L.TAIL) if trig else 0.0
                tc8, x8 = L.t_cool_yr(ntot, nH, 8000.0); tc10, x10 = L.t_cool_yr(ntot, nH, 1e4)
                out[tag] = {'Msup': Msup, 'vf': vf, 'r_c_pc': rc * 1e3, 'r4_pc': r4 * 1e3, 'dv4': dv4, 'dv5': dv5,
                            'eta_v4': dv4 / CS, 'eta_v5': (dv5 / CS if dv5 else None), 'eta_phi4': ph4 / CS ** 2,
                            'dt_fold_myr': 3 * R4 / vf * Q.TU * 1e3, 't_sc_myr': r4 / CS * Q.TU * 1e3,
                            't_cool_8000_yr': tc8, 't_cool_1e4_yr': tc10, 'n_pre4': ntot, 'n_post4': npost,
                            'T_post4': L.T_post(dv4), 'T_req': Treq, 'v_trig': vtrig, 'trigger': trig, 'e_need': e_need,
                            'p_shape': p, 'inflow_boost': (1 + (dv4 / CS) ** 2) ** 1.5}
            r['variants'] = out
            r['supply'] = '/'.join(out)
            rows.append(r)
    # ---------------- grading
    spec = [r for r in rows if r['fold_specific'] and 'variants' in r]
    shared = [r for r in rows if not r['fold_specific']]
    def trig_rows(prof, tags):
        return [(r, t, v) for r in spec if r['prof'] == prof for t, v in r['variants'].items() if t in tags and v['trigger']]
    tU = trig_rows('U', ('S1', 'S2')); tP = trig_rows('P', ('S1', 'S2'))
    tUc = trig_rows('U', ('S2c',)); tPc = trig_rows('P', ('S2c',))
    def kwords(cands):
        ok = []
        for r, t, v in cands:
            pp = v['p_shape'] if r['prof'] == 'U' else max(v['p_shape'], 0.0)
            fseed = SEED_DC / r['Mb']
            k1 = pp >= 0.5 and fseed * L.M33_MB > L.M33_LIM
            nps = L.n_ps(cos, r['Mh'], 1 / (1 + r['zc']))
            rho = pp * SEED_DC * nps
            k3 = rho > L.RHO_BH_MAX
            tseed = cos.t_of_a(1 / (1 + r['zc'])) * Q.TU
            reach = Q.grow(SEED_DC, tseed, t7, 1.0) >= 10 ** 6.9
            ok.append({'line': r['line'], 'zc': r['zc'], 'mult': r['mult'], 's': r['s'], 'prof': r['prof'], 'supply': t,
                       'p': pp, 'K1_kills': k1, 'K3_rho': rho, 'K3_kills': k3, 'n': pp * nps if reach else 0.0})
        surv = [o for o in ok if not o['K1_kills'] and not o['K3_kills']]
        k2n = max([o['n'] for o in surv], default=0.0)
        return ok, surv, k2n
    proper = [(r, t, v) for (r, t, v) in tU if v['p_shape'] >= 0.5] + tP
    # AMENDMENT_A2: gate rows = S1 / S2 (U and P); [trigger] if none triggers; S2c can only make OPEN ONLY IF
    def kname(ok):
        w = []
        if any(o['K1_kills'] for o in ok): w.append('K1')
        if any(o['K3_kills'] for o in ok): w.append('K3')
        if max([o['n'] for o in ok], default=0.0) < L.LRD_LO: w.append('K2')
        return ', '.join(w)
    if not (tU or tP or tUc or tPc):
        label = 'ROUTE CLOSED [trigger]'
        kk = None
    else:
        okp, survp, k2p = kwords(proper)
        oka, surva, k2a = kwords(tU + tP + tUc + tPc)
        kk = {'proper': okp, 'all': oka, 'K2_proper': k2p, 'K2_all': k2a}
        if survp and k2p >= L.LRD_LO:
            label = 'ROUTE OPEN'
        elif surva and k2a >= L.LRD_LO:
            conds = sorted({f"{o['prof']} {o['supply']} {o['line']} z{o['zc']:g} x{o['mult']} s{o['s']:g} p{o['p']:.1e}" for o in surva})
            label = 'OPEN ONLY IF ' + '; '.join(conds[:6]) + (' ...' if len(conds) > 6 else '')
        elif not (tU or tP):
            label = f'ROUTE CLOSED [trigger] (S2c bracket: {kname(oka)})'
        else:
            label = f'ROUTE CLOSED [{kname(oka)}]'
    # ---------------- report
    def best(tag_set, prof='U'):
        c = [(v['dv4'] / v['v_trig'], r, t, v) for r in spec if r['prof'] == prof for t, v in r['variants'].items() if t in tag_set]
        return max(c, key=lambda q: q[0]) if c else None
    P(f'Rows: {len(rows)} (systems {len(systems)} x mu {len(mus)}); fold-specific {len(spec)}; SHARED (mu r_b > 0.3: the clock '
      f'collapses with the halo, TIED) {len(shared)}.')
    for tags, nm in ((('S1',), 'S1'), (('S2',), 'S2'), (('S2c',), 'S2c (reported bracket)')):
        for prof in ('U', 'P'):
            b = best(tags, prof)
            if b:
                q, r, t, v = b
                P(f'  {nm} {prof}: best dv(r_4)/v_trig = {q:.3g} at {r["line"]} z_c {r["zc"]:g} x{r["mult"]} s {r["s"]:g} '
                  f'(M_sup {v["Msup"]:.2e}, r_c {v["r_c_pc"]:.3g} pc, r_4 {v["r4_pc"]:.3g} pc, dv {v["dv4"]:.3g} km/s, '
                  f'v_trig {v["v_trig"]:.3g}, n_pre {v["n_pre4"]:.3g} cm^-3, T_post {v["T_post4"]:.3g} K)')
    def mx(key, tags=('S1', 'S2'), prof='U'):
        vals = [v[key] for r in spec if r['prof'] == prof for t, v in r['variants'].items() if t in tags and v[key] is not None]
        return max(vals) if vals else float('nan')
    P(f'  Largest over label rows (U, S1/S2): eta_v(r_4) {mx("eta_v4"):.3g}, eta_v(r_5) {mx("eta_v5"):.3g}, eta_Phi(r_4) '
      f'{mx("eta_phi4"):.3g}, inflow boost {mx("inflow_boost"):.3g}, dv(r_4) {mx("dv4"):.3g} km/s.')
    n10 = sum(1 for r in spec if r['prof'] == 'U' for t, v in r['variants'].items() if t in ('S1', 'S2')
              and (v['eta_v4'] >= 0.25 or v['eta_phi4'] * min(1, v['dt_fold_myr'] / v['t_sc_myr']) >= 0.1))
    P(f'  Label rows perturbing the 1e4 Msun of central gas at the 10 % level (eta_v >= 0.25 or eta_Phi >= 0.1 quasi-static): '
      f'{n10} of {sum(1 for r in spec if r["prof"] == "U")}.')
    dts = [(v['dt_fold_myr'], v['t_sc_myr'], v['t_cool_8000_yr'], v['t_cool_1e4_yr']) for r in spec if r['prof'] == 'U'
           for t, v in r['variants'].items() if t in ('S1', 'S2')]
    P(f'  Spike duration 3 max(r_4, r_c)/v_f {min(d[0] for d in dts):.3g}-{max(d[0] for d in dts):.3g} Myr; sound crossing of '
      f'r_4 {min(d[1] for d in dts):.3g}-{max(d[1] for d in dts):.3g} Myr; cooling time at n(r_4) (Cen 92, FROM MEMORY) '
      f'8000 K {min(d[2] for d in dts):.2g}-{max(d[2] for d in dts):.2g} yr, 1e4 K {min(d[3] for d in dts):.2g}-'
      f'{max(d[3] for d in dts):.2g} yr.')
    P(f'  Triggering rows: U S1/S2 {len(tU)}, P S1/S2 {len(tP)}, U S2c {len(tUc)}, P S2c {len(tPc)}.')
    if kk:
        for o in kk['all'][:12]:
            P(f'    {o}')
        P(f'  K2 population: proper {kk["K2_proper"]:.2e}, all {kk["K2_all"]:.2e} cMpc^-3 (threshold {L.LRD_LO:.0e}).')
    # QSG3 all-clock ceiling bracket (reported): U S1 rows
    q3 = []
    for S in systems:
        if S['prof'] != 'U' or S['r4'] is None:
            continue
        sy = Q.System(cos, S['Mb'], S['zc'], S['s'], 'U')
        for name, mu in mus.items():
            if (mu / 1e3) * S['rb'] > 0.3 or S['R178'] > 1e3 / mu:
                continue
            Msup = share * S['Mb'] if MUT else S['Mharm']
            rc = brentq(lambda rr: sy.ceiling(rr, f, mu)[0][0] - Msup, 1e-15, 1e8)
            R = max(S['r4'], rc)
            Rg, dv = S['dv_naive_tab']
            base = float(np.exp(np.interp(math.log(max(min(R, Rg[-1]), Rg[0])), np.log(Rg), np.log(dv))))
            dv4 = base * Msup / S['Mharm']
            ntot, _ = L.n_of_rho(gas_rho('U', S['Mb'], S['rb'], S['r4']))
            q3.append(dv4 / L.v_shock_for(L.io12_T_req(4 * ntot)))
    P(f'  QSG3 all-clock ceiling (reported, S1 U rows): best dv(r_4)/v_trig = {max(q3):.3g}.')
    hostflag = sum(1 for r, t, v in tU + tP + tUc + tPc if r['host_flag'])
    P(f'LABEL E3 {f}: {label} (NOT ADOPTED). Triggering rows with the host flag (mu_K < 5.6e3: host formation assumed): {hostflag}.')
    RES['footings'][f] = {'label': label, 'FAC': FAC, 'ratio_range': [min(ratios), max(ratios)], 'n_rows': len(rows),
                          'n_fold_specific': len(spec), 'n_shared': len(shared), 'triggers': {'U': len(tU), 'P': len(tP),
                          'U_S2c': len(tUc), 'P_S2c': len(tPc)}, 'K': kk, 'qsg3_ceiling_best_ratio': max(q3),
                          'n_10pct': n10, 'rows': rows}
RES['wall_s'] = time.time() - T0
P(f'\nWall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
P.close()
for f in RES['footings']:
    for r in RES['footings'][f]['rows']:
        r.pop('band', None)
L.json_dump(RES, L.HERE / f'qsg4_e3{TAG}.json')
