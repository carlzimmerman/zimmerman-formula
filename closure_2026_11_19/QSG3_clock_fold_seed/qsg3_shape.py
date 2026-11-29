#!/usr/bin/env python3
"""QSG3 T2: non-sphericity and tidal-torque shear. Peaks sampled with BBKS weighting; uniform homogeneous-ellipsoid core
(exactly harmonic: the most favourable profile); clock map x = F(t) X. Mass inside r at the best time, impact-parameter
(angular-momentum) capture fraction, hole tests, and the tail probability of a near-point focus.

    nice -n 15 env OMP_NUM_THREADS=1 python3 qsg3_shape.py -> qsg3_shape.out / qsg3_shape.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import qsg3_lib as L

HERE = Path(__file__).resolve().parent
T0 = time.time()
OUT = []
NSHAPE = 150
RC1, RC2 = 1e-3, 1e-5
rng = np.random.default_rng(20261120)


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)


def candidates(sol, S, fo):
    """Grid of F(t) over the focusing window, plus the roots of det F with the slope of the smallest singular value."""
    d = fo['tf'] - S.ti
    tt = np.linspace(S.ti + 0.5 * d, S.ti + 1.8 * d, 2400)
    Y = sol.sol(tt)
    F = Y[:9].T.reshape(-1, 3, 3)
    det = np.linalg.det(F)
    roots = []
    for i in np.where(np.diff(np.sign(det)) != 0)[0]:
        g = lambda t: np.linalg.det(sol.sol(t)[:9].reshape(3, 3))
        tr = brentq(g, tt[i], tt[i + 1], xtol=1e-13 * abs(tt[i]), rtol=1e-15)
        e = 1e-7 * d
        sa = np.linalg.svd(sol.sol(tr + e)[:9].reshape(3, 3), compute_uv=False)
        roots.append((tr, max(sa[-1] / e, 1e-300)))
    return tt, F, roots


def deliver_fn(sol, S, fo, nbar, RL):
    tt, F, roots = candidates(sol, S, fo)
    svg = np.linalg.svd(F, compute_uv=False)                  # (n, 3)

    def deliver(R):
        R = np.atleast_1d(R)
        best = np.max(np.prod(np.minimum(R[:, None, None] / np.maximum(svg[None], 1e-300), RL), axis=2), axis=1)
        for tr, c in roots:            # candidate times: the root (smallest singular value 0) and root +- R/(RL c)
            sv0 = np.linalg.svd(sol.sol(tr)[:9].reshape(3, 3), compute_uv=False); sv0[-1] = 0.0
            best = np.maximum(best, np.prod(np.minimum(R[:, None] / np.maximum(sv0[None], 1e-300), RL), axis=1))
            for sgn in (-1.0, 1.0):
                tc = tr + sgn * R / (RL * c)
                Fc = sol.sol(tc)[:9].T.reshape(-1, 3, 3)
                sv = np.linalg.svd(Fc, compute_uv=False)
                best = np.maximum(best, np.prod(np.minimum(R[:, None] / np.maximum(sv, 1e-300), RL), axis=1))
        return nbar * (4 * math.pi / 3) * best
    return deliver, tt, F, roots


def run_row(f, cos, Mb, zc, s, nu, asph, shear, store_median_am=False):
    S = L.System(cos, Mb, zc, s, 'U')
    fo = S.focus()
    RL = S.rb / fo['fmax']
    Mharm = (4 * math.pi / 3) * S.nbar_i * RL ** 3
    mom = cos.gauss_moments(S.Mh)
    Hs, Ts, wt = L.sample_peaks(nu, mom['gamma'], 60000, rng)
    sel = wt > 0
    idx = rng.choice(np.where(sel)[0], size=NSHAPE, p=wt[sel] / wt[sel].sum())
    a = S.ai
    shfac = -cos.fgrowth(a) * cos.H_of_a(a) * cos.D(a) * mom['s0']
    res = []
    Rg = np.logspace(-14, math.log10(S.rb), 160)
    for n, k in enumerate(idx):
        lam, V = np.linalg.eigh(-Hs[k])
        ax = lam ** -0.5; ax = ax / np.cbrt(ax.prod())
        if asph == 'half':
            ax = 1 + 0.5 * (ax - 1); ax = ax / np.cbrt(ax.prod())
        Av = L.ellipsoid_A(ax)
        Tt = Ts[k] - np.trace(Ts[k]) / 3 * np.eye(3)
        Dsh = shfac * Tt if shear else np.zeros((3, 3))
        sol, _ = S.matrix_focus(Av, V, Dsh)
        deliver, tt, F, roots = deliver_fn(sol, S, fo, S.nbar_i, RL)
        dall = deliver(np.concatenate([Rg, [RC1, RC2]]))
        dg = dall[:-2]
        dfun = lambda R, Rg=Rg, dg=dg: np.exp(np.interp(np.log(R), np.log(Rg), np.log(np.maximum(dg, 1e-300))))
        e, p, x = L.shape_ep(Hs[k][None])
        troots = [r[0] for r in roots]
        spread = (max(troots) - min(troots)) / (fo['tf'] - S.ti) if len(troots) >= 2 else float('nan')
        rec = {'e': float(e[0]), 'p': float(p[0]), 'M1pc': float(dall[-2]), 'M001pc': float(dall[-1]),
               'nroots': len(roots), 'root_spread_rel': spread}
        for NS in (1, 1000):
            sv_, Mb_, rat = L.hole_test(dfun, NS, Mmax=Mharm)
            rec[f'hole_NS{NS}'] = sv_; rec[f'ratio_NS{NS}'] = rat
        res.append(rec)
    M1 = np.array([r['M1pc'] for r in res]); M2 = np.array([r['M001pc'] for r in res])
    es = np.array([r['e'] for r in res]); spr = np.array([r['root_spread_rel'] for r in res])
    ok = np.isfinite(spr) & (es > 0)
    ke = float(np.median(spr[ok] / es[ok])) if ok.any() else float('nan')
    out = {'footing': f, 'Mb': Mb, 'zc': zc, 's': s, 'nu': nu, 'asph': asph, 'shear': shear, 'M_harm': Mharm,
           'R_L_kpc': RL, 'rb_kpc': S.rb, 'gamma': mom['gamma'],
           'frac1pc_median': float(np.median(M1) / Mharm), 'frac1pc_best1pct': float(np.quantile(M1, 0.99) / Mharm),
           'frac1pc_best': float(M1.max() / Mharm), 'frac001pc_median': float(np.median(M2) / Mharm),
           'frac001pc_best': float(M2.max() / Mharm), 'M1pc_best': float(M1.max()), 'M001pc_best': float(M2.max()),
           'hole_any_NS1': any(r['hole_NS1'] for r in res), 'hole_any_NS1000': any(r['hole_NS1000'] for r in res),
           'ratio_best_NS1': max(r['ratio_NS1'] for r in res), 'ratio_best_NS1000': max(r['ratio_NS1000'] for r in res),
           'e_median': float(np.median(es)), 'e_min': float(es.min()), 'k_spread_over_e': ke,
           'tf_minus_ti': fo['tf'] - S.ti, 'fp_tf': fo['fp']}
    # impact-parameter (angular-momentum) capture fraction for the median-e shape of this row
    km = idx[int(np.argsort(es)[len(es) // 2])]
    lam, V = np.linalg.eigh(-Hs[km]); ax = lam ** -0.5; ax = ax / np.cbrt(ax.prod())
    if asph == 'half':
        ax = 1 + 0.5 * (ax - 1); ax = ax / np.cbrt(ax.prod())
    Tt = Ts[km] - np.trace(Ts[km]) / 3 * np.eye(3)
    sol, _ = S.matrix_focus(L.ellipsoid_A(ax), V, shfac * Tt if shear else np.zeros((3, 3)))
    d = fo['tf'] - S.ti
    tt = np.linspace(S.ti + 0.5 * d, S.ti + 1.8 * d, 2400)
    Y = sol.sol(tt); F = Y[:9].T.reshape(-1, 3, 3); Fp = Y[9:].T.reshape(-1, 3, 3)
    Ne = 20000
    u = rng.standard_normal((Ne, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    X = u * (RL * rng.random(Ne) ** (1 / 3))[:, None]
    bmin = np.full(Ne, np.inf)
    for c0 in range(0, Ne, 2000):
        Xc = X[c0:c0 + 2000]
        x = np.einsum('tij,nj->tni', F, Xc); v = np.einsum('tij,nj->tni', Fp, Xc)
        rr = np.linalg.norm(x, axis=2)
        k0 = np.argmin(rr, axis=0)
        xk = x[k0, np.arange(len(Xc))]; vk = v[k0, np.arange(len(Xc))]
        b = np.linalg.norm(np.cross(xk, vk), axis=1) / np.maximum(np.linalg.norm(vk, axis=1), 1e-300)
        bmin[c0:c0 + 2000] = np.minimum(rr[k0, np.arange(len(Xc))], b)
    out['am_frac_1pc'] = float((bmin < RC1).mean()); out['am_frac_001pc'] = float((bmin < RC2).mean())
    out['am_Ne'] = Ne
    return out


rows = []
CONF = [(Mb, zc, s, 3.0) for Mb in (1e6, 1e8) for zc in (10.0, 20.0) for s in (1.0, 0.1)] + \
       [(1e8, 10.0, 0.1, 2.0), (1e8, 10.0, 0.1, 4.0)]
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    for (Mb, zc, s, nu) in CONF:
        for asph in ('lagr', 'half'):
            for shear in (False, True):
                if nu != 3.0 and (asph != 'lagr'):
                    continue
                r = run_row(f, cos, Mb, zc, s, nu, asph, shear)
                rows.append(r)
                P(f'{f:9s} M_b {Mb:.0e} z_c {zc:4.0f} s {s:<4g} nu {nu:g} {asph:4s} shear {str(shear):5s}: M_harm {r["M_harm"]:.3g}; '
                  f'fraction in 1 pc median {r["frac1pc_median"]:.2e}, best 1% {r["frac1pc_best1pct"]:.2e}, best {r["frac1pc_best"]:.2e}; '
                  f'in 0.01 pc median {r["frac001pc_median"]:.2e}, best {r["frac001pc_best"]:.2e}; impact-parameter fraction '
                  f'< 1 pc {r["am_frac_1pc"]:.2e}, < 0.01 pc {r["am_frac_001pc"]:.2e} (N {r["am_Ne"]}); hole NS1/NS1e3 '
                  f'{r["hole_any_NS1"]}/{r["hole_any_NS1000"]} (best delivered/M at R_S {r["ratio_best_NS1"]:.1e} / {r["ratio_best_NS1000"]:.1e}); '
                  f'median e {r["e_median"]:.3f}, min e {r["e_min"]:.3f}; focus-time spread / e {r["k_spread_over_e"]:.2f}')

# tail estimate: eccentricity needed for a hole at N_S = 1 and its BBKS-weighted probability
tails = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    best = None
    for r in [x for x in rows if x['footing'] == f and x['nu'] == 3.0 and x['asph'] == 'lagr' and not x['shear']]:
        mom = cos.gauss_moments(r['Mb'] / cos.fb)
        Hs, Ts, wt = L.sample_peaks(3.0, mom['gamma'], 400000, rng)
        e, p, x = L.shape_ep(Hs[wt > 0]); w = wt[wt > 0]
        eps = np.array([0.03, 0.04, 0.05, 0.06, 0.08])
        Pc = np.array([w[e < ee].sum() / w.sum() for ee in eps])
        sl, ic = np.polyfit(np.log(eps), np.log(np.maximum(Pc, 1e-30)), 1)
        M = r['M_harm']
        RS = 2 * L.G * M / L.C_KMS ** 2
        # point focus inside R_S needs every singular value <= R_S/R_L at one time; root spread ~ k e (t_f - t_i), slope |f'|
        e_req = 2 * RS / (r['R_L_kpc'] * abs(r['fp_tf']) * r['k_spread_over_e'] * r['tf_minus_ti'])
        logP = float(ic + sl * math.log(e_req)) / math.log(10)
        a = 1 / (1 + r['zc'])
        n_sys = cos.ps_n_above(r['Mb'] / cos.fb, a)                       # per Mpc^3 comoving
        VH = 4 / 3 * math.pi * (3e3 * 14.0 / cos.h * 1.0) ** 3            # Mpc^3, rough comoving Hubble volume (14 Gpc radius)
        t = {'Mb': r['Mb'], 'zc': r['zc'], 's': r['s'], 'M_harm': M, 'R_S_kpc': RS, 'e_req': e_req, 'tail_slope': sl,
             'log10_P_e_lt_ereq': logP, 'n_sys_per_Mpc3': n_sys, 'log10_expected_in_hubble_volume': logP + math.log10(max(n_sys * VH, 1e-300))}
        if best is None or t['log10_expected_in_hubble_volume'] > best['log10_expected_in_hubble_volume']:
            best = t
        tails.setdefault(f, []).append(t)
    P(f'TAIL {f}: most favourable row M_b {best["Mb"]:.0e} z_c {best["zc"]:g} s {best["s"]:g}: e_req {best["e_req"]:.1e}, '
      f'P(e < e_req) ~ 10^{best["log10_P_e_lt_ereq"]:.0f} (tail slope {best["tail_slope"]:.2f}), expected such folds in a Hubble volume '
      f'~ 10^{best["log10_expected_in_hubble_volume"]:.0f}')

summ = {}
for f in L.FOOTINGS:
    R = [r for r in rows if r['footing'] == f]
    summ[f] = {'hole_any_NS1': any(r['hole_any_NS1'] for r in R), 'hole_any_NS1000': any(r['hole_any_NS1000'] for r in R),
               'ratio_best_NS1': max(r['ratio_best_NS1'] for r in R), 'ratio_best_NS1000': max(r['ratio_best_NS1000'] for r in R),
               'M1pc_best': max(r['M1pc_best'] for r in R), 'M001pc_best': max(r['M001pc_best'] for r in R),
               'frac1pc_median_range': [min(r['frac1pc_median'] for r in R), max(r['frac1pc_median'] for r in R)],
               'frac001pc_median_range': [min(r['frac001pc_median'] for r in R), max(r['frac001pc_median'] for r in R)],
               'am_frac_1pc_range': [min(r['am_frac_1pc'] for r in R), max(r['am_frac_1pc'] for r in R)],
               'am_frac_001pc_max': max(r['am_frac_001pc'] for r in R)}
    s = summ[f]
    P(f'SUMMARY {f}: V-naive triaxial hole (N_S 1 / 1e3) in any sampled shape: {s["hole_any_NS1"]} / {s["hole_any_NS1000"]} '
      f'(best delivered/M at R_S {s["ratio_best_NS1"]:.1e} / {s["ratio_best_NS1000"]:.1e}); best mass in 1 pc {s["M1pc_best"]:.3g}, in 0.01 pc '
      f'{s["M001pc_best"]:.3g}; median fraction in 1 pc {s["frac1pc_median_range"][0]:.1e}-{s["frac1pc_median_range"][1]:.1e}, '
      f'in 0.01 pc {s["frac001pc_median_range"][0]:.1e}-{s["frac001pc_median_range"][1]:.1e}; impact-parameter fraction < 1 pc '
      f'{s["am_frac_1pc_range"][0]:.1e}-{s["am_frac_1pc_range"][1]:.1e}, < 0.01 pc max {s["am_frac_001pc_max"]:.1e}')
wall = time.time() - T0
P(f'Wall time {wall:.1f} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
json.dump({'rows': rows, 'tails': tails, 'summary': summ, 'wall_s': wall, 'NSHAPE': NSHAPE,
           'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'},
          open(HERE / 'qsg3_shape.json', 'w'), indent=1, default=float)
(HERE / 'qsg3_shape.out').write_text('\n'.join(OUT) + '\n')
