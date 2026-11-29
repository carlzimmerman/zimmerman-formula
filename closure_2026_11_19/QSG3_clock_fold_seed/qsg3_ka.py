#!/usr/bin/env python3
"""QSG3 known answers KA1-KA5 (FROZEN_CRITERIA.md section 7) and reported checks.

    nice -n 15 env OMP_NUM_THREADS=1 python3 qsg3_ka.py -> qsg3_ka.out / qsg3_ka.json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
"""
import json, math, time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import qsg3_lib as L

HERE = Path(__file__).resolve().parent
T0 = time.time()
OUT, RES = [], {'note': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.'}


def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)


P('QSG3 known answers. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')

# ---------------- KA1: COL1's focus times ----------------
COL1 = {9.4: 0.1533, 10.45: 0.0824, 10.7: 0.0712, 10.9: 0.0633}
ka1 = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_kd1(f)
    ti = cos.t_of_a(1 / 11); H = cos.H_of_a(1 / 11)
    for lM, tc in COL1.items():
        Mb = 10 ** lM
        r0 = 0.01

        def rhs(t, y):
            a = cos.a_of_t(t); M = Mb * float(L.smoothstep((t - ti) / (1 / L.TU)))
            g = -L.G * M * y[0] / (y[0] ** 2 + 1.0) ** 1.5 + (-(4 * math.pi / 3) * L.G * (cos.nbar0 + cos.rhob0) * a ** -3 + cos.OL * cos.H0 ** 2) * y[0]
            return [y[1], g]
        ev = lambda t, y: y[0] - 1e-6 * r0; ev.terminal = True; ev.direction = -1
        sol = solve_ivp(rhs, (ti, ti + 1 / L.TU), [r0, H * r0], events=ev, rtol=1e-10, atol=1e-14, max_step=1e-4)
        tg = (sol.t_events[0][0] - ti) * L.TU
        ka1[f'{f}|{lM}'] = {'t_gyr': tg, 'COL1': tc, 'diff': tg - tc, 'pass': abs(tg - tc) <= 2e-4}
ka1_pass = all(v['pass'] for v in ka1.values())
P('KA1 COL1 focus times (Gyr after z 10):', '; '.join(f'{k} {v["t_gyr"]:.4f} vs {v["COL1"]}' for k, v in ka1.items()),
  '->', 'PASS' if ka1_pass else 'FAIL')
RES['KA1'] = {'rows': ka1, 'pass': ka1_pass}

# ---------------- KA2: TTT spin of collisionless proto-haloes ----------------
rng = np.random.default_rng(20261119)
ka2 = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    for Mh in (1e8, 1e10, 1e12):
        mom = cos.gauss_moments(Mh)
        for nu in (2.0, 3.0, 4.0):
            Hs, Ts, wt = L.sample_peaks(nu, mom['gamma'], 100000, rng)
            sel = wt > 0
            Hs, Ts, wt = Hs[sel], Ts[sel], wt[sel]
            lam, V = np.linalg.eigh(-Hs)
            VL = Mh / cos.rhom0_Mpc()
            qL = (3 * VL / (4 * math.pi)) ** (1 / 3) * 1e3            # kpc comoving
            ax = lam ** -0.5
            ax = ax / np.cbrt(np.prod(ax, axis=1))[:, None] * qL
            I = (Mh / 5) * np.einsum('nij,nj,nkj->nik', V, ax ** 2, V)
            IT = I @ (Ts * mom['s0'])
            Lv = np.stack([IT[:, 1, 2] - IT[:, 2, 1], IT[:, 2, 0] - IT[:, 0, 2], IT[:, 0, 1] - IT[:, 1, 0]], axis=1)
            Lmag = np.linalg.norm(Lv, axis=1)
            Dc = 1.686 / (nu * mom['s0'])
            ac = cos.a_of_D(Dc)
            tta = 0.5 * cos.t_of_a(ac); ata = cos.a_of_t(tta)
            Ddot = cos.fgrowth(ata) * cos.H_of_a(ata) * cos.D(ata)
            Lphys = ata ** 2 * Ddot * Lmag
            Rta = (3 * Mh / (4 * math.pi * 5.55 * cos.rhom0 * ata ** -3)) ** (1 / 3)
            E = 0.6 * L.G * Mh ** 2 / Rta
            lamb = Lphys * math.sqrt(E) / (L.G * Mh ** 2.5)
            ka2[f'{f}|{Mh:.0e}|{nu:g}'] = {'median': L.wquant(lamb, wt, 0.5), 'q16': L.wquant(lamb, wt, 0.16),
                                          'q84': L.wquant(lamb, wt, 0.84), 'gamma': mom['gamma'], 'z_ta': 1 / ata - 1}
meds = [v['median'] for v in ka2.values()]
ka2_pass = all(0.013 <= m <= 0.12 for m in meds)
P('KA2 TTT lambda medians (footing|M_h|nu):', '; '.join(f'{k} {v["median"]:.3f}' for k, v in ka2.items()), '->',
  'PASS' if ka2_pass else 'FAIL', f'(range {min(meds):.3f}-{max(meds):.3f}; window 0.013-0.12)')
RES['KA2'] = {'rows': ka2, 'pass': ka2_pass}

# ---------------- KA3: flux cap with X14's exact U ----------------
ka3 = {}
for f in L.FOOTINGS:
    a0 = L.a0_kpc(f)
    Mc, R0, w = 1e5, 0.1, 100.0                          # clock charge, radius (kpc), core frequency (km/s/kpc)
    N = 400
    mj = (np.arange(N) + 0.5) / N * Mc                    # enclosed charge at each shell (equal-charge shells)
    X = R0 * (mj / Mc) ** (1 / 3)
    Tq = 0.5 * math.pi / w
    tg = np.linspace(0, 2.2 * Tq, 6001)
    rt = np.zeros((N, len(tg)))
    for j in range(N):
        rw = math.sqrt(L.G * mj[j] / a0)

        def rhs(t, y, m=mj[j]):
            yy = L.G * m / y[0] ** 2
            return [y[1], -w * w * y[0] + yy * yy / (a0 - yy)]
        sol = solve_ivp(rhs, (0, tg[-1]), [X[j], 0.0], t_eval=tg, method='DOP853', rtol=1e-11, atol=1e-16)
        if sol.status != 0 or len(sol.t) != len(tg):
            rt[j] = np.nan
        else:
            rt[j] = sol.y[0]
    ok_rows = np.isfinite(rt).all(axis=1)
    crossed = bool((np.diff(rt[ok_rows], axis=0) < 0).any())
    reads = {}
    for rr in (0.003, 0.006, 0.012):
        dm = Mc / N
        Min = (np.where(rt[ok_rows] < rr, dm, 0.0)).sum(axis=0)
        cap = a0 * rr * rr / L.G
        reads[f'{rr:g}'] = {'max_M_in': float(Min.max()), 'cap': cap, 'ratio': float(Min.max() / cap),
                            'naive': Mc}
    ok = all(v['ratio'] <= 1 + 1e-3 and (v['naive'] <= v['cap'] or v['ratio'] >= 0.9) for v in reads.values())
    ka3[f] = {'reads': reads, 'shells_failed': int((~ok_rows).sum()), 'crossing_seen': crossed, 'pass': ok}
ka3_pass = all(v['pass'] for v in ka3.values())
P('KA3 flux cap (max M(<r) / (a0 r^2/G) at 3 / 6 / 12 pc):',
  '; '.join(f + ' ' + ' / '.join(f'{v["ratio"]:.4f}' for v in ka3[f]['reads'].values()) for f in ka3), '->',
  'PASS' if ka3_pass else 'FAIL')
RES['KA3'] = {'rows': ka3, 'pass': ka3_pass}

# ---------------- KA4: variational A^3 g(t_f) against direct integration (Plummer) ----------------
ka4 = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    S = L.System(cos, 1e8, 15.0, 0.1, 'P')
    fo = S.focus()
    H = cos.H_of_a(S.ai)
    out = {}
    for frac in (1e-2, 3e-3):
        A = frac * S.rb

        def rhs(t, y):
            r = y[0]
            g = -L.G * S.Mb * S.ramp(t) * r / (r * r + S.rb ** 2) ** 1.5 - S.w_bg2(t) * r
            return [y[1], g]
        sol = solve_ivp(rhs, (S.ti, fo['tf']), [A, H * A], method='DOP853', rtol=1e-13, atol=1e-20)
        rd = sol.y[0, -1]
        out[f'{frac:g}'] = {'r_direct': float(rd), 'A3g': A ** 3 * fo['g'], 'ratio': float(rd / (A ** 3 * fo['g']))}
    ka4[f] = {'reads': out, 'pass': abs(out['0.01']['ratio'] - 1) <= 0.05}
ka4_pass = all(v['pass'] for v in ka4.values())
P('KA4 variational vs direct (ratio at A/r_b 1e-2, 3e-3):',
  '; '.join(f + ' ' + ' / '.join(f'{v["ratio"]:.4f}' for v in ka4[f]['reads'].values()) for f in ka4), '->',
  'PASS' if ka4_pass else 'FAIL')
RES['KA4'] = {'rows': ka4, 'pass': ka4_pass}

# ---------------- KA5: matrix model, spherical, no shear ----------------
ka5 = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    S = L.System(cos, 1e8, 15.0, 0.1, 'U')
    sol, fo = S.matrix_focus(np.full(3, 2 / 3), np.eye(3), np.zeros((3, 3)))
    Ff = sol.sol(fo['tf'])[:9].reshape(3, 3)
    sv = np.linalg.svd(Ff, compute_uv=False)
    tt = np.linspace(S.ti, fo['tf'] * 1.5 - 0.5 * S.ti, 20001)
    dets = np.array([np.linalg.det(sol.sol(t)[:9].reshape(3, 3)) for t in tt])
    i = np.where(np.diff(np.sign(dets)) != 0)[0][0]
    from scipy.optimize import brentq
    troot = brentq(lambda t: np.linalg.det(sol.sol(t)[:9].reshape(3, 3)), tt[i], tt[i + 1], xtol=1e-14)
    rel = abs(troot - fo['tf']) / (fo['tf'] - S.ti)
    ka5[f] = {'sv_at_tf': sv.tolist(), 'root_rel_diff': rel, 'pass': rel <= 1e-6 and sv.max() <= 1e-6}
ka5_pass = all(v['pass'] for v in ka5.values())
P('KA5 matrix model (max singular value at t_f; root offset):',
  '; '.join(f'{f} {max(v["sv_at_tf"]):.1e}; {v["root_rel_diff"]:.1e}' for f, v in ka5.items()), '->',
  'PASS' if ka5_pass else 'FAIL')
RES['KA5'] = {'rows': ka5, 'pass': ka5_pass}

# ---------------- reported checks (comparators FROM MEMORY) ----------------
rep = {}
for f in L.FOOTINGS:
    cos = L.Cosmo.from_fit(f)
    mom = cos.gauss_moments(1e8)
    Hs, Ts, wt = L.sample_peaks(3.0, mom['gamma'], 400000, rng)
    sel = wt > 0
    e, p, x = L.shape_ep(Hs[sel]); w = wt[sel]
    xm = float((x * w).sum() / w.sum())
    em_bbks = 1 / (math.sqrt(5) * xm * math.sqrt(1 + 6 / (5 * xm * xm)))
    eps = np.array([0.03, 0.04, 0.05, 0.06, 0.08])
    Pc = np.array([w[e < ee].sum() / w.sum() for ee in eps])
    slope = float(np.polyfit(np.log(eps), np.log(np.maximum(Pc, 1e-30)), 1)[0])
    rep[f] = {'sigma8': cos.sigma8(), 'gamma_1e8': mom['gamma'], 'mean_x_nu3': xm, 'median_e_nu3': L.wquant(e, w, 0.5),
              'mode_e_bbks_formula': em_bbks, 'median_p_nu3': L.wquant(p, w, 0.5), 'tail_slope_P(e<eps)': slope,
              'P_e_lt_0.05': float(Pc[2])}
P('Reported: ' + '; '.join(f'{f}: sigma8 {v["sigma8"]:.3f}, gamma(1e8) {v["gamma_1e8"]:.3f}, <x|nu 3> {v["mean_x_nu3"]:.2f}, '
                           f'median e {v["median_e_nu3"]:.3f} (BBKS mode formula {v["mode_e_bbks_formula"]:.3f}), '
                           f'tail slope {v["tail_slope_P(e<eps)"]:.2f}' for f, v in rep.items()))
RES['reported'] = rep
RES['all_pass'] = all(RES[k]['pass'] for k in ('KA1', 'KA2', 'KA3', 'KA4', 'KA5'))
RES['wall_s'] = time.time() - T0
P(f'All KA pass: {RES["all_pass"]}. Wall time {RES["wall_s"]:.1f} s.')
P('kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.')
json.dump(RES, open(HERE / 'qsg3_ka.json', 'w'), indent=1, default=float)
(HERE / 'qsg3_ka.out').write_text('\n'.join(OUT) + '\n')
