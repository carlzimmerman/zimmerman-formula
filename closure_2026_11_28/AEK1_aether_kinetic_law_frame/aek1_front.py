#!/usr/bin/env python3
"""AEK1 front: does the law frame u stand in a galaxy, starting geodesic (cosmological frame) at turnaround? C_u+, c14 = 0.

Reduced spherical system (aek1_derive.py A1-A3), dimensionless x = r/r_M, tau = t v_f/r_M, p = 4 pi G P / a0, v = tilt / v_f:
    dv/dtau = F(p) - y(x),  F(p) = p^2/(1 - p),  y = g_N / a0 (Plummer, scale b)
    dp/dtau = (sigma^2 / 2) d_x theta,  theta = x^-2 d_x (x^2 v),  sigma = s / v_f,  s^2 = c123 c^2
Exact scaling: the solution at sigma is the sigma = 1 solution at tau sigma (v -> v / sigma); checked by a sigma = 2 run.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Run:  nice -n 19 python3 aek1_front.py            -> aek1_front.out / .json
      nice -n 19 python3 aek1_front.py --mutate   -> aek1_front_MUTATE.out / .json  (MT1: g_N sign flipped)
"""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MUTATE = '--mutate' in sys.argv
T0 = time.time()
LOG = []


def out(s=''):
    LOG.append(s)
    print(s, flush=True)


RES = {'lane': 'AEK1', 'script': 'aek1_front.py', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest()}
out('AEK1 front. kappa = 1/2 FITTED; not theory closed.' + (' MUTATE (MT1: g_N sign flipped).' if MUTATE else ''))

XS = [4, 6, 8, 10, 12, 15, 18, 21, 24, 27, 30]
SGN = -1.0 if MUTATE else 1.0


def F(p):
    # odd in p: P = J'(|a|) a_hat (fixed after a first run used p^2/(1-p), which is wrong for p < 0)
    q = np.abs(p)
    return p * q / (1 - q)


def Fp(p):
    q = np.abs(p)
    return (2 * q - q * q) / (1 - q) ** 2


def GF(p):
    q = np.abs(p)
    return -q - q * q / 2 - np.log(1 - q)


def p_law_of(y):
    a = 0.5 * (y + np.sqrt(y * y + 4 * y))
    return a / (1 + a)


def run(dx, Xout, b, sigma, tau_end, start_static=False, samples=1000, x_in=0.0):
    N = int(round(Xout / dx))
    xg = np.arange(N + 1) * dx
    xh = 0.5 * (xg[1:] + xg[:-1])
    m = xg ** 3 / (xg ** 2 + b * b) ** 1.5
    y = np.zeros_like(xg)
    y[1:] = SGN * m[1:] / xg[1:] ** 2
    yabs = np.abs(y)
    pl = p_law_of(yabs)
    v = np.zeros_like(xg)
    p = pl.copy() if start_static else np.zeros_like(xg)
    p[0] = 0.0
    core = xg < x_in
    p[core] = pl[core]
    Eex0 = float(np.sum(-(GF(pl) - yabs * pl) * xg ** 2 * dx))
    t_fold = None
    pdesign = min(0.9, 1.8 * pl.max())        # energy bound on overshoot is ~sqrt(3) p_law in the deep regime
    cmax = sigma * np.sqrt(Fp(pdesign) / 2)
    dt = 0.25 * dx / cmax
    nsteps = int(np.ceil(tau_end / dt))
    dt = tau_end / nsteps
    w = xg ** 2 * dx
    wh = (xg[1:] ** 3 - xg[:-1] ** 3) / 3   # cell volumes / 4 pi: div is the exact negative adjoint of grad

    def theta(v):
        return (xg[1:] ** 2 * v[1:] - xg[:-1] ** 2 * v[:-1]) / wh

    def energy(v, p):
        th = theta(v)
        e_n = GF(p) - y * p
        return 0.25 * sigma ** 2 * th ** 2, e_n

    U_law = GF(pl) - yabs * pl
    idx = {X: int(round(X / dx)) for X in XS if X < Xout}
    t_stand = {X: None for X in idx}
    pmax_seen = 0.0
    hist = {'tau': [], 'E_ex_in': {X: [] for X in idx}, 'p_over_law': {X: [] for X in idx}, 'E_tot': []}
    E0 = None
    every = max(1, nsteps // samples)
    for n in range(nsteps + 1):
        if n % every == 0 or n == nsteps:
            ek, en = energy(v, p)
            exn = (en - U_law) * w
            ekh = ek * wh
            Et = exn.sum() + ekh.sum()
            if E0 is None:
                E0 = Et
            if abs(Et - E0) > 1e-2 * Eex0 and t_fold is None:
                t_fold = n * dt
                break
            hist['tau'].append(n * dt)
            hist['E_tot'].append(Et)
            for X, i in idx.items():
                hist['E_ex_in'][X].append(exn[:i + 1].sum() + ekh[:i].sum())
                hist['p_over_law'][X].append(p[i] / pl[i])
        if n == nsteps:
            break
        th = theta(v)
        dth = np.zeros_like(xg)
        dth[1:-1] = (th[1:] - th[:-1]) / dx
        p += dt * 0.5 * sigma ** 2 * dth
        p[0] = 0.0
        p[-1] = 0.0
        p[core] = pl[core]
        pm = float(np.abs(p).max())
        pmax_seen = max(pmax_seen, pm)
        if not np.isfinite(pm) or pm > pdesign:
            t_fold = n * dt
            break
        v += dt * (F(p) - y)
        v[0] = 0.0
        v[-1] = 0.0
        v[core] = 0.0
        tnow = (n + 1) * dt
        for X, i in idx.items():
            if t_stand[X] is None and p[i] >= 0.9 * pl[i]:
                t_stand[X] = tnow
    Et = np.array(hist['E_tot'])
    drift = float(np.max(np.abs(Et - Et[0])) / Eex0)
    return dict(t_fold=t_fold, Eex0=Eex0, t_stand=t_stand, hist=hist, drift=drift, pmax=pmax_seen, pdesign=pdesign, dt=dt, nsteps=nsteps,
                E0_in={X: hist['E_ex_in'][X][0] for X in idx}, p_law={X: float(pl[i]) for X, i in idx.items()},
                static_err=float(np.max(np.abs(p - pl)[1:-1] / pl[1:-1])) if start_static else None,
                p_final={X: float(p[i] / pl[i]) for X, i in idx.items()})


# ---------------------------------------------------------------- KA5: static law stays static
ka5 = run(0.05, 120.0, 1.0, 1.0, 50.0, start_static=True, samples=20)
RES['KA5'] = dict(max_rel_dev=ka5['static_err'], ok=bool(ka5['static_err'] < 1e-6))
out(f"KA5 static law start, tau 50: max |p - p_law|/p_law = {ka5['static_err']:.2e} (line 1e-6): {'PASS' if RES['KA5']['ok'] else 'FAIL'}")
if MUTATE:
    stem = 'aek1_front_MUTATE'
    (HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\n')
    (HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1))
    sys.exit(0)

# ---------------------------------------------------------------- production runs
# frozen: b = 1 r_M, N and 2N, sigma 1 and 2. POST HOC A1 (AMENDMENTS.md): b = 3 r_M, and b = 1 with a held core x < 2.
TAU_END = 700.0
runs = {}
for lab, dx, b, sig, Xo, tau, xin in (('b1_dx0.05', 0.05, 1.0, 1.0, 300.0, TAU_END, 0.0),
                                       ('b1_dx0.025', 0.025, 1.0, 1.0, 300.0, TAU_END, 0.0),
                                       ('b1_sigma2_dx0.05', 0.05, 1.0, 2.0, 300.0, TAU_END / 2, 0.0),
                                       ('A1_b3_dx0.05', 0.05, 3.0, 1.0, 300.0, TAU_END, 0.0),
                                       ('A1_b3_dx0.025', 0.025, 3.0, 1.0, 300.0, TAU_END, 0.0),
                                       ('A1_core2_dx0.05', 0.05, 1.0, 1.0, 300.0, TAU_END, 2.0),
                                       ('A1_core2_dx0.025', 0.025, 1.0, 1.0, 300.0, TAU_END, 2.0)):
    t1 = time.time()
    r = run(dx, Xo, b, sig, tau, x_in=xin)
    runs[lab] = r
    ts = ' '.join(f"{X}:{(r['t_stand'][X] * sig if r['t_stand'][X] else float('nan')):.1f}" for X in r['t_stand'])
    tf = r['t_fold'] * sig if r['t_fold'] is not None else None
    out(f"[{lab}] steps {r['nsteps']} dt {r['dt']:.2e}; fold (|p| > design) at sigma tau = {tf}; energy drift to stop "
        f"{r['drift']:.2e} of E_ex0 {r['Eex0']:.3f}; max |p| {r['pmax']:.3f} (design {r['pdesign']:.3f}; {time.time() - t1:.0f} s)")
    out(f"   T1(x) = sigma t_stand (first p >= 0.9 p_law): {ts}")
    fo = []
    tt = np.array(r['hist']['tau']) * sig
    for X in r['E0_in']:
        E0 = r['E0_in'][X]
        ee = np.array(r['hist']['E_ex_in'][X])
        fo.append(f"{X}: E0 {E0:.3f} f_out(sigma tau 100/300/700) "
                  + '/'.join((f"{1 - np.interp(T, tt, ee) / E0:.2f}" if T <= tt[-1] else 'na') for T in (100, 300, 700)))
    out('   ' + '; '.join(fo))
    RES[lab] = dict(t_fold_sigma1=tf, drift=r['drift'], Eex0=r['Eex0'], pmax=r['pmax'],
                    t_stand_sigma1={X: (r['t_stand'][X] * sig if r['t_stand'][X] else None) for X in r['t_stand']},
                    E0_in=r['E0_in'], p_law=r['p_law'], p_final=r['p_final'], tau_sigma1=list(tt),
                    E_ex_in={X: r['hist']['E_ex_in'][X] for X in r['E0_in']},
                    p_over_law={X: r['hist']['p_over_law'][X] for X in r['E0_in']})

# convergence and scaling checks
a, bq, c2 = runs['b1_dx0.05']['t_stand'], runs['b1_dx0.025']['t_stand'], runs['b1_sigma2_dx0.05']['t_stand']
conv = {X: (abs(a[X] - bq[X]) / bq[X] if a[X] and bq[X] else None) for X in a}
for pa, pb in (('A1_b3_dx0.05', 'A1_b3_dx0.025'), ('A1_core2_dx0.05', 'A1_core2_dx0.025')):
    ra, rb = runs[pa]['t_stand'], runs[pb]['t_stand']
    cc = {X: (abs(ra[X] - rb[X]) / rb[X] if ra[X] and rb[X] else None) for X in ra}
    RES[f'convergence_{pa}'] = cc
    out(f'convergence {pa} vs {pb}: ' + ' '.join(f"{X}:{(vv if vv is not None else float('nan')):.3f}" for X, vv in cc.items()))
scal = {X: (abs(2 * c2[X] - a[X]) / a[X] if a[X] and c2[X] else None) for X in a}
RES['convergence_rel'] = conv
RES['scaling_rel'] = scal
okc = all(vv is not None and vv < 0.2 for vv in conv.values() if vv is not None)
out('convergence N vs 2N (rel change of T1): ' + ' '.join(f"{X}:{(vv if vv is not None else float('nan')):.3f}" for X, vv in conv.items())
    + f" (line 0.2): {'PASS' if okc else 'FAIL'}")
out('scaling sigma 2 vs 1 (rel): ' + ' '.join(f"{X}:{(vv if vv is not None else float('nan')):.3f}" for X, vv in scal.items()))
RES['convergence_ok'] = bool(okc)
RES['runtime_s'] = time.time() - T0
out(f"runtime {RES['runtime_s']:.0f} s")
(HERE / 'aek1_front.out').write_text('\n'.join(LOG) + '\n')
(HERE / 'aek1_front.json').write_text(json.dumps(RES, indent=1))
