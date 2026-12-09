#!/usr/bin/env python3
"""R6CONV part B: measured crossing speeds at the third caustic.

A faithful copy of fable52_push/FLD1_fold_reach/fld1_shells.py:run (same equation, reflection,
integrator, constants via col1_lib, same KD1 cosmology), with two additions:
  (1) R_3(t) = f3(z) * R_fold(t), f3 from XJ1 (0.535 today, 0.51 at z 2.2, 0.47 at z 4.4);
  (2) it records, for every shell, its first inward crossing of R_3: time, speed, mass element.

Known-answer test: with N=1200, canonical, log M_b 10.45, zi 10 the stored FLD1 run is
R_fold_end 139.25 kpc, R_ta_end 261.44 kpc (runs/hubble_canonical_M10.45_zi10_N1200.json).
This script must reproduce those two numbers.

Adopts nothing. kappa = 1/2 FITTED. No network.
"""
import json
import math
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
FLD1 = os.path.join(ROOT, 'fable52_push', 'FLD1_fold_reach')
sys.path.insert(0, os.path.join(ROOT, 'fable52_push', 'COL1_clock_collapse'))
import col1_lib as L

KD1 = json.load(open(os.path.join(ROOT, 'closure_2026_11_06', 'KD1_unpinned_kq_dust', 'kd1.json')))
RX = [3.0, 10.0, 30.0, 100.0]
RS = 0.3
EPS = 1.0
C_KMS = 299792.458


def f3_of_z(z):
    z = min(max(z, 0.0), 4.4)
    if z <= 2.2:
        return 0.535 + (0.510 - 0.535) * z / 2.2
    return 0.510 + (0.470 - 0.510) * (z - 2.2) / 2.2


def run(footing, lM, zi=10.0, N=1200, out_dt_gyr=0.02, ramp_gyr=1.0, FW=1.2, ECORR=True):
    """fld1_shells.run, mode hubble, law on, mu = 0, grid scaled, plus R3 crossing records."""
    s = KD1['footings'][footing]['setting']
    cos = L.Cosmo(s['h'], s['omega_d'], s['omega_b'])
    a0 = L.a0_of(footing)
    Mb = 10 ** lM
    nb0 = cos.nbar0
    XM = (Mb / ((4 * math.pi / 3) * nb0)) ** (1 / 3)
    X = np.logspace(math.log10(0.03 * XM), math.log10(15 * XM), N)
    MX = (4 * math.pi / 3) * nb0 * X ** 3
    dM = np.diff(np.concatenate([[0.0], MX]))
    ai = 1 / (1 + zi)
    ti = cos.t_of_a(ai)
    tend = cos.t_of_a(1.0)
    r = X / (1 + zi)
    v = cos.H_of_a(1 / (1 + zi)) * r
    U = lambda y: a0 * y / (a0 - np.abs(y))

    def nbar(t):
        return nb0 * cos.a_of_t(t) ** -3

    def mpi(t, r, idx=None):
        MXs = MX if idx is None else MX[idx]
        return MXs - (4 * math.pi / 3) * nbar(t) * r ** 3

    def acc(t, r, idx=None):
        MXs = MX if idx is None else MX[idx]
        M = Mb * float(L.smoothstep((t - ti) / (ramp_gyr / L.TU)))
        a = cos.a_of_t(t)
        g = (-L.G * M * r / (r * r + EPS * EPS) ** 1.5 - L.G * MXs / r ** 2
             + (-(4 * math.pi / 3) * L.G * cos.rhob0 * a ** -3 + cos.OL * cos.H0 ** 2) * r)
        y = np.clip(L.G * mpi(t, r, idx) / r ** 2, -0.999999 * a0, 0.999999 * a0)
        return g + U(y)

    def wall(t, r):
        m = np.maximum(MX - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)
        return np.maximum(np.sqrt(L.G * m / a0) * FW, RS)

    t = ti
    A = acc(t, r)
    first = {rx: None for rx in RX}
    crossed = np.zeros(N, bool)
    rmax = r.copy()
    TS = []
    next_out = ti
    nsteps = 0
    T0 = time.time()
    r3_seen = np.zeros(N, bool)
    r3_t = np.full(N, np.nan)
    r3_v = np.full(N, np.nan)
    r3_R = np.full(N, np.nan)
    r3_z = np.full(N, np.nan)
    rmax_shell = r.copy()
    z_now = zi
    while t < tend:
        dt = min(0.02 * np.min(r / np.maximum(np.abs(v), 1e-3)),
                 0.05 * np.min(np.sqrt(r / np.maximum(np.abs(A), 1e-12))),
                 1e-3, tend - t)
        r_old = r
        v_old = v
        vh = v + 0.5 * dt * A
        rn = r + dt * vh
        rw = wall(t + dt, rn)
        hit = rn < rw
        if hit.any():
            rn[hit] = 2 * rw[hit] - rn[hit]
            vh[hit] = np.abs(vh[hit])
        t += dt
        r = rn
        A = acc(t, r)
        v = vh + 0.5 * dt * A
        if hit.any() and ECORR:
            idx = np.where(hit)[0]
            ro, rn_ = r_old[idx], r[idx]
            mid = 0.5 * (ro + rn_)
            dV = -(rn_ - ro) * (acc(t, ro, idx) + 4 * acc(t, mid, idx) + acc(t, rn_, idx)) / 6
            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))
        nsteps += 1
        rmax = np.maximum(rmax, r)
        rmax_shell = np.maximum(rmax_shell, r)
        inv = np.where(np.diff(r) <= 0)[0]
        if len(inv):
            crossed[inv] = True
            crossed[inv + 1] = True
            for rx in RX:
                if first[rx] is None:
                    ok = inv[(r[inv] > rx) & (r[inv + 1] > rx)]
                    if len(ok):
                        first[rx] = {'t_since_start_gyr': (t - ti) * L.TU,
                                     'z': (1 / cos.a_of_t(t) - 1), 'r_kpc': float(r[ok[0]])}
        # --- added: R3(t) = f3(z) * R_fold(t) ---
        if crossed.any():
            z_now = 1 / cos.a_of_t(t) - 1
            R_fold = float(r[crossed].max())
            R3 = f3_of_z(z_now) * R_fold
            if R3 > 0:
                newly = (~r3_seen) & (r < R3) & (v < 0)
                if newly.any():
                    r3_seen[newly] = True
                    r3_t[newly] = (t - ti) * L.TU
                    r3_v[newly] = np.abs(v[newly])
                    r3_R[newly] = R3
                    r3_z[newly] = z_now
        if t >= next_out or t >= tend:
            rf = float(r[crossed].max()) if crossed.any() else 0.0
            fall = v <= 0
            rta = float(r[fall].max()) if fall.any() else 0.0
            TS.append([(t - ti) * L.TU, 1 / cos.a_of_t(t) - 1, rf, rta, float(crossed.mean())])
            next_out += out_dt_gyr / L.TU

    ok = r3_seen
    wt = dM[ok]
    e_kin = float(np.sum(0.5 * wt * r3_v[ok] ** 2))
    v_rms = float(math.sqrt(np.sum(wt * r3_v[ok] ** 2) / np.sum(wt))) if ok.any() else float('nan')
    v_mean = float(np.sum(wt * r3_v[ok]) / np.sum(wt)) if ok.any() else float('nan')
    # kinetic energy per unit mass, mass-weighted
    halfv2 = float(np.sum(wt * 0.5 * r3_v[ok] ** 2) / np.sum(wt)) if ok.any() else float('nan')
    R3_end = f3_of_z(0.0) * TS[-1][2]
    M_inside = float(np.sum(dM[r < R3_end]))
    return {
        'footing': footing, 'logMb': lM, 'zi': zi, 'N': N,
        'R_fold_end_kpc': TS[-1][2], 'R_ta_end_kpc': TS[-1][3],
        'R3_end_kpc': R3_end,
        'steps': nsteps, 'wall_s': time.time() - T0,
        'n_shells_crossed_R3': int(ok.sum()),
        'M_pass_Msun': float(np.sum(wt)),
        'M_inside_R3_Msun': M_inside,
        'M_inside_R3_over_Mb': M_inside / Mb,
        'v_cross_mean_kms': v_mean, 'v_cross_rms_kms': v_rms,
        'v_cross_max_kms': float(np.max(r3_v[ok])) if ok.any() else float('nan'),
        'half_v2_mean_km2s2': halfv2,
        'half_v2_over_c2': halfv2 / C_KMS ** 2,
        'E_kin_pass_erg': e_kin,          # in Msun (km/s)^2
        'E_kin_pass_over_Mb_c2': e_kin / (Mb * C_KMS ** 2),
        'z_at_cross_median': float(np.median(r3_z[ok])) if ok.any() else float('nan'),
        'series_end': TS[-1],
    }


def job(args):
    return run(*args)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        # single-cell CLI: python3 r6conv_shells.py <footing> <logMb> <N> <outfile>
        foot, lM, N, outp = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        r = run(foot, lM, 10.0, N)
        json.dump(r, open(os.path.join(HERE, outp), 'w'), indent=1)
        print(json.dumps(r, indent=1))
        sys.exit(0)
    jobs = [
        ('canonical', 10.45, 10.0, 200),   # known-answer cell vs the stored N=1200/N=2400 runs
        ('canonical', 8.0, 10.0, 200),
        ('canonical', 11.5, 10.0, 200),
        ('alt', 8.0, 10.0, 200),
        ('alt', 10.45, 10.0, 200),
        ('alt', 11.5, 10.0, 200),
    ]
    with Pool(7) as p:
        rows = p.map(job, jobs)
    out = {'note': ('fld1_shells integrator copied; adds the first inward crossing of '
                    'R3(t)=f3(z) R_fold(t). E_kin_pass in Msun (km/s)^2.'),
           'rows': rows}
    json.dump(out, open(os.path.join(HERE, 'r6conv_shells.json'), 'w'), indent=1)
    for r in rows:
        print(f"{r['footing']:>9} M{r['logMb']:>5} N{r['N']:>5}: R_fold {r['R_fold_end_kpc']:.2f} "
              f"R_ta {r['R_ta_end_kpc']:.2f} R3 {r['R3_end_kpc']:.2f} kpc | shells {r['n_shells_crossed_R3']:4d} "
              f"M_pass {r['M_pass_Msun']:.3e} | v_cross mean {r['v_cross_mean_kms']:.1f} rms {r['v_cross_rms_kms']:.1f} "
              f"max {r['v_cross_max_kms']:.1f} km/s | 0.5v2/c2 {r['half_v2_over_c2']:.3e} | {r['wall_s']:.0f}s")
