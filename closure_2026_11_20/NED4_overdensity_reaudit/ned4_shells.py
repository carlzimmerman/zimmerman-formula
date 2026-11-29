#!/usr/bin/env python3
"""NED4 shell runs (FROZEN_CRITERIA.md section 1).

n2_level: GCR1's self-gravitating collapse (loop as copied in NED3 from gcr1_lib.py::collapse) on the refinement ladder
          L0 / L1 / L2. No snapshot stops: the only fixed stop is the end time; snapshots are read by interpolating the
          drift of the step that crosses them, so taking a snapshot cannot change the step sequence.
          gcr1_seq=True runs level L0 with GCR1's own stop list (the copy must then equal GCR1's stored run).
n1_half:  FLD1's shell loop (as copied in NED3 from fld1_shells.py::run) with every factor of its step rule
          multiplied by fac (0.5 = half step).
The record's libraries are imported read-only. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import os
import sys
import json
import math
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "fable52_push" / "COL1_clock_collapse"))
sys.path.insert(0, str(REPO / "closure_2026_11_20" / "GCR1_gated_collapse_run"))
KD1 = json.load(open(REPO / "closure_2026_11_06" / "KD1_unpinned_kq_dust" / "kd1.json"))
ZS = (2.8, 2.5, 2.45, 2.29, 2.2, 0.3)
TWO_PI = 2 * math.pi
LEVELS = {0: (2000, 0.05, 1.0), 1: (4000, 0.025, 0.5), 2: (8000, 0.0125, 0.25)}


def n2_level(foot, lM, level, zi=10.0, zs=ZS, gcr1_seq=False):
    import gcr1_lib as GL
    G, PI, TU, eps = GL.G, GL.PI, GL.TU, GL.EPS
    N, eta, dt_max_myr = LEVELS[level]
    cos = GL.Cosmo(foot)
    Mb = 10 ** lM
    sc = (Mb / 1e11) ** (1 / 3)
    Xmin, Xmax = 180.0 * sc, 8000.0 * sc
    eps_s = eps
    X = np.geomspace(Xmin, Xmax, N)
    dl = math.log(Xmax / Xmin) / (N - 1)
    b = np.concatenate([[X[0] * math.exp(-dl / 2)], np.sqrt(X[1:] * X[:-1]), [X[-1] * math.exp(dl / 2)]])
    m = cos.rho_m0 * 4 * PI / 3 * (b[1:] ** 3 - b[:-1] ** 3)
    Mcore = cos.rho_m0 * 4 * PI / 3 * b[0] ** 3
    a_i = 1.0 / (1.0 + zi)
    t_i = cos.t_of_a(a_i)
    t_end = cos.t_of_a(1.0)
    r = a_i * X
    v = cos.H(a_i) * r
    eps2 = eps * eps
    H02 = cos.H0 ** 2

    def accel(t, r):
        a = cos.a_of_t(t)
        hom = cos.OL * H02 - cos.Or * H02 * a ** -4
        o = np.argsort(r, kind="stable")
        ms = m[o]
        cm = np.cumsum(ms) - 0.5 * ms
        Me = np.empty_like(r)
        Me[o] = cm
        return (-G * Mb * r / (r * r + eps2) ** 1.5 - G * (Mcore + Me) * r / np.maximum(r, eps_s) ** 3 + hom * r)

    if gcr1_seq:                       # GCR1's own stop list (snap_gyr 0.5, snap_z (6, 3, 2, 1, 0.5), the end)
        stops = sorted(set([t_i + k * 0.5 / TU for k in range(1, 200) if t_i + k * 0.5 / TU < t_end]
                           + [cos.t_of_a(1 / (1 + z)) for z in (6.0, 3.0, 2.0, 1.0, 0.5) if 1 / (1 + z) > a_i] + [t_end]))
    else:
        stops = [t_end]
    want = sorted([(cos.t_of_a(1 / (1 + z)), z) for z in zs if 1 / (1 + z) > a_i])
    iw = 0
    t = t_i
    acc = accel(t, r)
    turned = np.zeros(N, bool)
    norb = np.zeros(N)
    steps = 0
    istop = 0
    dtmax = dt_max_myr * 1e-3 / TU
    snaps = {}
    T0 = time.time()
    while t < t_end - 1e-12:
        reff = np.sqrt(r * r + eps2)
        dt = eta * min(np.min(reff / np.maximum(np.abs(v), 1e-12)), math.sqrt(np.min(reff / np.maximum(np.abs(acc), 1e-30))))
        dt = min(dt, dtmax, stops[istop] - t)
        v += 0.5 * dt * acc
        r_old, t_old, norb_old = r.copy(), t, norb.copy()
        r += dt * v
        neg = r < 0
        if neg.any():
            r[neg] = -r[neg]
            v[neg] = -v[neg]
        t += dt
        acc = accel(t, r)
        v += 0.5 * dt * acc
        turned |= v <= 0
        steps += 1
        norb += np.where(turned, np.sqrt(np.abs(acc) / np.maximum(r, 1e-6)) / TWO_PI * dt, 0.0)
        while iw < len(want) and t >= want[iw][0]:                       # snapshot by interpolation (no stop)
            fr = (want[iw][0] - t_old) / dt
            rs = np.abs(r_old + fr * (np.where(neg, -r, r) - r_old))      # the drift is linear; reflect at the centre
            fall = v <= 0
            snaps[want[iw][1]] = dict(r=rs, norb=norb_old + fr * (norb - norb_old),
                                      rta=float(rs[fall].max()) if fall.any() else 0.0)
            iw += 1
        if t >= stops[istop] - 1e-12:
            istop = min(istop + 1, len(stops) - 1)
    o = np.argsort(r)
    rg = np.geomspace(0.5, 5000.0, 141)
    prof = np.interp(rg, r[o], np.cumsum(m[o]) + Mcore, left=Mcore) + Mb
    inf = v <= 0
    return dict(snaps=snaps, m_b=(1 - cos.fd) * m, rho_b_mean0=(1 - cos.fd) * cos.rho_m0, profile_r=rg, profile_Mtot=prof,
                r_ta_now=float(r[inf].max()) if inf.any() else 0.0, steps=steps, wall_s=time.time() - T0)


def n1_half(foot, lM, zi=10.0, zs=ZS, N=2400, out_dt_gyr=0.02, ramp_gyr=1.0, FW=1.2, fac=0.5):
    import col1_lib as L
    RS, EPS = 0.3, 1.0
    s = KD1["footings"][foot]["setting"]
    cos = L.Cosmo(s["h"], s["omega_d"], s["omega_b"])
    a0 = L.a0_of(foot)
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

    def acc(t, r, idx=None):
        MXs = MX if idx is None else MX[idx]
        M = Mb * float(L.smoothstep((t - ti) / (ramp_gyr / L.TU)))
        a = cos.a_of_t(t)
        g = (-L.G * M * r / (r * r + EPS * EPS) ** 1.5 - L.G * MXs / r ** 2
             + (-(4 * math.pi / 3) * L.G * cos.rhob0 * a ** -3 + cos.OL * cos.H0 ** 2) * r)
        mp = MXs - (4 * math.pi / 3) * nbar(t) * r ** 3
        y = np.clip(L.G * mp / r ** 2, -0.999999 * a0, 0.999999 * a0)
        return g + U(y)

    def wall(t, r):
        m = np.maximum(MX - (4 * math.pi / 3) * nbar(t) * r ** 3, 0.0)
        return np.maximum(np.sqrt(L.G * m / a0) * FW, RS)

    t = ti
    A = acc(t, r)
    crossed = np.zeros(N, bool)
    TS = []
    next_out = ti
    nsteps = 0
    T0 = time.time()
    turned = np.zeros(N, bool)
    norb = np.zeros(N)
    tsn = sorted([(cos.t_of_a(1 / (1 + z)), z) for z in zs if z < zi])
    isn = 0
    snaps = {}
    while t < tend:
        dt = min(0.02 * fac * np.min(r / np.maximum(np.abs(v), 1e-3)),
                 0.05 * fac * np.min(np.sqrt(r / np.maximum(np.abs(A), 1e-12))), 1e-3 * fac, tend - t)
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
        if hit.any():
            idx = np.where(hit)[0]
            ro, rn_ = r_old[idx], r[idx]
            mid = 0.5 * (ro + rn_)
            dV = -(rn_ - ro) * (acc(t, ro, idx) + 4 * acc(t, mid, idx) + acc(t, rn_, idx)) / 6
            v[idx] = np.sqrt(np.maximum(v_old[idx] ** 2 - 2 * dV, 0.0))
        nsteps += 1
        inv = np.where(np.diff(r) <= 0)[0]
        if len(inv):
            crossed[inv] = True
            crossed[inv + 1] = True
        turned |= v <= 0
        norb += np.where(turned, np.sqrt(np.abs(A) / r) / TWO_PI * dt, 0.0)
        while isn < len(tsn) and t >= tsn[isn][0] - 1e-12:
            snaps[tsn[isn][1]] = dict(r=r.copy(), norb=norb.copy())
            isn += 1
        if t >= next_out or t >= tend:
            rf = float(r[crossed].max()) if crossed.any() else 0.0
            fall = v <= 0
            rta = float(r[fall].max()) if fall.any() else 0.0
            TS.append([(t - ti) * L.TU, (1 / cos.a_of_t(t) - 1), rf, rta, float(crossed.mean())])
            next_out += out_dt_gyr / L.TU
    fb = s["omega_b"] / s["omega_d"]
    return dict(snaps=snaps, m_b=fb * dM, rho_b_mean0=fb * nb0, series=np.array(TS), steps=nsteps, wall_s=time.time() - T0)


def job(args):
    kind, foot, lM, level = args
    if kind == "N1H":
        out = n1_half(foot, lM)
        name = f"N1H_{foot}_M{lM:g}"
    elif kind == "N2seq":
        out = n2_level(foot, lM, 0, gcr1_seq=True)
        name = f"N2seq_{foot}_M{lM:g}"
    else:
        out = n2_level(foot, lM, level)
        name = f"N2L{level}_{foot}_M{lM:g}"
    d = HERE / "shells"
    d.mkdir(exist_ok=True)
    flat = dict(m_b=out["m_b"], rho_b_mean0=out["rho_b_mean0"], steps=out["steps"], wall_s=out["wall_s"])
    for z, sn in out["snaps"].items():
        flat[f"r_{z:g}"] = sn["r"]
        flat[f"norb_{z:g}"] = sn["norb"]
        if "rta" in sn:
            flat[f"rta_{z:g}"] = sn["rta"]
    if kind == "N1H":
        flat["series"] = out["series"]
    else:
        flat["profile_r"], flat["profile_Mtot"], flat["r_ta_now"] = out["profile_r"], out["profile_Mtot"], out["r_ta_now"]
    np.savez_compressed(d / (name + ".npz"), **flat)
    return name, out["steps"], round(out["wall_s"], 1)


if __name__ == "__main__":
    from multiprocessing import Pool
    T0 = time.time()
    MASSES = (9.88, 10.0, 10.19, 10.45, 10.75, 10.9, 11.0)
    jobs = [("N2", f, lM, lv) for lv in (2, 1, 0) for f in ("canonical", "alt") for lM in MASSES]
    jobs += [("N2", "canonical", 10.5, lv) for lv in (2, 1, 0)] + [("N2seq", "canonical", 10.5, 0)]
    jobs += [("N1H", f, lM, 0) for f in ("canonical", "alt") for lM in MASSES]
    jobs.sort(key=lambda j: (-(j[3] == 2), j[0] != "N1H", -j[2]))       # the long ones first
    lines = [f"NED4 shell runs: {len(jobs)} jobs, 8 processes. kappa = 1/2 FITTED; not theory closed."]
    with Pool(8) as pool:
        for name, steps, w in pool.imap_unordered(job, jobs):
            lines.append(f"{name}: {steps} steps, {w} s")
            print(lines[-1], flush=True)
    lines.append(f"wall {time.time() - T0:.1f} s")
    print(lines[-1])
    open(HERE / "run_shells.txt", "w").write("\n".join(lines) + "\n")
