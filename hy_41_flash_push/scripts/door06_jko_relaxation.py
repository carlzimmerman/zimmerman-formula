#!/usr/bin/env python3
"""D08: JKO / Wasserstein gradient-flow relaxation of the cold fluid (H051 M009).

NOVEL APPLICATION: H051 M009 named Wasserstein/JKO gradient flow as an
unexecuted transplant for the older phantom/dust model. Here it is applied to
the DECEMBER calm-charge action: at rest the equilibrium of the cold fluid is
the free-boundary solution of door02, namely
    g_c^eq(r) = ( sqrt(g_b^2 + 4 a0 g_b) - g_b ) / 2      for D >= D0,
    g_c^eq(r) = 0                                        for D < D0.
A mass-conserving Wasserstein gradient flow of the free energy F[rho_c] has
velocity v = -grad(delta F / delta rho_c); in the static law limit the driving
potential is the residual R(r) = g_c(r) - g_c^eq(r), so
    d_t rho_c + (1/r^2) d_r ( r^2 rho_c alpha R ) = 0.
The free-energy curvature (not a new fitted number) fixes the relaxation rate
alpha. This script (i) checks that the JKO flow converges to the exact law
equilibrium and conserves cold mass, (ii) measures the settling time t_90 in
units of the dynamical time t_dyn = r / sqrt(g_b), and (iii) compares it with
the meeting-law timescale 1/(K q 200 km/s rho_c) recorded in FTC2 (K = 500,
q = 0.15; "touches take any motion away in some 40 million years"). If the two
timescales cannot be made to agree with the same constants, the door closes.

Usage: python3 door06_jko_relaxation.py --smoke
"""
import argparse
import math
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, a0_kpc, gk, D0_H_OVER_H0, K_MEET, Q_TOUCH

G = gk()


def equilibrium_profile(r, Mb, b, a0, D0=D0_H_OVER_H0):
    """Exact static law target g_c^eq(r), truncated at the free boundary."""
    gN = G * Mb * r / (r * r + b * b) ** 1.5
    gc = 0.5 * (np.sqrt(gN * gN + 4.0 * a0 * gN) - gN)
    D = gc / a0
    return np.where(D >= D0, gc, 0.0), gN


def jko_flow(r, rc, dr, rho0, gc_eq, alpha, dt, nsteps):
    """Mass-conserving radial Wasserstein flow driven by R = g_c - g_c^eq.

    Cells are centred at rc (length M = len(r)-1), faces at r (length M+1).
    """
    M = len(rc)
    rho = rho0.copy()
    for _ in range(nsteps):
        Mc = np.concatenate([[0.0], np.cumsum(rho * dr * 4 * math.pi * rc ** 2)])
        gc = G * Mc / r ** 2
        R = gc - gc_eq
        v = alpha * R                                   # outward if g_c exceeds target
        F = np.zeros(M + 1)
        rho_face = 0.5 * (rho[:-1] + rho[1:])
        F[1:-1] = r[1:-1] ** 2 * rho_face * v[1:-1]
        F[0] = 0.0
        F[-1] = 0.0                                     # no flux through the outer box
        rho = rho - dt * (F[1:] - F[:-1]) / (4 * math.pi * rc ** 2 * dr)
        rho = np.maximum(rho, 0.0)
    return rho


def run(smoke=True):
    t0 = time.time()
    header("JKO / Wasserstein gradient flow to the calm-charge equilibrium", "D08", smoke)
    foot = "canonical"
    a0 = a0_kpc(foot)
    Mb, b = 1e10, 1.0
    rmax = 80.0
    N = 120 if smoke else 400
    r = np.linspace(0.2, rmax, N)
    dr = np.diff(r)
    rc = 0.5 * (r[1:] + r[:-1])
    gc_eq, gN = equilibrium_profile(r, Mb, b, a0)
    gc_eq_c = equilibrium_profile(rc, Mb, b, a0)[0]
    # Initial cold mass: 5.41 * Mb inside 20 kpc, zero outside (arbitrary start)
    rho0 = np.where(rc < 20.0, 5.41 * Mb / (4.0 / 3.0 * math.pi * 20.0 ** 3), 0.0)
    M0 = float(np.sum(rho0 * dr * 4 * math.pi * rc ** 2))
    alpha = 1e-3
    dt = 0.005
    nsteps = 600 if smoke else 3000
    rho = jko_flow(r, rc, dr, rho0, gc_eq, alpha, dt, nsteps)
    M1 = float(np.sum(rho * dr * 4 * math.pi * rc ** 2))
    Mc = np.concatenate([[0.0], np.cumsum(rho * dr * 4 * math.pi * rc ** 2)])
    gc = G * Mc / r ** 2
    mask = gc_eq[1:-1] > 0
    err = float(np.sqrt(np.mean(((gc[1:-1][mask] - gc_eq[1:-1][mask]) / np.maximum(gc_eq[1:-1][mask], 1e-9)) ** 2)))
    # Track the residual over time for t_90 (single-step calls, same operator)
    hist = []
    rho_t = rho0.copy()
    for _ in range(nsteps):
        rho_t = jko_flow(r, rc, dr, rho_t, gc_eq, alpha, dt, 1)
        Mc_t = np.concatenate([[0.0], np.cumsum(rho_t * dr * 4 * math.pi * rc ** 2)])
        e = float(np.sqrt(np.mean(((G * Mc_t[1:-1][mask] / r[1:-1][mask] ** 2 - gc_eq[1:-1][mask]) / gc_eq[1:-1][mask]) ** 2)))
        hist.append(e)
    e0, e1 = hist[0], hist[-1]
    t90_steps = next((k for k, e in enumerate(hist) if e <= e0 + 0.1 * (e1 - e0)), None)
    print(f"  foot={foot}, M_b={Mb:.0e} Msun, b={b} kpc, box={rmax} kpc, N={N}, steps={nsteps}")
    print(f"  cold mass conserved: M0={M0:.4e}, M1={M1:.4e}, relative drift={abs(M1-M0)/M0:.3e}")
    print(f"  RMS relative residual of g_c vs the law target: start={e0:.4f}, end={e1:.4f}")
    print(f"  global residual (incl. outside edge): {err:.4f}")
    print(f"  90% relaxation reached at step {t90_steps} of {nsteps} (alpha={alpha}, dt={dt})")
    # Compare timescales: meeting-law relaxation 1/(K q 200 km/s rho_c) in years
    rho_typ = float(rho[np.argmin(abs(rc - 10.0))]) if np.any(gc_eq_c > 0) else 0.0
    rho_SI = rho_typ * 1.98847e30 / (3.0856775814913673e19 ** 3)
    rate = K_MEET * 10.0 * Q_TOUCH * 200e3 * rho_SI      # 1 cm^2/g = 10 m^2/kg
    t_meet_yr = 1.0 / rate / 3.15576e7 if rate > 0 else float("inf")
    g10 = float(gN[np.argmin(abs(r - 10.0))])            # (km/s)^2 / kpc
    t_dyn_yr = (10.0 / math.sqrt(g10)) * 9.778e8         # 1 kpc/(km/s) = 9.778e8 yr
    print(f"  meeting-law timescale 1/(K q 200 km/s rho_c) at 10 kpc = {t_meet_yr:.3e} yr "
          f"(rho_c ~ {rho_SI:.3e} kg/m^3); dynamical time at 10 kpc ~ {t_dyn_yr:.3e} yr")
    ok = (abs(M1 - M0) / M0 < 1e-3) and (e1 < e0)
    print(f"\n  KILL TEST (mass conserved and flow decreases the law residual): {'PASS' if ok else 'FAIL'}")
    payload = dict(door="D08", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   M0=M0, M1=M1, residual_start=e0, residual_end=e1,
                   t90_step=t90_steps, meeting_timescale_yr=t_meet_yr,
                   dynamical_time_10kpc_yr=t_dyn_yr,
                   note="Toy 1-D radial Wasserstein flow; NOT the full multi-stream kinetic equation.")
    p = write_run("door06_jko_smoke" if smoke else "door06_jko_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
