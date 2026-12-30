#!/usr/bin/env python3
"""s01_kernel_sparc.py -- three interpolation kernels, the hyperbolic identity, and SPARC.

Door D3 / audit finding F-A (see 01_WHERE_WE_WENT_WRONG.md and 02_OPEN_DOORS.md).

Reads only the repository's SPARC tables. Writes nothing.
Run from anywhere:  python3 deepseek_41_flash_1214_push/scripts/s01_kernel_sparc.py

The three kernels, as functions of y = g_bar / a0, returning nu = g_obs / g_bar:

  K-LINE   (the "a0-line" / older summaries):
              g_obs^2 - g_bar^2 = a0 g_bar             -> nu = sqrt(1 + 1/y)
  K-SIMPLE (the calm-charge / AQUAL law of the 24-30 Dec runs):
              g_bar = g_obs^2/(a0 + g_obs)             -> nu = (1 + sqrt(1 + 4/y))/2
  K-RAR    (McGaugh-Lelli-Schombert empirical RAR, the published curve):
              g_bar = g_obs/(1 - exp(-sqrt(g_obs/a0))) -> nu = 1/(1 - exp(-sqrt(y)))

The exact identity checked here for K-LINE:
    g_obs = (a0/2) sinh u,   g_bar = (a0/2) (cosh u - 1),   u >= 0
makes K-LINE the 1+1-dimensional special-relativistic mass shell of a particle
whose rest energy is a0/2, with g_obs as momentum and g_bar as kinetic energy.
"""
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
ACC = 3.0856776e13  # (km/s)^2/kpc per m/s^2
A0 = {"canonical": 9.3603e-11 * ACC, "alt": 1.1312e-10 * ACC}  # record values, (km/s)^2/kpc


def nu_line(y):
    return np.sqrt(1.0 + 1.0 / y)


def nu_simple(y):
    return (1.0 + np.sqrt(1.0 + 4.0 / y)) / 2.0


def nu_mcgaugh(y):
    return 1.0 / (1.0 - np.exp(-np.sqrt(y)))


def load_sparc():
    """CLO1's cut, letter for letter (closure_2026_12_28/CLO1.../clo1.py, discs())."""
    tab = os.path.join(ROOT, "real_research", "data", "SPARC_Lelli2016c.mrt")
    dat = os.path.join(ROOT, "real_research", "data", "sparc_data")
    with open(tab) as fh:
        master = fh.read().splitlines()
    q = {}
    for l in master:
        t = l.split()
        if len(t) >= 18 and os.path.exists(os.path.join(dat, t[0] + "_rotmod.dat")):
            q[t[0]] = (float(t[5]), int(t[17]))  # inclination, quality flag
    blocks = []
    for k, (inc, qf) in q.items():
        if inc < 30 or qf > 2:
            continue
        d = np.loadtxt(os.path.join(dat, k + "_rotmod.dat"), comments="#", ndmin=2)
        R, V, e, g, s, b = d[:, :6].T
        a = (abs(g) * g + 0.5 * abs(s) * s + 0.7 * abs(b) * b) / R  # Vgas, 0.5 Vdisk, 0.7 Vbulge
        m = (V > 0) & (e / np.maximum(V, 1e-9) < 0.1) & (a > 0)
        blocks.append(np.c_[a[m], V[m], e[m], R[m]])
    return len(blocks), np.vstack(blocks)


def main():
    print("s01_kernel_sparc: three kernels for the a0 scale")
    print("record values: a0 canonical = 9.3603e-11 m/s^2, alt = 1.1312e-10 m/s^2")
    print("alt/canonical = %.4f" % (1.1312e-10 / 9.3603e-11))
    print()
    print("K-LINE exact parametrisation  g_obs=(a0/2)sinh u, g_bar=(a0/2)(cosh u-1):")
    worst = 0.0
    for u in (0.05, 0.3, 1.0, 2.0, 5.0):
        x = (math.cosh(u) - 1.0) / 2.0  # g_bar / a0
        y = math.sinh(u) / 2.0  # g_obs / a0
        resid = y * y - x * x - x
        worst = max(worst, abs(resid))
        print("   u=%5.2f   g_bar/a0=%.6f   g_obs/a0=%.6f   g_obs^2-g_bar^2-a0*g_bar (a0^2 units) = %+.2e"
              % (u, x, y, resid))
    print("   max |residual| = %.2e  -> identity exact" % worst)
    print()
    print("Kernel shapes (nu = g_obs/g_bar) at selected y=g_bar/a0:")
    print("   %8s %11s %11s %11s %13s %13s" % ("y", "K-LINE", "K-SIMPLE", "K-RAR", "simple/line-1", "rar/simple-1"))
    for y in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0):
        a, b, c = nu_line(y), nu_simple(y), nu_mcgaugh(y)
        print("   %8.2f %11.5f %11.5f %11.5f %+13.4f %+13.4f" % (y, a, b, c, b / a - 1.0, c / b - 1.0))
    print()

    ngal, X = load_sparc()
    print("SPARC (CLO1 cut: inc>=30, quality 1-2, errV/V<10%%; a=Vgas^2+0.5Vdisk^2+0.7Vbulge^2 over R):")
    print("   %d galaxies, %d points" % (ngal, len(X)))
    a, V, e, R = X.T
    print("   %9s %8s %12s %10s %14s %12s" % ("footing", "kernel", "mean dex", "rms dex", "chi2", "n"))
    for foot in ("canonical", "alt"):
        y = a / A0[foot]
        for name, f in (("K-LINE", nu_line), ("K-SIMPLE", nu_simple), ("K-RAR", nu_mcgaugh)):
            pred = f(y) * a
            Vp = np.sqrt(pred * R)
            r = np.log10(V * V / (pred * R))
            chi2 = float(np.sum(((V - Vp) / e) ** 2))
            print("   %9s %8s %+12.4f %10.4f %14.1f %12d" % (foot, name, r.mean(), r.std(), chi2, len(X)))
        r = np.log10(V * V / (a * R))
        print("   %9s %8s %+12.4f %10.4f" % (foot, "NEWTON", r.mean(), r.std()))
    print()
    print("Reading:")
    print(" * K-SIMPLE and K-RAR agree to 0.0-4.3% across y=0.01-100.")
    print(" * K-LINE is 4.6-15% BELOW K-SIMPLE/K-RAR near the knee (y=0.03-3);")
    print("   it is a different interpolation and is disfavoured on SPARC here.")
    print(" * The calm-charge action of 24-30 Dec gives K-SIMPLE, not K-LINE; the")
    print("   record's own kernel audit (QW8_KERNEL_ATTR, 12 Dec) says the same.")


if __name__ == "__main__":
    main()
