#!/usr/bin/env python3
"""WBM8, by the checker: the outside tests the rebuild asked for, made on the FIRST program (WBM2 and WBM3). No real pair's motion is read; no vote.
 1. Thermal orbits (alpha = 1) have no preferred direction at any place, so mean cos 2 psi must be 0, whatever the law of sizes.
 2. Middle scaled speed and mean cos 2 psi of its orbits against a third program's (written here), at three separations and four alphas.
 3. Newton skies with thermal orbits and no hidden stars, far and near: the rebuild reads 0.997 / 0.995 far, WBJ1's rules quote 0.979 / 0.979.
  python3 -B wbm8_first_program.py     -> wbm8_first_program.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(HERE, "..", "..")); sys.path.insert(0, os.path.join(R, "closure_2026_12_23", "WBM3_orbit_sizes_from_positions"))
import wbm3  # noqa: E402
X, V, LAW = wbm3.install(); rng = np.random.default_rng(88)


def third(al, s, lo=1., hi=60., n=2500000):
    """own Kepler orbits at projected separation s: e^alpha, sizes a^-1.6 between lo and hi"""
    e = rng.random(n) ** (1 / (al + 1)); M = rng.random(n) * 2 * np.pi; E = np.where(e > .8, np.pi, M)
    for _ in range(80): E = E - np.clip((E - e * np.sin(E) - M) / np.maximum(1 - e * np.cos(E), 1e-9), -1, 1)
    q = np.sqrt(1 - e * e); w, c = rng.random(n) * 2 * np.pi, rng.random(n) * 2 - 1; p = lambda x: np.stack([x[0] * np.cos(w) - x[1] * np.sin(w), (x[0] * np.sin(w) + x[1] * np.cos(w)) * c])
    r = p((np.cos(E) - e, q * np.sin(E))); u = np.hypot(*r); v = p((-np.sin(E), q * np.cos(E))) / (1 - e * np.cos(E)) * np.sqrt(u); W = np.where((s / u > lo) & (s / u < hi), u ** .6, 0)
    sp = np.hypot(*v); c2 = 2 * ((r * v).sum(0) / u / sp) ** 2 - 1; i = np.argsort(sp); C = np.cumsum(W[i]); return sp[i][np.searchsorted(C, C[-1] / 2)], (W * c2).sum() / W.sum()


def first(P, al, s, size=None, n=600000):
    S = np.full(n, float(s)); o = X.draw_sized(P, S, np.full(n, al), rng, 1.0, size) if size else X.draw(P, S, np.full(n, al), rng, 1.0)
    sp = np.hypot(P["vx"][o], P["vy"][o]); return np.median(sp), (2 * ((P["vx"][o] * np.cos(P["phi"][o]) + P["vy"][o] * np.sin(P["phi"][o])) / sp) ** 2 - 1).mean()


Z = X.setup(os.path.join(R, "_external_data", "wbm_shared"), ("U", "R")); P = X.GL["pool"]
print("1. thermal orbits, mean cos 2 psi (must be 0; error 0.001): " + "; ".join(f"{s} thousand au, sizes {z or 'a^-1.6'} {first(P, 1.0, s, z)[1]:+.4f}" for s in (3, 8, 20) for z in (None, "measured")))
print("2. middle speed and mean cos 2 psi, first program | third program (errors 0.0006 and 0.001 | 0.0005 and 0.0007)")
for s in (3, 8, 20):
    for al in (.5, 1., 1.5, 2.):
        a, b = first(P, al, s), third(al, s); print(f"   {s:2d} thousand au, alpha {al}: {a[0]:.4f} {a[1]:+.4f} | {b[0]:.4f} {b[1]:+.4f}   speeds differ by {100 * (a[0] / b[0] - 1):+.2f} per cent", flush=True)
print("3. Newton, thermal, no hidden stars, sizes a^-1.6 (gamma, 4 random steps each)")
for s, nm in (("R", "far"), ("U", "near")):
    g = [X.gammas(o["gN"], o["vt"], 4) for o in (X.made(s, 70000 + k, 1.0, "N", 0.0) for k in range(24))]
    for f in X.FOOTS: x = np.array([q[f][0] for q in g]); print(f"   {nm} {f}: {x.mean():.4f} +- {x.std(ddof=1) / len(x) ** .5:.4f}", flush=True)
