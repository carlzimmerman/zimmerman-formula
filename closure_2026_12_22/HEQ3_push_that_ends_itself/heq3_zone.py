#!/usr/bin/env python3
"""HEQ3 Q1: is a resting zone of the self-ending push healthy? Lowest eigenvalue of the second change of J round a round halo on the law, smooth cost K = b u^2/(u^2 + e^2), u = -xi.
Units a0 = 1, r in sqrt(G M/a0).    python3 -B heq3_zone.py -> heq3_zone.out.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (none enters)."""
import os
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, spsolve

OUT, BAD, RC, SOFT = [], 0, 5.88, .3


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


def ck(ok, s):
    global BAD
    BAD += not ok
    P(("PASS " if ok else "FAIL ") + s)


def pE(E):
    return E * E / (1 + E) - E + np.log1p(E)


def D(r):
    """flux of the halo's charge: the law inside RC, no charge beyond"""
    q = np.minimum(r, RC)
    gb = q / (q * q + SOFT ** 2) ** 1.5
    g = (gb + np.sqrt(gb * gb + 4 * gb)) / 2
    return g / (1 + g) * (q / np.maximum(r, 1e-12)) ** 2


def E0(b):
    return brentq(lambda E: pE(E) - b, 1e-9, 50)


def Rend(b):
    y = E0(b)
    return brentq(lambda r: D(r) - y / (1 + y), RC * .2, 1e4)


def grid(R, w, n):
    """fine round the end; w = width of the end layer"""
    x = np.linspace(-1, 1, 4 * n + 1)
    core = R + min(60 * w, .8 * R) * np.sinh(5 * x) / np.sinh(5)
    a = np.linspace(0, core[0], n + 1)[:-1]
    b = core[-1] + (3 * R - core[-1]) * np.linspace(0, 1, n + 1)[1:] ** 1.5
    return np.concatenate([a, core, b])


def K1(u, b, e):
    return 2 * b * u * e * e / (u * u + e * e) ** 2


def K2(u, b, e):
    return 2 * b * e * e * (e * e - 3 * u * u) / (u * u + e * e) ** 3


class Zone:
    def __init__(s, b, e, n, sick=0.):
        s.b, s.e, s.sick, s.R = b, e, sick, Rend(b)
        s.r = grid(s.R, e / E0(b), n)
        s.h = np.diff(s.r)
        s.rm = (s.r[1:] + s.r[:-1]) / 2
        s.v = np.zeros(len(s.r))
        s.v[1:] += s.rm ** 2 * s.h / 2
        s.v[:-1] += s.rm ** 2 * s.h / 2
        F = s.rm ** 2 * D(s.rm)
        s.q = np.zeros(len(s.r))
        s.q[0], s.q[1:-1] = F[0], np.diff(F)
        y = np.minimum(D(s.rm), .999999)
        y = y / (1 - y)
        y[s.rm > s.R] = 0
        s.u = np.append(np.cumsum((y * s.h)[::-1])[::-1], 0.)

    def rest(s, u):
        """first change of J: zero at rest"""
        y = np.diff(u) / s.h
        f = y / (1 + np.abs(y)) * s.rm ** 2
        g = np.append(0, f) - np.append(f, 0) + s.v * K1(u, s.b, s.e) - s.q
        g[-1] = 0
        return g

    def second(s, u, l=0):
        y = np.abs(np.diff(u) / s.h)
        a = s.rm ** 2 / (1 + y) ** 2 / s.h
        t = s.h / (1 + y) * l * (l + 1) / 2
        d = s.v * K2(u, s.b, s.e) - s.sick * s.v * (s.r < s.R)
        d = d + np.append(0, a + t) + np.append(a + t, 0)
        return diags([-a, d, -a], [-1, 0, 1], format="csc")

    def solve(s):
        u = s.u
        for s.it in range(500):
            M = s.second(u)[:-1, :-1]
            du = np.append(spsolve(M, -s.rest(u)[:-1]), 0.)
            m = np.abs(du).max()
            u = u + du * min(1., 2 * s.e / m if s.it < 300 else 1.)
            if m < 1e-11:
                break
        s.u, s.res = u, float(np.abs(s.rest(u)).max())
        return s

    def low(s, l):
        k = slice(0, -1) if l == 0 else slice(1, -1)
        M = s.second(s.u, l)[k, k]
        w = diags(1 / np.sqrt(s.v[k]))
        S = w @ M @ w
        return float(eigsh((S + S.T) / 2, k=1, sigma=-1., which="LM", return_eigenvectors=False)[0])

    def end(s, u):
        """radius where the profile has fallen to u"""
        return float(np.interp(-u, -s.u, s.r))


P("HEQ3 Q1. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED")
P(f"halo on the law to {RC}, ordinary matter softened at {SOFT}; eigenvalues of the second change of J per volume, in units of a0 / r_M^2")
word = "HEALTHY"
for b in (2e-4, 7.834e-4, 3e-3, 1e-2):
    P(f"cost b {b:g}: the push ends at {E0(b):.4f} a0, radius {Rend(b):.2f} = {Rend(b) / RC:.2f} rims")
    rows = []
    for e in (.04, .01, .0025, .000625, .00015625):
        z = Zone(b, e, 3000).solve()
        L = [z.low(l) for l in (0, 1, 2)]
        neg = float((z.v * np.minimum(K2(z.u, b, e), 0)).sum())
        rows.append(L)
        P(f"  e {e:.2e}: u = e at r {z.end(e):7.3f}; lowest eigenvalue l = 0, 1, 2: {L[0]:.5f} {L[1]:.5f} {L[2]:.5f}; bad-sign cost in the layer {neg:.1f}; steps {z.it}, rest {z.res:.1e}")
    z2 = Zone(b, .00015625, 6000).solve()
    L2 = [z2.low(l) for l in (0, 1, 2)]
    ck(max(abs(x / y - 1) for x, y in zip(L2, rows[4])) < .02, f"twice the points at e 1.56e-4: {L2[0]:.5f} {L2[1]:.5f} {L2[2]:.5f}")
    y = -np.diff(z.u) / z.h
    j = int(np.argmin(np.abs((z.u[1:] + z.u[:-1]) / 2 - 20 * z.e)))
    t = D(z.rm[j]) / (1 - D(z.rm[j]))
    ck(abs(y[j] / t - 1) < .01 and abs(z.end(z.e) / z.R - 1) < .01, f"push just inside the end {y[j]:.5f} against {t:.5f}, end radius {z.end(z.e):.3f} against {z.R:.3f}")
    a = np.array(rows)
    if a.min() < 0:
        word = "SICK"
    elif word == "HEALTHY" and (a[-3:].max(0) / a[-3:].min(0)).max() > 1.25:
        word = "CANNOT TELL"
z = Zone(7.834e-4, .0025, 600).solve()
z.sick = .3
s = z.low(0)
ck(s < 0, f"planted sick case (the cost bends down by 0.3 across the whole zone) reads SICK: {s:.4f}")
P(f"WORD Q1: {word}; checks failed: {BAD or 'none'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "heq3_zone.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(BAD > 0)
