#!/usr/bin/env python3
"""OWH12: the second-order action with a push of its own for each kind of calm charge, P_i = D chi_i (FROZEN_CRITERIA.md 651ca0416e).
Gravity, clock and dust are EWG1's program, the free flux is STA1's (both imported, read only). New here: the push of a kind, for any direction of its flux.
c = 1: the potential carries the clock's rate, as in STA1; c = 0: sabotage (ii), as in RFM3.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "STA1_a_push_that_redshifts"))
import sympy as sp, mpmath as mp
import sta1_action as A; from sta1_action import E, Q
f, ep, t, z = E.f, E.ep, E.t, E.z
KIND = [dict(zip("p s J W nu e1 e2 e3".split(), sp.symbols(" ".join("k%d_%s" % (i, n) for n in "p s J W nu e1 e2 e3".split())))) for i in (0, 1)]
BASE = A.base(); STA1 = A.action(1)                                                                   # before the new names are added
for i in (0, 1):
    for n in ("u%d", "x%d"): E.NAMES.append(n % i); f[n % i] = sp.Function(n % i)(t, z)
E.ORDER += [s for k in KIND for s in k.values()]
BG, D0, EPS = .0752216184, E.D0, E.EPS


def bare():
    """gravity, clock and three kinds of dust, no push"""
    L = sp.expand(STA1.subs({E.p0: 0, E.K: 0, E.F0: 0, E.nu: 0})); L = L.replace(lambda x: x == f["u"], lambda x: sp.Integer(0)).doit(); return sp.expand(L.subs(E.s0, 0))


def kind(i, c=1, even=False):
    """the push of kind i, whose charge is dust i. even: no flux and no slope at rest"""
    al, k, u, x = f["al"], KIND[i], f["u%d" % i], f["x%d" % i]; pw = lambda p: 1 + p * ep * al + sp.Rational(p * (p - 1), 2) * ep ** 2 * al ** 2
    H = sp.Matrix([[f["a"], f["b"], 0], [f["b"], f["d"], 0], [0, 0, 0]]); h = sp.eye(3) + ep * H; hi = (sp.eye(3) - ep * H + ep ** 2 * H * H).applyfunc(sp.expand); X = sp.expand(h.det()) - 1; rt = E.cut(1 + X / 2 - X ** 2 / 8)
    e = [k["e1"], k["e2"], k["e3"]]; p, s = (0, 0) if even else (k["p"], k["s"]); P = [p * v for v in e]; D = [s * v for v in e]; P[2] += ep * sp.diff(x, z); D[2] += ep * sp.diff(u, z)
    dot = lambda a, b: E.cut(sum(hi[l, m] * a[l] * b[m] for l in range(3) for m in range(3)))
    if even: W = 0
    else:
        q = sp.expand(dot(P, P) - p ** 2 * (e[0] ** 2 + e[1] ** 2 + e[2] ** 2)); w = sp.expand(q / p ** 2); dp = E.cut(p * (w / 2 - w ** 2 / 8)); W = k["W"] + s * dp + k["J"] * dp ** 2 / 2
    push = E.cut(pw(1 - c) * rt * dot(P, D) - pw(1) * rt * W + pw(1 - c) * rt * k["nu"] * ep * u)
    xi = [f["%s%d" % (n, i)] for n in "XYZ"]; at = lambda g: ep * g + ep ** 2 * sp.diff(g, z) * xi[2]; n1 = at(al)
    y_ = at(u) + ep * s * sum(a * b for a, b in zip(e, xi)); dust = E.cut(-E.rho[i] * (1 + (1 - c) * n1) * y_)
    return sp.expand(push + dust).coeff(ep, 2)


def state(D, bag=1):
    """slope/a0, its derivative with D, energy over a0^2/(4 pi G), of W_B at own pull D"""
    t_ = 2 * mp.mpf(D) / D0 - 1
    if D > D0: e = E.inv(mp.mpf(D)); j = 1 / (1 / (1 + e) ** 2 + EPS); w = mp.quad(E.inv, [D0, D]) - bag * BG
    elif t_ > 0: e = -bag * BG * 12 * t_ * (1 - t_) / D0; j = -bag * BG * 24 * (1 - 2 * t_) / D0 ** 2; w = -bag * BG * t_ ** 2 * (3 - 2 * t_)
    else: e = j = w = mp.mpf(0)
    return e, j, w


def flux(E_): return E_ / (1 + mp.mpf(E_)) + EPS * E_


def patch(foot, D, rho, lam, dirs, wl, bag=1):
    """D: own pull of each kind over a0; rho in Msun/kpc^3 for the three dusts; dirs: unit vectors (z along the ripple)"""
    a = E.FOOT[foot] / E.C_ ** 2 * E.KPC; v = {E.G: 1, sp.pi: E.PI, E.lam: E.fr(lam), E.ca: 0, E.k: E.fr(2 * mp.pi / wl), **{r: E.fr(x * E.GM) for r, x in zip(E.rho, rho)}}
    for s in (E.s0, E.p0, E.K, E.F0, E.sn, E.cs, E.nu): v[s] = 0
    for i, k in enumerate(KIND):
        if i >= len(D): v.update({s: 0 for s in k.values()}); continue
        e, j, w = state(D[i], bag); v.update({k["p"]: E.fr(a * D[i] / (4 * mp.pi)), k["s"]: E.fr(a * e), k["J"]: E.fr(4 * mp.pi * j), k["W"]: E.fr(w * a * a / (4 * mp.pi)), k["nu"]: E.fr(rho[i] * E.GM), k["e1"]: E.fr(dirs[i][0]), k["e2"]: E.fr(dirs[i][1]), k["e3"]: E.fr(dirs[i][2])})
    if len(D) == 1 and dirs[0][1] == 0:                                                                 # the same patch for the free flux
        k = KIND[0]; J = v[k["J"]]; v.update({E.s0: v[k["s"]], E.p0: v[k["p"]], E.K: 1 / J if J else 0, E.F0: v[k["p"]] * v[k["s"]] - v[k["W"]], E.sn: v[k["e1"]], E.cs: v[k["e3"]], E.nu: v[k["nu"]]})
    return v


def slow(v, kinds):
    """matter's omega^2 in the slow limit: common gravity, a push of its own for each kind"""
    g = lambda s: mp.mpf(sp.Rational(v[s]).p) / sp.Rational(v[s]).q; r = [g(x) for x in E.rho]; n = [i for i in range(3) if r[i] > 0]; B = mp.matrix(len(n))
    for a, i in enumerate(n):
        for b in range(len(n)): B[a, b] = 4 * mp.pi * r[i]
        if i < kinds: k = KIND[i]; C2 = g(k["e3"]) ** 2; B[a, a] -= r[i] * (g(k["J"]) * C2 + g(k["s"]) / g(k["p"]) * (1 - C2))
    ev = mp.eig(B, left=False, right=False); return sorted([-mp.re(x) for x in ev], key=float)


def at_angle(deg): th = mp.radians(deg); return (mp.sin(th), mp.mpf(0), mp.cos(th))
