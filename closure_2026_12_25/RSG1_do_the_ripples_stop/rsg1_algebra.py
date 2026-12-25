#!/usr/bin/env python3
"""RSG1, claims A and B by computer algebra (FROZEN_CRITERIA.md b7c5b4f205). python3 -B rsg1_algebra.py -> rsg1_algebra.out
A: the exact action of a clock and a push in flat space-time, tilt kept; the equations of large ripples come out of it, and what is left out is of second order in the tilt.
B: the kept quantities and the quantity that can only rise, for smooth ripples and cell by cell on a grid.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
import sympy as sp
LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
t, z, e, Lam, rho = sp.symbols("t z e Lambda rho", positive=True); T, y = sp.Function("T")(t, z), sp.Function("y")(t, z); F = sp.Function("F"); d = sp.diff
# --- A1: theta of the slices t = const of a clock whose readings are T(t, z) in flat space-time, exactly
V = d(T, z); g = sp.Matrix([[-d(T, t) ** 2, -d(T, t) * V], [-d(T, t) * V, 1 - V ** 2]]); gi = sp.simplify(g.inv()); sq = d(T, t); N = sq / sp.sqrt(1 - V ** 2); assert sp.simplify(N ** 2 * gi[0, 0] + 1) == 0; n = [sp.simplify(-N * gi[0, j]) for j in (0, 1)]
th = sp.simplify((d(sq * n[0], t) + d(sq * n[1], z)) / sq); ok("A1 theta", sp.simplify(th - d(V / sp.sqrt(1 - V ** 2), z)) == 0, "theta = d/dz sinh(tilt), tanh(tilt) = dT/dz: no speed of the slices stands in it, however large the ripple")
ok("A1 clock's rate", sp.simplify(N ** 2 * gi[0, 0] + 1) == 0 and sp.simplify(-g.det() - sq ** 2) == 0, "N = (dT/dt)/sqrt(1 - tilt^2); volume N sqrt(h) = dT/dt")
# --- A2: the exact action (slope along the slice = y'/sqrt(1 - V^2)), its two equations with F a cubic-and-log test function, against section 2 when tilts are small
Fq = lambda s: s ** 2 / 2 + s ** 3 / 7 + sp.exp(s) / 3; s = sp.Symbol("s"); P = lambda q: d(Fq(s), s).subs(s, q)
def var(L, f):                                                                 # Euler-Lagrange with second z-derivatives
    q = sp.Symbol("q"); h = sp.Function("h")(t, z); D = d(L.subs(f, f + q * h).doit(), q).subs(q, 0).doit(); D = sp.expand(D); out = 0
    for (a, b) in ((0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2)):
        co = D.coeff(d(h, *([t] * a + [z] * b)) if a + b else h); D = sp.expand(D - co * (d(h, *([t] * a + [z] * b)) if a + b else h)); w = co
        for _ in range(a): w = -d(w, t)
        for _ in range(b): w = -d(w, z)
        out += w
    assert sp.simplify(D) == 0; return out
def exact(tilt): return d(T, t) * (Fq(d(y, z) / sp.sqrt(1 - tilt * V ** 2)) - rho * y / sp.sqrt(1 - tilt * V ** 2) - Lam * d(V / sp.sqrt(1 - tilt * V ** 2), z) ** 2)
small = exact(0); N_, sl, tt = d(T, t), d(y, z), d(T, z, 2)
Ey, ET = var(small, y), var(small, T)
ok("A2 push", sp.simplify(Ey + d(N_ * P(sl), z) + rho * N_) == 0, "from y: d/dz(N P) + rho N = 0")
flux = N_ * P(sl) * d(y, t) + 2 * Lam * N_ ** 2 * d(tt, z)
ok("A2 clock", sp.simplify(sp.expand(N_ * ET + d(flux, z) - d(y, t) * (d(N_ * P(sl), z) + rho * N_))) == 0, "from T: d/dz( N P dy/dt + 2 Lambda N^2 dtheta/dz ) = 0, once y's equation holds; Lambda = lam/(16 pi G); nothing small in N or the slope")
a = sp.Symbol("a"); first = sp.series(exact(a), a, 0, 2).removeO(); ok("A2 left out", sp.simplify(first.subs(a, 0) - small) == 0 and sp.simplify(sp.expand(first.coeff(a, 1).doit() - (N_ * ((P(sl) * sl - rho * y) * tt.func(T, z) ** 2 / 2 - Lam * tt * d(tt.func(T, z) ** 3, z))).doit())) == 0, "the tilt enters the action only through its square; leading extra terms (P s - rho y) V^2/2 and Lambda theta d/dz(V^3)")
# --- B1: plane ripple in a stretch without its own charge: N P_z(s) = Q. smooth form
x, Th = sp.Function("s")(t, z), sp.Function("theta")(t, z); Q = sp.Symbol("Q", positive=True); p = sp.Function("p"); NN = Q / p(x); xt = -(2 * Lam / Q) * d(NN ** 2 * d(Th, z), z); tht = d(NN, z, 2); put = lambda q: q.subs({d(x, t): xt, d(Th, t): tht})
Fint = sp.Function("Fz"); en = put(p(x) * d(x, t) - 2 * Lam * Th * d(Th, t)); ok("B1 energy", sp.simplify(sp.expand((en + d(2 * Lam * NN * Th, z, 2)).doit())) == 0, "d/dt (F - Lambda theta^2) = -d^2/dz^2 (2 Lambda N theta): its sum stays")
J = put(d(Th * x, t)); want = -d(NN, z) * d(x, z) + (2 * Lam / Q) * NN ** 2 * d(Th, z) ** 2; edge = d(x * d(NN, z) - (2 * Lam / Q) * Th * NN ** 2 * d(Th, z), z)
ok("B1 rises", sp.simplify(sp.expand((J - want - edge).doit())) == 0, "d/dt (theta s) = -N' s' + (2 Lambda/Q) N^2 theta'^2 + d/dz(...); -N' s' = N p'(s)/p(s) s'^2 >= 0")
# --- B2: the same on a ring of cells, N^2 on a face = N_i N_(i+1); 5 cells, all symbols
n = 5; X, H, Ns = sp.symbols("x0:%d" % n), sp.symbols("H0:%d" % n), sp.symbols("N0:%d" % n, positive=True); h, c = sp.symbols("h c", positive=True); f = [Ns[i] * Ns[(i + 1) % n] * (H[(i + 1) % n] - H[i]) / h for i in range(n)]
Xt = [-c * (f[i] - f[i - 1]) / h for i in range(n)]; Ht = [(Ns[(i + 1) % n] - 2 * Ns[i] + Ns[i - 1]) / h ** 2 for i in range(n)]
ok("B2 sums", sp.expand(sum(Xt)) == 0 and sp.expand(sum(Ht)) == 0, "sum of slopes and sum of theta stay")
ok("B2 energy", sp.simplify(sum(sp.expand(Xt[i] / (c * Ns[i])) - H[i] * Ht[i] for i in range(n))) == 0, "sum of F - theta^2/2 (scaled units, c = 1/Q, dF = P ds = Q ds/N) stays exactly")
ok("B2 rises", sp.expand(sum(Ht[i] * X[i] + H[i] * Xt[i] for i in range(n)) - sum(-(Ns[(i + 1) % n] - Ns[i]) * (X[(i + 1) % n] - X[i]) / h ** 2 + c * Ns[i] * Ns[(i + 1) % n] * (H[(i + 1) % n] - H[i]) ** 2 / h ** 2 for i in range(n))) == 0, "d/dt sum(theta s) = sum over faces of -(dN)(ds) + c N N (dtheta)^2, each part >= 0 when N falls with s")
say("\nWhy a start with a positive value I = sum (theta - mean)(s - mean) cannot last on a grid (by hand): 0 <= s_i <= S = sum s, which stays; so F is bounded, so by the energy theta is, so I is.\n  N >= Nm = Q/P(S), -dN/ds >= c1 > 0 on [0, S]; so dI/dt >= c1 sum(ds)^2/h^2 + (Nm^2/Q) sum(dtheta)^2/h^2 >= 2 sqrt(c1 Nm^2/Q) l1 I, l1 = (2/h)^2 sin^2(pi/n).\n  I then passes its bound in a finite time: the solution must have ended before. Checked against the runs in rsg1_plane.py.")
say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: RSG1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "rsg1_algebra.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
