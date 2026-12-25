#!/usr/bin/env python3
"""LCC7: the frozen statements against numbers got by other routes, before any proof. python3 -B lcc7_known.py [MUTATE] -> lcc7_known.out / lcc7_known_MUTATE.out
MUTATE puts in the second worker's first, wrong equation (no N^2 before theta') and theta without the tilt. Shows the statements likely true; proves nothing.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled. Units: a0 = 1, 4 pi G = 1, so flux D = P; Lam2 = lam/(8 pi G), kept large here so that every term counts."""
import os, sys, math; sys.dont_write_bytecode = True
import numpy as np, sympy as sp
MUT = len(sys.argv) > 1; LG, bad = [], []; D0, EPS, L2 = .08 / 1.08, .003, .7; rng = np.random.default_rng(7)
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
flux = lambda x: np.maximum(D0, x / (1 + x)) + EPS * x
def slope(D):                                                                  # the push of a flux, by halving
    lo, hi = np.zeros_like(D), np.full_like(D, 1e4)
    for _ in range(70): m = (lo + hi) / 2; up = flux(m) < D; lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return np.where(D <= D0, 0, (lo + hi) / 2)
xs = np.linspace(0, 60, 600001); Fs = np.concatenate([[0], np.cumsum((flux(xs[1:]) + flux(xs[:-1])) / 2 * (xs[1] - xs[0]))]); F = lambda s: np.interp(s, xs, Fs)   # F = P s - W at the slope s
# --- S1a: LCC2's vol, lapse, Theta, len by matrices, on flat space-time told by a clock with no symmetry
X = sp.symbols("t x u z"); t, x, u, z = X; T = t * sp.Rational(9, 10) + sp.Rational(3, 10) * sp.sin(z + t / 2) + sp.Rational(1, 10) * t * sp.cos(2 * z); J = sp.eye(4); J[0, 0], J[0, 3] = sp.diff(T, t), sp.diff(T, z)
g = J.T * sp.diag(-1, 1, 1, 1) * J; gi = g.inv(); at = {t: .7, x: 0, u: 0, z: .4}; num = lambda e: float(sp.N(e.subs(at))); lapse = 1 / sp.sqrt(-gi[0, 0]); vol = sp.sqrt(-g.det())
Gam = lambda c, a, b: sum(gi[c, d] * (sp.diff(g[d, b], X[a]) + sp.diff(g[d, a], X[b]) - sp.diff(g[a, b], X[d])) for d in range(4)) / 2
n = [-lapse * gi[a, 0] for a in range(4)]; Th = sum(sp.diff(n[a], X[a]) for a in range(4)) + sum(Gam(a, a, b) * n[b] for a in range(4) for b in range(4)); V = sp.diff(T, z); want = sp.diff(V / sp.sqrt(1 - (0 if MUT else 1) * V ** 2), z)
ok("S1a theta", abs(num(Th) / num(want) - 1) < 1e-10, "div n by Christoffel symbols %.10f, d/dz of tilt/sqrt(1 - tilt^2) %.10f" % (num(Th), num(want)))
p = (.3, -.2, .5); ln = math.sqrt(sum(num(g[i + 1, j + 1]) * p[i] * p[j] for i in range(3) for j in range(3))); ok("S1a volume, length", abs(num(vol) / num(sp.diff(T, t)) - 1) < 1e-12 and abs(ln - math.sqrt(.13 + (1 - num(V) ** 2) * .25)) < 1e-12, "sqrt(-g) = dT/dt; |P|^2 = P0^2 + P1^2 + (1 - tilt^2) P2^2")
# --- S2: the action itself, changed by a small change of the clock's reading, against the current of the equation. Fields that keep the push's rule and the even flux but NOT the clock's equation
n1, n2 = 480, 480; tt = (np.arange(n1) + .5) / n1 * 2 - 1; zz = (np.arange(n2) + .5) / n2 * 2 * np.pi; ht, hz = tt[1] - tt[0], zz[1] - zz[0]; A, B = np.meshgrid(tt, zz, indexing="ij")
Dt = lambda f: np.gradient(f, ht, axis=0, edge_order=2)
def Dz(f): return np.real(np.fft.ifft(1j * np.fft.fftfreq(n2, 1 / n2) * np.fft.fft(f, axis=1), axis=1))
TT = A + .15 * np.sin(B + .4 * A) + .05 * A ** 2 * np.cos(2 * B); N = 1 + .06 * np.cos(B + .4 * A) + .1 * A * np.cos(2 * B); th = Dz(Dz(TT)); Q = .5 + .05 * A; P = Q / N; s = slope(P)
ym = s - s.mean(1, keepdims=True); k = np.fft.fftfreq(n2, 1 / n2); k[0] = 1; y = np.real(np.fft.ifft(np.fft.fft(ym, axis=1) / (1j * k), axis=1)); mt = s.mean(1, keepdims=True); y0t = Dt(np.repeat(mt, n2, 1)) * B + Dt(y)       # y = mean slope * z + y; its rate
phi = np.where(abs(A) < .8, np.cos(np.pi * A / 1.6) ** 6, 0) * np.where((B > 1) & (B < 5), np.sin(np.pi * (B - 1) / 4) ** 6, 0); xi = N * phi
def S(e): NN = N + e * Dt(xi); return np.sum(NN * (F(s) - L2 / 2 * (th + e * Dz(Dz(xi))) ** 2)) * ht * hz
got = (S(1e-3) - S(-1e-3)) / 2e-3; cur = np.sum(Dz(phi) * (Q * y0t + L2 * (1 if MUT else N ** 2) * Dz(th))) * ht * hz; ok("S2 clock", abs(got / cur - 1) < 2e-3, "slope of the action %.6f, the equation's current against the same change %.6f" % (got, cur))
# --- S3, S5: random even-flux ripples at one instant, slopes across the threshold too
m = 512; z1 = np.arange(m) / m * 2 * np.pi; dz = lambda f: np.real(np.fft.ifft(1j * np.fft.fftfreq(m, 1 / m) * np.fft.fft(f))); I = lambda f: f.mean() * 2 * np.pi; worst, low, top = 0, 1e9, 0
for _ in range(400):
    r = lambda a: sum(a * rng.normal() / k * np.cos(k * z1 + rng.uniform(0, 7)) for k in range(1, 5)); N1 = np.exp(r(.4)); Q1 = rng.uniform(1.05, 1.5) * D0 * N1.max(); P1 = Q1 / N1; s1 = slope(P1); t1 = r(1.)
    if s1.max() > 50 or P1.max() > .97: continue
    st, tht = -L2 / Q1 * dz((1 if MUT else N1 ** 2) * dz(t1)), dz(dz(N1)); rate = I(tht * s1) + I(t1 * st); bow, sh = I(dz(dz(N1)) * s1), L2 * I(N1 / P1 * dz(t1) ** 2); worst = max(worst, abs(rate - bow - sh) / (abs(bow) + sh)); low = min(low, bow, sh)
    li = I((t1 - t1.mean()) * (s1 - s1.mean())); C = 4 * s1.mean() ** 2 * (2 * np.pi) ** 3 * flux(s1.max()) ** 2 / (L2 * Q1); top = max(top, li ** 2 / (C * sh))
ok("S3 rises", worst < 1e-6 and low >= 0, "rate of theta s against its two sources, worst %.0e; smallest source %.1e" % (worst, low)); ok("S5 constant", top < 1, "(quantity)^2/(reach times shear) at most %.3f, must stay under 1" % top)
# --- S7: cells with the rule on record, run to the end; and two cells with a rule that makes them exact
def run(n, amp, tmax):
    h = 2 * np.pi / n; i = np.arange(n); x = .3 * (1 + amp * np.cos(i * h)); t2 = amp * .3 * np.cos(i * h) * .5; Q = flux(np.array(.3)); T = 0; cl = lambda: np.sum((t2 - t2.mean()) * (x - x.mean())); c0 = cl(); bound = 4 * x.sum() ** 2 * n * h ** 2 * flux(x.sum()) ** 2 / (L2 * Q * c0); up = True; last = c0
    def f(x, t2): N = Q / flux(x); g = N * np.roll(N, -1) * (np.roll(t2, -1) - t2); return -L2 / Q * (g - np.roll(g, 1)) / h ** 2, (np.roll(N, -1) - 2 * N + np.roll(N, 1)) / h ** 2
    while x.min() > 1e-3 and T < tmax:
        dtt = min(2e-3, .1 * x.min() / max(1e-9, -f(x, t2)[0].min())); a = f(x, t2); b = f(x + dtt / 2 * a[0], t2 + dtt / 2 * a[1]); c = f(x + dtt / 2 * b[0], t2 + dtt / 2 * b[1]); d = f(x + dtt * c[0], t2 + dtt * c[1]); x = x + dtt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0]); t2 = t2 + dtt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1]); T += dtt; up &= cl() >= last - 1e-12; last = cl()
    return T, bound, up
R = [(n, a) + run(n, a, 50) for n in (4, 6, 8) for a in (.1, .3)]; ok("S7d cells end in time", all(T < min(b, 50) and u for _, _, T, b, u in R), "; ".join("%d cells, %g: end %.2f, allowed %.0f" % (n, a, T, b) for n, a, T, b, _ in R))
r = sp.symbols("r", positive=True); K, Qs, h, w = sp.symbols("K Q h w", positive=True); q = lambda a: a + sp.sqrt(1 + a ** 2); sg = 4 * Qs * sp.sqrt(K) / h ** 2; U = sp.exp(sg * r) / 9; v = U / sp.sqrt(K); N0, N1 = Qs / q(U), Qs / q(-U); vals = {K: .3, Qs: 1.7, h: .9, r: .11}
e1 = sp.diff(U, r) - K / Qs * 4 * N0 * N1 * v / h ** 2; e2 = sp.diff(v, r) - 2 * (N1 - N0) / h ** 2; ok("two cells, exact", abs(float(e1.subs(vals))) + abs(float(e2.subs(vals))) < 1e-12, "slopes m + u, m - u with u = e^(sigma t), rule p = a + sqrt(1 + a^2), a = x - m: an exact ripple of cells that grows; with -sigma it dies out")
say("\n%d of %d as wanted" % (7 - len(bad), 7)); say("Termination line: LCC7; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lcc7_known%s.out" % ("_MUTATE" if MUT else "")), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
