#!/usr/bin/env python3
"""DRV1 addendum A5 regressions: independent numerical checks of what DRV1/Solve2.lean states.

 R1  Z1: along the isotropic null g_N = -c x the QUMOND field over the distance, f(t)/t = c nu(c t/a0), grows like
     t^(-1/2) as t -> 0 (no Lipschitz gradient, hence no C^2 potential)                      (slope -1/2 to 1e-3)
 R2  Z2: zero-mass source rho = b(x - d) - b(x + d) (b the radial bump (1 - r^2)^3): |x| u(x) -> 0 like 1/|x|;
     the single bump (nonzero mass) gives |x| u -> -G M                                          (rel. 1e-10)
 R3  Z3/Z4: for the radial W(y) = w(|y|) y/|y|, w(r) = r/(1 + r^2)^2 (W = grad phi, phi = -1/(2(1 + r^2)),
     |W| = O(r^-3)), Phi_W(x) from its defining integral equals phi(|x|) at |x| = 0.3, 0.7, 2   (abs. 1e-8)
    python3 drv1_a5_regress.py   (writes drv1_a5_regress.out)
"""
import os, sys
import mpmath as mp

mp.mp.dps = 30
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

a0, c = mp.mpf('0.37'), mp.mpf('2.3')
nu = lambda y: mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
ts = [mp.mpf(10) ** (-k) for k in (6, 8)]
ratios = [c * nu(c * t / a0) for t in ts]
slope = mp.log(ratios[1] / ratios[0]) / mp.log(ts[1] / ts[0])
check("R1 f(t)/t ~ t^slope", abs(slope + mp.mpf('0.5')) < mp.mpf('1e-3'),
      f"slope {mp.nstr(slope, 8)}, f(t)/t at t = 1e-8: {mp.nstr(ratios[1], 6)}")

G = mp.mpf('0.7')
rho = lambda r: (1 - r ** 2) ** 3 if r < 1 else mp.mpf(0)
Mb = mp.quad(lambda s: 4 * mp.pi * s ** 2 * rho(s), [0, 1])
def ub(r):
    inner = mp.quad(lambda s: 4 * mp.pi * s ** 2 * rho(s), [0, min(r, 1)])
    outer = mp.quad(lambda s: 4 * mp.pi * s * rho(s), [r, 1]) if r < 1 else mp.mpf(0)
    return -G * (inner / r + outer)
d = mp.mpf(2)
vals = []
for R in [mp.mpf(10), mp.mpf(100), mp.mpf(1000)]:
    x = [R * mp.mpf('0.6'), mp.mpf(0), R * mp.mpf('0.8')]
    r1 = mp.sqrt((x[0]) ** 2 + x[1] ** 2 + (x[2] - d) ** 2); r2 = mp.sqrt(x[0] ** 2 + x[1] ** 2 + (x[2] + d) ** 2)
    vals.append(R * (ub(r1) - ub(r2)))
P("R2 |x| u(x), zero mass, |x| = 10, 100, 1000: " + ", ".join(mp.nstr(v, 8) for v in vals))
check("R2 zero monopole: |x| u -> 0 like 1/|x|", abs(vals[2] * 1000 - vals[1] * 100) / abs(vals[2] * 1000) < mp.mpf('1e-3')
      and abs(vals[2]) < mp.mpf('1e-2'), "|x|^2 u converges, |x| u -> 0")
single = mp.mpf(1000) * ub(mp.mpf(1000))
check("R2 nonzero monopole: |x| u -> -G M", abs(single + G * Mb) / (G * Mb) < mp.mpf('1e-10'), f"{mp.nstr(single, 10)}")

w = lambda s: s / (1 + s ** 2) ** 2
phi = lambda r: -1 / (2 * (1 + r ** 2))
def PhiW(r):
    def inner_mu(s):
        f = lambda mu: (r * mu - s) / (r ** 2 + s ** 2 - 2 * r * s * mu) ** mp.mpf('1.5')
        return mp.quad(f, [-1, 1])
    integrand = lambda s: 2 * mp.pi * s ** 2 * w(s) * inner_mu(s)
    return mp.quad(integrand, [0, r, 2 * r + 1, mp.inf]) / (4 * mp.pi)
for r in [mp.mpf('0.3'), mp.mpf('0.7'), mp.mpf(2)]:
    v = PhiW(r)
    check(f"R3 Phi_W at |x| = {mp.nstr(r, 3)}", abs(v - phi(r)) < mp.mpf('1e-8'),
          f"{mp.nstr(v, 12)} vs phi {mp.nstr(phi(r), 12)}")

P(f"A5 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a5_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
