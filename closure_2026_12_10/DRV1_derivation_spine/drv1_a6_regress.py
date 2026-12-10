#!/usr/bin/env python3
"""DRV1 addendum A6 regressions: independent numerical checks of what DRV1/Assemble.lean states.

 R1  Y2: for a uniform ball of radius R the Newtonian field equals the uniform-ball monopole g_s (shell theorem) at
     r = 0.3 R, R, 3 R, so W' = 0 there                                                            (rel. 1e-25)
 R2  Y3: Phi_s'(r) = |V(g_s)| (numerical derivative of the quadrature) at r = 0.5 R, 2 R; and for r > R,
     Phi_s(r) - Phi0(r) is the same constant at r = 1.5 R, 4 R, 20 R (Phi0 from A4)                  (1e-20)
 R3  Y1/C1: |V(g_s(r))| -> 0 like sqrt(r) at the centre (continuous, gradient not Lipschitz)           (slope 1/2)
    python3 drv1_a6_regress.py   (writes drv1_a6_regress.out)
"""
import os, sys
import mpmath as mp

mp.mp.dps = 40
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

G, M, R, a0 = mp.mpf('1.3'), mp.mpf('2.1'), mp.mpf('0.8'), mp.mpf('0.37')
rho0 = M / (4 * mp.pi * R ** 3 / 3)
gN = lambda r: G * mp.quad(lambda s: 4 * mp.pi * s ** 2 * (rho0 if s < R else 0), [0, min(r, R)]) / r ** 2
gs = lambda r: G * M * r / max(R, r) ** 3
for r in [R * mp.mpf('0.3'), R, 3 * R]:
    e = abs(gN(r) - gs(r)) / gs(r)
    check(f"R1 g_N = g_s at r/R = {mp.nstr(r / R, 2)}", e < mp.mpf('1e-25'), f"rel {mp.nstr(e, 3)}")
nu = lambda y: mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
fs = lambda r: nu(gs(r) / a0) * gs(r) if r > 0 else mp.mpf(0)
PhiS = lambda r: mp.quad(fs, [0, min(r, R), r] if r > R else [0, r])
for r in [R / 2, 2 * R]:
    d = mp.diff(PhiS, r)
    check(f"R2 Phi_s' = |V(g_s)| at r/R = {mp.nstr(r / R, 2)}", abs(d - fs(r)) < mp.mpf('1e-20'), f"{mp.nstr(d, 12)}")
A, B = (G * M) ** 2 / 4, a0 * G * M
Phi0 = lambda r: -mp.sqrt(A) / r - mp.sqrt(A + B * r ** 2) / r + mp.sqrt(B) * mp.asinh(r * mp.sqrt(B / A))
cs = [PhiS(r) - Phi0(r) for r in [mp.mpf('1.5') * R, 4 * R, 20 * R]]
check("R2 Phi_s - Phi0 constant outside R", max(abs(c - cs[0]) for c in cs) < mp.mpf('1e-20'),
      ", ".join(mp.nstr(c, 15) for c in cs))
ts = [mp.mpf(10) ** -10, mp.mpf(10) ** -12]
slope = mp.log(fs(ts[1]) / fs(ts[0])) / mp.log(ts[1] / ts[0])
check("R3 |V(g_s)| ~ r^slope at the centre", abs(slope - mp.mpf('0.5')) < mp.mpf('1e-3'), f"slope {mp.nstr(slope, 8)}")

P(f"A6 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a6_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
