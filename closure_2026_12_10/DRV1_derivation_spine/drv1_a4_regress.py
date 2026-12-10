#!/usr/bin/env python3
"""DRV1 addendum A4 regressions: independent numerical checks of what DRV1/Split.lean states.

 R1  Q1: Phi0'(r) (mpmath derivative) = nu(GM/(a0 r^2)) GM/r^2 at r = 0.1, 1, 10, 100      (rel. 1e-20)
 R2  Q1: Phi0(r) - sqrt(a0 G M) log r at r = 1e30 equals the stated limit                     (abs. 1e-20)
 R3  Q2: |V(g) - V(h)| <= (1 + 2 sqrt(a0/|g|)) |g - h| on 20000 random pairs                   (max ratio <= 1)
 R4  Q3: kernel remainder |K(x-y) - K(x) - L_x y| |x|^4 / |y|^2 <= 603 on 20000 random pairs   (report the max)
 R5  Q4: two point masses with centre of mass 0: |W| |x|^3 stays bounded and |x|^4 |g_N - g_pm| converges
     along r = 10 ... 1e4 (point masses are an illustration outside Q3's continuity hypothesis)
    python3 drv1_a4_regress.py   (writes drv1_a4_regress.out)
"""
import os, sys, random
import mpmath as mp

mp.mp.dps = 40
out = []; ok_all = True
def P(s=""):
    print(s, flush=True); out.append(s)
def check(tag, ok, detail):
    global ok_all
    ok_all &= ok
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")

G, M, a0 = mp.mpf('1.3'), mp.mpf('2.1'), mp.mpf('0.37')
A, B = (G * M) ** 2 / 4, a0 * G * M
nu = lambda y: mp.mpf(1) / 2 + mp.sqrt(mp.mpf(1) / 4 + 1 / y)
Phi0 = lambda r: -mp.sqrt(A) / r - mp.sqrt(A + B * r ** 2) / r + mp.sqrt(B) * mp.asinh(r * mp.sqrt(B / A))
for r in [mp.mpf('0.1'), mp.mpf(1), mp.mpf(10), mp.mpf(100)]:
    d = mp.diff(Phi0, r); t = nu(G * M / (a0 * r ** 2)) * G * M / r ** 2
    check(f"R1 Phi0' at r = {mp.nstr(r, 3)}", abs(d - t) / t < mp.mpf('1e-20'), f"rel {mp.nstr(abs(d - t) / t, 3)}")
r = mp.mpf('1e30'); L = -mp.sqrt(B) + mp.sqrt(B) * mp.log(2 * mp.sqrt(B / A))
e = abs(Phi0(r) - mp.sqrt(B) * mp.log(r) - L)
check("R2 log-growth limit", e < mp.mpf('1e-20'), f"abs {mp.nstr(e, 3)}")

random.seed(20261210)
def vec(): return [mp.mpf(random.gauss(0, 1)) for _ in range(3)]
def nrm(v): return mp.sqrt(sum(c * c for c in v))
def add(u, v): return [a + b for a, b in zip(u, v)]
def sub(u, v): return [a - b for a, b in zip(u, v)]
def sc(c, v): return [c * a for a in v]
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def V(g):
    n = nrm(g)
    return [mp.mpf(0)] * 3 if n == 0 else sc(nu(n / a0), g)
worst = mp.mpf(0)
for _ in range(20000):
    g = sc(mp.mpf(10) ** random.uniform(-3, 3), vec()); h = sc(mp.mpf(10) ** random.uniform(-3, 3), vec())
    if random.random() < 0.3: h = add(g, sc(mp.mpf(10) ** random.uniform(-6, 0) * nrm(g), vec()))
    ratio = nrm(sub(V(g), V(h))) / ((1 + 2 * mp.sqrt(a0 / nrm(g))) * nrm(sub(g, h)))
    worst = max(worst, ratio)
check("R3 Lipschitz-type bound", worst <= 1, f"max ratio {mp.nstr(worst, 6)}")
K = lambda z: sc(1 / nrm(z) ** 3, z)
worst = mp.mpf(0)
for _ in range(20000):
    x = vec(); y = sc(random.uniform(0, 0.5) * nrm(x) / nrm(v := vec()), v)
    Lxy = sub(sc(3 * dot(x, y) / nrm(x) ** 5, x), sc(1 / nrm(x) ** 3, y))
    rem = sub(sub(K(sub(x, y)), K(x)), Lxy)
    worst = max(worst, nrm(rem) * nrm(x) ** 4 / nrm(y) ** 2)
check("R4 kernel remainder constant", worst <= 603, f"max {mp.nstr(worst, 6)} (Lean constant 603)")

m1, m2 = mp.mpf(1), mp.mpf('1.1'); Mt = m1 + m2
p1 = [mp.mpf('0.3'), mp.mpf('0.2'), mp.mpf('-0.1')]; p2 = sc(-m1 / m2, p1)   # centre of mass 0
gN = lambda x: add(sc(-G * m1, K(sub(x, p1))), sc(-G * m2, K(sub(x, p2))))
gpm = lambda x: sc(-G * Mt, K(x))
dirn = [mp.mpf(1), mp.mpf('0.4'), mp.mpf('0.7')]; dirn = sc(1 / nrm(dirn), dirn)
qs, ws = [], []
for r in [mp.mpf(10), mp.mpf(100), mp.mpf(1000), mp.mpf(10000)]:
    x = sc(r, dirn)
    qs.append(nrm(sub(gN(x), gpm(x))) * r ** 4)
    ws.append(nrm(sub(V(gN(x)), V(gpm(x)))) * r ** 3)
P("R5 r^4 |g_N - g_pm| : " + ", ".join(mp.nstr(q, 8) for q in qs))
P("R5 r^3 |W|          : " + ", ".join(mp.nstr(w, 8) for w in ws))
check("R5 quadrupole order and W = O(r^-3)", abs(qs[-1] - qs[-2]) / qs[-1] < mp.mpf('1e-3') and
      abs(ws[-1] - ws[-2]) / ws[-1] < mp.mpf('1e-2'), "both sequences converge")

P(f"A4 REGRESS VERDICT: {'ALL PASS' if ok_all else 'FAIL'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drv1_a4_regress.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok_all else 1)
