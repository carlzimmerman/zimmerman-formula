#!/usr/bin/env python3
"""Review of P2F: own derivations and numbers. numpy, sympy, scipy only.
P2F_REVIEW_MUTATE=1 gives the volume element the wrong scaling power; the removal of V must then fail."""
import math, os, sys
import numpy as np, sympy as sp
from scipy.integrate import quad, solve_ivp
MUT = os.environ.get("P2F_REVIEW_MUTATE") == "1"; bad = []; nk = 0
def check(n, ok, d=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {n}" + (f"  ({d})" if d else ""))
    if not ok: bad.append(n)
def K(v, f):
    global nk; nk += 1; return math.sqrt(8*math.pi*f/v)
F = {"canonical": 1.0, "alt": 0.685}; Om, OL = 0.315, 0.685

print("1. Leftovers from scaling: g_mn -> s g_mn, so sqrt(g) -> s^2 and y^2 -> y^2/s; d/ds of the action gives the trace")
s, y, V, C, r = sp.symbols("s y V C r", positive=True)
w = y**2 - 2*y + 2*sp.log(1+y); pw = sp.Rational(3, 2) if MUT else 2
def T(e): return sp.simplify(2*sp.diff(s**pw*(-e.subs(y, y/sp.sqrt(s))), s).subs(s, 1))   # trace of L = -e
def vol(e): return sp.simplify(T(e)/2 + e)
def seq(e): return sp.simplify(T(e)/4)
for nm, rule in (("volume rule", vol), ("sequestering", seq)):
    check(f"{nm}: V drops out of energy + leftover", sp.simplify(sp.diff(V + rule(V + w), V)) == 0)
check("law's leftover, volume rule, as on the page", sp.simplify(vol(w) - (y + y/(1+y) - 2*sp.log(1+y))) == 0)
check("law's leftover, sequestering, as on the page", sp.simplify(seq(w-y**2) - (2*y - 2*sp.log(1+y) - y**2/(2*(1+y)))) == 0)
print("   matter itself, <T>/2 - <L> with T = -rho: L = -rho (particles) gives +rho/2; L = 0 (Dirac field on shell, cold field with L = P) gives -rho/2")

print("2. Volume rule with matter: its leftover against the law's own, average over a^3 dt")
def E(a): return math.sqrt(Om/a**3 + OL)
def av(fn, amax): return quad(lambda a: fn(a)*a*a/E(a), 1e-6, amax)[0]/quad(lambda a: a*a/E(a), 1e-6, amax)[0]
for am in (1, 2, 5, 20):
    print(f"   history cut at a = {am:2d}: <rho_m>/2 = {av(lambda a: Om/a**3, am)/2/OL:.4f} of the dark energy (sign + or -)")
m1 = av(lambda a: Om/a**3, 1)/2
for f in F: print(f"   {f}: matter term, cut today, = {32*math.pi*F[f]*m1/OL:.0f} in units a0^2/(8 pi G) at kappa 1/2; the law's: 4.7e-4 at most (volume rule, page's table)")
check("matter's term is over 1000 times every law term in the page's table", 32*math.pi*0.685*m1/OL > 1000*6.5e-3)

print("3. Time: mean pull goes as D(a)/a^2 (total pull 0.013 today) or as its root (Newton's pull 0.013 today)")
def D(a): return E(a)*quad(lambda x: 1/(x*E(x))**3, 1e-8, a)[0]
D1 = D(1)
for am in (0.5, 1, 2, 5, 20):
    b1 = av(lambda a: 0.013*D(a)/D1/a**2, am); b2 = av(lambda a: math.sqrt(0.013*D(a)/D1/a**2), am)
    print(f"   cut at a = {am:4}: mean pull {b1:.4f}, kappa > {K(b1,1):.0f} / {K(b1,.685):.0f};  case C mean pull {b2:.3f}, kappa > {K(b2,1):.0f} / {K(b2,.685):.0f}")
yC = (0.013 + math.sqrt(0.013**2 + 4*0.013))/2
print(f"   case C today: total pull {yC:.3f} a0, so the bound is kappa > {K(yC,1):.1f} / {K(yC,.685):.1f}, not 44 / 36")

print("4. Can a constant leftover be the dark energy we see? The volume is finite only if the expansion stops")
Ok = -0.0031; g = min(Om/a + OL*a*a + Ok for a in np.linspace(1, 50, 5000))
check("no: with the measured constant (H a)^2 never reaches zero, the volume is endless and the average is zero", g > 0, f"smallest {g:.3f} at curvature {Ok}")

print("5. Third branch")
n = sp.symbols("n", positive=True); X = sp.symbols("X", positive=True)
check("global form: share 1 - n/4", sp.simplify((sp.solve(n*C + 4*sp.Symbol("Lam"), sp.Symbol("Lam"))[0] + C)/C - (1-n/4)) == 0)
print("   local 2015 form (eq. 9, 10): total = share x V a0^2 + Delta Lambda, a free flux ratio: two free numbers for one measured one")
print("   global 2013 form: V a0^2 constant and positive -> endless volume -> particle masses zero (their own condition)")
def var(a, b): return (a**2 + b**2)/2 - ((a + b)/2)**2
check("2016 form: eq. 12 holds only <T^2> - <T>^2, which a constant does not change", sp.expand(var(r - 4*X, C - 4*X) - var(r, C)) == 0)

print("6. Fourth reading: the leftover is blind to every constant, and a0 is made of that same leftover")
print("   (i) one rigid number, a0^2 = sg c^4 <R>, <R> = 4 Lambda: kappa^2 = 32 pi sg x (1 or 0.685)")
for f in F:
    nk += 1; print(f"      {f}: 1/2 needs sg = {0.25/(32*math.pi*F[f]):.5f}; sg = 1 gives {math.sqrt(32*math.pi*F[f]):.1f}")
print("   (ii) self-tuning vacuum pushed off balance by dq: leftover (1/2) e'' dq^2, a0 = k dq")
q, q0, k, chi, mu = sp.symbols("q q0 k chi mu", positive=True)
check("a0^2 / leftover does not depend on the push", sp.simplify(sp.diff(k**2*(q-q0)**2/(chi*(q-q0)**2/2), q)) == 0)
EP, rl = 1.22e19, 2.25e-12
Kmax = 0.1*math.sqrt(2)*rl**2*EP**2
print(f"      an added constant K moves the balance by K/(e'' q0): a0 stays within 10% only for K below ({Kmax**0.25/1e3:.1f} TeV)^4 at Planck stiffness")
print(f"      1/2 needs V_stiff + V = {32*math.pi:.1f} / {32*math.pi*.685:.1f}, put in by hand")
sol = solve_ivp(lambda t, u: [u[1], -u[0]], (0, 40*math.pi), [1, 0], rtol=1e-10, atol=1e-12, dense_output=True)
u = sol.sol(np.linspace(0, 40*math.pi, 40001)); ww = np.mean(u[1]**2-u[0]**2)/np.mean(u[1]**2+u[0]**2)
check("left alone it swings, and its average pressure is zero: cold matter's behaviour, not dark energy", abs(ww) < 1e-3)

print("7. A rate: leftover = B (a0^2/8 pi G)(a0/cH)^m, H from the leftover: a0 = q c H, q^(m+2) = 3/B, kappa^2 = 8 pi q^2/3")
qh = math.sqrt(3/(32*math.pi))
for m in (-1, 1, 2):
    qq = 3**(1/(m+2)); kk = math.sqrt(8*math.pi/3)*qq; nk += 2
    print(f"   m = {m:2d}, B = 1: q = {qq:.3f}, kappa = {kk:.2f} / {kk*math.sqrt(.685):.2f};  1/2 needs B = {3/qh**(m+2):.0f} / {3/(qh/math.sqrt(.685))**(m+2):.0f}")
print(f"   q for 1/2: canonical {qh:.4f}, alt {qh/math.sqrt(.685):.4f} (same H)")

print("8. A logarithm: ask that the law's logarithm vanish at the Planck acceleration")
for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    L = 2*math.log(5.56e51/a0); print(f"   {f}: V = -{L:.0f}: negative, so no kappa (sign ignored: {K(L, F[f]):.3f}, no evidence)")
print(f"9. Barrow-Shaw: curvature goes as zeta_b, set to 1/2 there; Planck's 2 errors are met for zeta_b below {0.5*0.0031/0.0055:.2f}")
print("kappa values computed here:", nk)
print("ALL PASS" if not bad else f"FAILED {len(bad)}"); sys.exit(bool(bad))
