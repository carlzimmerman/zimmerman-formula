#!/usr/bin/env python3
"""KTN1 QUANTUM: checks behind RESULT.md. QUANTUM_MUTATE=1 plants wrong copies and must exit 1.
SI units. Footings never pooled. kappa = 1/2 is FITTED and is not used as an input."""
import os, sys, math
import sympy as sp
import mpmath as mp
MUT = os.environ.get("QUANTUM_MUTATE") == "1"
bad = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name, flush=True)
    if not ok:
        bad.append(name)


print("A. slope in a0 of the law's energy at fixed polarization: d/da0[(a0^2/K) w(p/a0)] = (a0/K) h(x), h = 2w - x w'")
x = sp.symbols("x", positive=True)
w = -x - sp.log(1 - x)
if MUT:
    w = w + sp.Rational(1, 4)          # planted rest energy: the slope must change sign somewhere
h = 2*w - x*sp.diff(w, x)
ser = sp.series(h, x, 0, 7).removeO()
print("   h series:", ser)
mp.mp.dps = 40
f = sp.lambdify(x, h, "mpmath")
grid = [mp.mpf(10)**(-mp.mpf(e)/4) for e in range(1, 25)] + [mp.mpf(g) for g in ("0.6", "0.9", "0.99", "0.999999")]
check("h < 0 at 28 values of x from 1e-6 to 0.999999", all(f(g) < 0 for g in grid))
check("series coefficients are 2/n - 1, n = 2..6", all(sp.simplify(ser.coeff(x, n) - (sp.Rational(2, n) - 1)) == 0 for n in range(2, 7)))

print("B. scalar of metric + clock on EMPTY de Sitter, in the clock's own time, second order")
t, k, H, mu = sp.symbols("t k H mu", positive=True)
X, eps = sp.symbols("X epsilon", real=True)
a = sp.exp(H*t)
z = sp.Function("z")(t)
al, b = sp.symbols("alpha beta", real=True)   # lapse and shift amplitudes: no time derivatives in the action
co = sp.cos(k*X)
Z, N, B = eps*z*co, 1 + eps*al*co, eps*b*co
hh = a**2*sp.exp(2*Z)
Zx, Bx = sp.diff(Z, X), sp.diff(B, X)
R3 = -(4*sp.diff(Z, X, 2) + 2*Zx**2)/hh
if MUT:
    R3 = R3 + Zx**2/hh                 # planted: wrong weight of the squared gradient (a flipped sign of all of R3 would not show)
th = sp.diff(hh, t)/2
E11 = th - (sp.diff(Bx, X) - Zx*Bx)            # h_dot/2 - D_(i N_j) for a conformally flat leaf
E22 = th - Zx*Bx
trE = (E11 + 2*E22)/hh
EE = (E11**2 + 2*E22**2)/hh**2
A2 = (sp.diff(N, X)/N)**2/hh
dens = a**3*sp.exp(3*Z)*(N*(R3 - 6*H**2 + 2*mu**2*(1/N - 1)**2 + 2*A2) + (EE - trE**2)/N)
d2 = sp.expand(sp.diff(dens, eps, 2).subs(eps, 0).doit()/2)
s_, c_ = sp.symbols("s_ c_")
d2 = sp.expand(d2.subs({sp.sin(k*X): s_, sp.cos(k*X): c_}))
L2 = 0                                          # average over X, times 2
for (i, j), cf in sp.Poly(d2, s_, c_).terms():
    L2 += cf*{(2, 0): 1, (0, 2): 1, (1, 1): 0, (0, 0): 2, (1, 0): 0, (0, 1): 0}[(i, j)]
L2 = sp.expand(sp.simplify(L2))
zd = sp.diff(z, t)
sol = sp.solve(sp.diff(L2, b).subs(b, 0), al)
check("momentum constraint gives lapse = zdot/H", len(sol) == 1 and sp.simplify(sol[0] - zd/H) == 0)
check("shift enters only linearly", sp.simplify(sp.diff(L2, b, 2)) == 0)
rest = sp.simplify(sp.expand(L2.subs(al, zd/H)) - 2*a*k**2*zd**2/H**2 - 2*a**3*mu**2*zd**2/H**2)
el = sp.simplify(sp.diff(rest, z) - sp.diff(sp.diff(rest, zd), t))
check("L2 = (1/(2 K H^2)) (a k^2 + a^3 mu^2) zdot^2 + total derivative: no restoring force and no a0", el == 0)

print("C. loop counting for vertices of W: order n carries K^-1 a0^(2-n), and L - 1 = sum(n/2 - 1)")
ok = True
for ns in ([3], [4], [3, 3], [3, 3, 4], [5, 3], [6], [3]*4):
    Lm1 = sum(sp.Rational(n, 2) - 1 for n in ns)
    p = sum(2 - n for n in ns)
    ok = ok and p == -2*Lm1
    print("   vertices", ns, "hbar^", Lm1 + 1, " a0^", p)
check("power of a0 = -2(L-1)", ok)
r = sp.symbols("r", positive=True)
c3 = sp.integrate(r**5*sp.exp(-r*r/2), (r, 0, sp.oo))/sp.integrate(r**2*sp.exp(-r*r/2), (r, 0, sp.oo))
print("   mean of |A|^3 = %s sigma^3 = %.3f sigma^3" % (c3, float(c3)))

print("D. sizes, SI")
c, hb, G = 299792458., 1.054571817e-34, 6.6743e-11
K = 4*math.pi*G
Mpc = 3.0856775814913673e22
mu_K, H0, eV = 1e9/Mpc, 67.4e3/Mpc, 1.602176634e-19
rho_c = 5.41*0.0224*1.87834e-26
# KSC1 outputs, B5 at 10 kpc: (label, l_sc m, v m/s), from ksc1_scale.out
import re
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../closure_2026_12_04/KSC1_khronon_strong_coupling_scale/ksc1_scale.out")).read().splitlines()
blocks = [ln for ln in src if re.match(r"(mu0|P9)\s+B5", ln) and "10 kpc" in ln and "l_sc" in ln]
print("   KSC1 rows found:", len(blocks))
half = len(blocks)//2
for i, (foot, A0, fd, hck) in enumerate((("canonical", 9.3603e-11, 1.0, 7.07e-4), ("alt", 1.1312e-10, 0.685, 7.78e-4))):
    e0 = A0**2/K
    ell = (hb*c/e0)**0.25
    d = hb*K*A0**2/c**7
    print(f" [{foot}] a0^2/K = {e0:.4e} J/m^3; hbar K a0^2/c^7 = {d:.3e}, root {math.sqrt(d):.2e}")
    print(f"   W strongly coupled at hbar omega k^3 = a0^2/K; if omega = c k: 1/k = {ell*1e3:.4f} mm = {hb*c/ell/eV*1e3:.4f} meV")
    print(f"   clock loop at mass mu_K, hbar c mu_K^4/(a0^2/K) = {hb*c*mu_K**4/e0:.2e}; at H0/c: {hb*H0**4/c**3/e0:.2e}")
    print("   if the zero-point energy up to that scale were ALL dark energy, kappa = sqrt(4 pi f/s):")
    kh = hck*eV/(hb*c)
    for lab, s in (("omega = c k, sharp cut", 1/(16*math.pi**2)), ("omega flat", 1/(12*math.pi**2)), ("omega ~ k^2", 1/(20*math.pi**2)),
                   ("cut at rms A = a0", 1.0), ("cut at HCK1 scale", hb*c*kh**4/(16*math.pi**2)/e0)):
        print(f"      {lab:24s} s = {s:.4e}  kappa = {math.sqrt(4*math.pi*fd/s):.3f}")
    print(f"      for 1/2 the cut must sit {(16*math.pi*fd*16*math.pi**2)**0.25:.2f} times higher (omega = c k)")
    for ln in blocks[i*half:(i+1)*half]:
        l_sc = float(re.search(r"l_sc\s+([\d.e+-]+)", ln).group(1))
        v = float(re.search(r"v_ph\(k_sc\)\s+([\d.e+-]+)", ln).group(1))
        q = hb*v/l_sc**4/e0
        print(f"   galaxy {ln[:9]} l_sc {l_sc:.2e} m, v {v:.2e} m/s: hbar omega k^3/(a0^2/K) at the cut = {q:.2e}; at 0.1 kpc = {hb*v/(3.0857e18)**4/e0:.2e}")
    kE = (H0**3/(hb*K))**0.2
    print(f"   exactly empty state, slowest rate H0: Galilean vertex strong at 1/k = {1/kE:.0f} m; hbar omega k^3/(a0^2/K) there {hb*H0*kE**3/e0:.1e}")
    print(f"   mean cold part, stiffness soft at P = 0, rate H0: 1/k = {(4*rho_c*H0/hb)**-0.2:.0f} m")
print(("FAILED: " + "; ".join(bad)) if bad else "ALL PASS")
sys.exit(1 if bad else 0)
