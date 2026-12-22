#!/usr/bin/env python3
"""LIT part 2: the logotropic dark fluid (arXiv:2603.21302) taken one step further, to kappa.
P = A ln(rho/rho_P), A = rho_DE c^2/L, L = ln(rho_P/rho_DE). Premises L1 to L4 and choices C1, C2 are in PREMISES.md.
MUTATE=1 swaps the halo equation's source 1/theta for theta (an isothermal-like halo has no constant pull); must exit 1."""
import os, sys
from math import pi, sqrt, log, exp
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
c, G, hb = 2.99792458e8, 6.67430e-11, 1.054571817e-34
Mpc = 3.0856775814913673e22; Msun = 1.98892e30
H0 = 67.4e3/Mpc; OL, Om = .685, .315; h = .674; share = 5.41/6.41
rc = 3*H0**2/(8*pi*G); rDE = OL*rc; rP = c**5/(hb*G*G)
ok = True
def chk(n, a):
    global ok; ok = ok and bool(a); print(("PASS " if a else "FAIL ")+n)
L = log(rP/rDE); A = rDE*c*c/L
print("L = ln(rho_P/rho_DE) = %.2f, B = 1/L = %.3e, A = %.3e Pa" % (L, 1/L, A))

print("\n-- 1. the halo: theta'' + 2 theta'/x = 1/theta, theta = rho_0/rho --")
f = lambda x, y: [y[1], (y[0] if MUT else 1/y[0]) - 2*y[1]/x]
x0 = 1e-4
sol = solve_ivp(f, (x0, 1e4 if not MUT else 40), [1+x0**2/6, x0/3], rtol=1e-11, atol=1e-13, dense_output=True)
xi = brentq(lambda x: sol.sol(x)[0]-4, .5, 30); dth = sol.sol(xi)[1]
xs = np.geomspace(.01, sol.t[-1], 4000); th = sol.sol(xs)[0]; g_ = sol.sol(xs)[1]     # pull in units sqrt(4 pi G A) = theta'
print("xi_h = %.4f (paper 5.85), theta' = %.4f (0.693); pull at large radius / sqrt(2 pi G A) = %.5f, largest anywhere %.4f" % (xi, dth, g_[-1]*sqrt(2), g_.max()*sqrt(2)))
chk("xi_h and theta' are the paper's", abs(xi-5.85) < .01 and abs(dth-.693) < .001)
chk("the pull levels off at sqrt(2 pi G A)", abs(g_[-1]*sqrt(2)-1) < 2e-3)
# second method: mass by direct integration of the density profile
xm = 200.; M = quad(lambda x: x*x/sol.sol(x)[0], x0, xm, limit=400)[0]
chk("mass by a second way (integral of the density)", abs(M/xm**2/sol.sol(xm)[1]-1) < 1e-5)
Sig = xi*sqrt(A/(4*pi*G)); print("core column rho_0 r_h = %.1f Msun/pc^2 (paper 133)" % (Sig/Msun*3.0857e16**2)); chk("column 133", abs(Sig/Msun*3.0857e16**2-133) < 4)

print("\n-- 2. form B's extra pull --")
b = np.geomspace(1e-6, 1e8, 2000); e = 2*b/(np.sqrt(b*b+4*b)+b)   # = g - b, written without cancellation
print("largest g - b over 14 decades = %.8f a0; it rises all the way" % e.max()); chk("sup of the extra pull is a0", e.max() < 1 and e.max() > .999999 and np.all(np.diff(e) > 0))

print("\n-- 3. kappa --"); n = 0
def show(tag, a0):
    global n; n += 1
    kc, ka = a0/(c*sqrt(G*rDE)), a0/(c*sqrt(G*rc))
    print("%-46s a0 %.3e  canonical %.4f (LCK3 %+.1f, SHO15 %+.1f)  alt %.4f (LCK3 %+.1f, SHO15 %+.1f)" % (tag, a0, kc, (kc-.456)/.053, (kc-.533)/.087, ka, (ka-.377)/.044, (ka-.441)/.072)); return kc
k1 = show("C1 limit against limit, sqrt(2 pi/L)", sqrt(2*pi*G*A)); k2 = show("C2 core column = a0/(2 pi G), xi sqrt(pi/L)", 2*pi*G*Sig)
show("paper's own, star-and-gas mass share 0.17", 1.49*G*Sig/.17); show("  same with the record's 1/6.41", 1.49*G*Sig*6.41)
chk("closed forms", abs(k1-sqrt(2*pi/L)) < 1e-9 and abs(k2-xi*sqrt(pi/L)) < 1e-9)
print("C2 against the pull itself: 2 pi G rho_0 r_h is %.2f times the largest pull anywhere in the halo" % (2*pi*G*Sig/(g_.max()*sqrt(4*pi*G*A))))

print("\n-- 4. repair (i): another density in place of rho_P (C1) --")
print("kappa = 1/2 needs L = 8 pi = %.2f, a density %.2e times dark energy's, %.1e kg/m^3" % (8*pi, exp(8*pi), rDE*exp(8*pi)))
eV = 1.602176634e-19; dens = lambda E: (E*eV)**4/(hb*c)**3/c**2
for nm, E in (("QCD, 100 MeV", 1e8), ("weak scale, 246 GeV", 246e9), ("GUT, 1e16 GeV", 1e25), ("electron mass", .511e6)):
    show("  "+nm+", L = %.1f" % log(dens(E)/rDE), sqrt(2*pi*G*rDE*c*c/log(dens(E)/rDE)))

print("\n-- 5. the independent prediction: growth --")
rcold = share*Om*rc
def cs2(Ax, a=1., r=Om*rc): return Ax/(r*a**-3*c*c)      # sound speed^2/c^2 with all matter carrying the pressure
for tag, Ax in (("paper's A", A), ("A for kappa 1/2 canonical", rDE*c*c/(8*pi)), ("A for kappa 0.456", .456**2*rDE*c*c/(2*pi))):
    s = sqrt(cs2(Ax)); lam = s*c*sqrt(pi/(G*Om*rc))/Mpc
    print("%-28s sound speed at the mean density %.3f c (cold part alone %.3f c); nothing gathers below %.0f Mpc" % (tag, s, sqrt(cs2(Ax, r=rcold)), lam))
def grow(Ax, k):                                   # k in h/Mpc; returns growth today / growth without pressure
    k *= h/Mpc
    E2 = lambda a: Om*a**-3+OL
    def rhs(N, y, on):
        a = exp(N); O = Om*a**-3/E2(a); q = on*cs2(Ax, a)*c*c*k*k/(a*a*H0*H0*E2(a))
        return [y[1], -(2-1.5*O)*y[1]+(1.5*O-q)*y[0]]
    r = [solve_ivp(rhs, (log(1e-3), 0), [1e-3, 1e-3], args=(on,), rtol=1e-9, atol=1e-14, method="LSODA").y[0, -1] for on in (1, 0)]
    return r[0]/r[1]
k8 = 2*pi/8.                                       # wavelength 8 Mpc/h
g1 = grow(A, .01); print("paper's A: growth / normal growth at k = 0.01, 0.05, 0.1 h/Mpc: %.3f %.4f %.4f" % (g1, grow(A, .05), grow(A, .1)))
fA = lambda lb, k: grow(rDE*c*c*10**lb, k)-.9
for tag, k in (("k = 1/8", 1/8.), ("k = 2 pi/8", k8)):
    Bm = 10**brentq(lambda lb: fA(lb, k), -10, -3)
    print("growth within 10 per cent at %s h/Mpc: B < %.1e, so kappa < %.1e canonical (published bound 6e-7: kappa < %.1e)" % (tag, Bm, sqrt(2*pi*Bm), sqrt(2*pi*6e-7)))
chk("the paper's A stops structure on 8 Mpc/h", abs(grow(A, 1/8.)) < .1)
chk("bound agrees with arXiv:1611.08403 within a factor 10", .1 < Bm/6e-7 < 10)
chk("sound speed at 1/2 equals sqrt(kappa^2 rho_DE/(2 pi rho_m))", abs(sqrt(cs2(rDE*c*c/(8*pi)))-.5*sqrt(OL/Om/(2*pi))) < 1e-12)
print("\nkappa values tried: %d by the script, 1 more by hand (0.146, the halo pull at r_h itself)" % n)
sys.exit(0 if ok else 1)
