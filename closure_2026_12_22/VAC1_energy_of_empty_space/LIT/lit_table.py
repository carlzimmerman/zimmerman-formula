#!/usr/bin/env python3
"""LIT part 1: arithmetic of the outside papers. S = vacuum energy density in J/m^3, R = kappa.
Inputs of each paper are the paper's own (pages listed in RESULT.md).
MUTATE=1 uses c H = c^2 sqrt(Lambda) (drops the 3); it must exit 1."""
import os, sys
from math import pi, sqrt, exp, log
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
c, G, hb, eV = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 1.602176634e-19
Mpc = 3.0856775814913673e22; Gyr = 3.15576e16
H0 = 67.4e3/Mpc; OL = 0.685; Om = 0.315
rc = 3*H0**2/(8*pi*G); rDE = OL*rc; HL = H0*sqrt(OL)
S0 = rDE*c*c; Lam = 8*pi*G*rDE/c**2
ok = True
def chk(n, a):
    global ok; ok = ok and bool(a); print(("PASS " if a else "FAIL ")+n)
print("target S = %.3e J/m^3 ; Lambda = %.3e m^-2 ; cH_Lambda = %.3e, cH0 = %.3e m/s^2" % (S0, Lam, c*HL, c*H0))
eV4 = eV**4/(hb*c)**3            # J/m^3 per eV^4
EP = sqrt(hb*c**5/G)/eV          # Planck energy, eV
rhoP = c**7/(hb*G*G)             # J/m^3
print("target scale = %.3e eV ; S/rho_Planck = %.3e" % ((S0/eV4)**.25, S0/rhoP))
meas = {"can": [("LCK3", .456, .053), ("SHO15", .533, .087)], "alt": [("LCK3", .377, .044), ("SHO15", .441, .072)]}
def pull(k, f): return " ".join("%s %+.1f" % (n, (k-m)/e) for n, m, e in meas[f])
print("\n-- S: size --"); S = {}
def s(n, v, note): S[n] = v/S0; print("%-46s %.2e J/m^3  ratio %.3g  %s" % (n, v, v/S0, note))
hub = lambda E: E*eV/hb*Mpc/1e3
# QCD: sheet energy sigma = c_H Lambda^3 ; empty space H = 8 pi G sigma/3 ; today rho = sigma H0
for cH in (.01, .02, .05):
    sig = cH*(1e8)**3                                 # eV^3
    Hb = 8*pi*sig/(3*EP**2)
    s("QCD, Lambda 100 MeV, c_H %.2f, empty space" % cH, sig*Hb*eV4, "H = %.1f km/s/Mpc" % hub(Hb))
sig = (75.6e6)**4/958e6                               # chi_top/m_eta' : the same estimate with textbook numbers
Hb = 8*pi*sig/(3*EP**2); s("QCD, sigma = chi_top/m_eta', empty space", sig*Hb*eV4, "H = %.1f km/s/Mpc" % hub(Hb))
s("  same, today's H0 put in", sig*(H0*hb/eV)*eV4, "H0 is an input here")
s("Urban-Zhitnitsky (3.6 meV)^4", (3.6e-3)**4*eV4, "H0 is an input")
# electroweak instanton, 1204.2533 eq 8, coefficient kappa_inst = 1
for ai in (29., 29.6, 30.):
    v = (2*pi*ai)**4*(100e9/1e28)**(19/6)*exp(-2*pi*ai)
    s("weak instanton, 1/alpha %.1f, M 1e19 GeV" % ai, v*(1e28)**4*eV4, "10^%.1f M^4, coefficient unknown" % (log(v)/log(10)))
# Ward
t0 = 13.7*Gyr; rho = EP**2*1.0362**2*9.194e-3/64*625/(t0*eV/hb)**2
s("Ward, t_tr = 25 t_Planck", rho*eV4, "(%.2e eV)^4; goes as t_tr^2/t0^2, age an input" % rho**.25)
# Stenflo
OR = 9.2e-5
xc = lambda O: quad(lambda a: 1/sqrt((1-O-OR)*a+OR+O*a**4), 0, 1, limit=200)[0]
O1 = brentq(lambda O: O-2/3*(pi/xc(O))**2, .3, .95)
s("Stenflo, one wavelength", O1*rc*c*c, "Omega = %.3f, x = %.2f" % (O1, xc(O1)))
O2 = brentq(lambda O: O-2/3*(pi/2/xc(O))**2, .01, .9)
s("Stenflo, half a wavelength", O2*rc*c*c, "the other choice")
# proton cells 2507.22096
bare = rhoP/(16*pi**2)
for nm, Ru, V in (("cells: paper's N 1.8e123", None, 1.8e123), ("cells: (R/r_p)^3, paper's own radii", 1.30e26, None), ("cells: R = c/H0", c/H0, None)):
    N = V or (Ru/.84e-15)**3; s(nm, bare/N, "N = %.2e" % N)
# CosMIn, 1302.3226 eq 3 : Lambda L_P^2 = beta^-2 C(sigma) exp(-24 pi^2 mu), mu = N/(4 pi); its beta = 3.83e7
def cosmin(beta, ORx, Omx):
    sg = (ORx**3/Omx**4*(1-Omx-ORx))**.25; rr = brentq(lambda x: (sg*x)**4-x/2-1, 1e-6, 1e9)
    return sg, beta**-2*12*(sg*rr)**4/(3*rr+4)**2*exp(-24*pi**2)
sg, LL = cosmin(3.83e7, OR, Om); LP2 = hb*G/c**3
s("CosMIn, N = 4 pi, its inflation scale", LL/LP2*c**4/(8*pi*G), "sigma = %.4f (paper 0.003), Lambda L_P^2 = %.2e (paper 3.39e-122)" % (sg, LL))
print("CosMIn: Lambda L_P^2 goes as exp(-6 pi N): 1 per cent less than N = 4 pi changes it by a factor %.1f" % exp(6*pi*.04*pi))
# Chavanis, refined Eddington relation
al = 1/137.035999; me = 9.1093837e-31; Le = G**2*(me/al)**6/hb**4
s("Eddington G^2 m_e^6/(alpha^6 hbar^4)", Le*c**4/(8*pi*G), "Lambda = %.2e" % Le)
s("Christodoulou 3 a0^2/G at a0 1.1127e-10", 3*(1.11265e-10)**2/G, "a0 is an input")
# Lombriser, 1805.05918 eqs 3.12, 3.14, 3.17 : spherical collapse, y = 1/2 today, averaged source = Lambda
def lomb(O):
    from scipy.integrate import solve_ivp
    ai = 1e-3; E2 = lambda a: O*a**-3+1-O
    def run(d, Nend, full=False):
        def f(N, u):
            a = exp(N); w = O*a**-3/E2(a); y = u[0]
            return [u[1], -(2-1.5*w)*u[1]-.5*w*(y**-3-1)*y, 1/sqrt(E2(a)), (a*y)**3/sqrt(E2(a))]
        turn = lambda N, u: u[0]+u[1]
        turn.terminal = full; small = lambda N, u: u[0]-.02
        small.terminal = True
        return solve_ivp(f, (log(ai), Nend), [1-d/3, -d/3, 2/3*ai**1.5/sqrt(O), 0], events=[turn, small], rtol=1e-9, atol=1e-13)
    def half(d):
        r = run(d, 0.); return (r.y[0, -1] if r.t[-1] > -1e-9 else 0.)-.5
    d = brentq(half, 1e-4, 2e-2); r = run(d, 3., True)
    return O/(8*(1-O))*2*r.y[2, -1]/r.y[3, -1]
OLo = 1-brentq(lambda O: lomb(O)-1, .15, .6)
s("Lombriser, y = 1/2 today", OLo*rc*c*c, "share %.3f (paper 0.697); the moment y = 1/2 and H0 are inputs" % OLo)
s("m_nu^4 at 10 meV", 1e-8*eV4, "scale only"); s("  with a loop factor 1/(64 pi^2)", 1e-8*eV4/(64*pi**2), "")
print("\n-- R: ratio. a0 = q c H gives kappa = q sqrt(8 pi/3) --")
unit = c*c*sqrt(Lam) if MUT else c*HL
def kap(a0, r=rDE): return a0/(c*sqrt(G*r))
R = {}
def r(n, a0, foot):
    k = kap(a0, rDE if foot == "can" else rc); R[n] = k
    print("%-50s a0 %.2e  kappa %.4f %s  errors: %s" % (n, a0, k, foot, pull(k, foot)))
r("Milgrom / Oppenheim-Russo quote, cH/2pi", unit/(2*pi), "can"); r("Verlinde cH/6", unit/6, "can")
r("Luo v1: c^2 sqrt(Lambda/12)", c*c*sqrt(Lam/12), "can"); r("Luo v3: c^2 sqrt(Lambda/3)/3", c*c*sqrt(Lam/3)/3, "can")
r("Uruena Palomo: c^2 sqrt(Lambda/3)", c*c*sqrt(Lam/3), "can")
r("Uruena Palomo: 3 G M/R^2 on R = c/H0", 3*G*(4*pi/3*rc*(c/H0)**3)/(c/H0)**2, "alt")
r("van Putten, empty space q = -1", c*HL*sqrt(2)/(2*pi), "can")
q0 = Om/2-OL; r("van Putten, q0 = %.3f, H0 67.4" % q0, c*H0*sqrt(1-q0)/(2*pi), "alt"); r("  same on canonical", c*H0*sqrt(1-q0)/(2*pi), "can")
a = c*73e3/Mpc*sqrt(2.08)/(2*pi); print("van Putten's own H0 73, q0 -1.08: a0 = %.3e (paper 1.63e-10)" % a); chk("van Putten's number", abs(a/1.63e-10-1) < .02)
r("Christodoulou: rho c^2 = 3 a0^2/G", sqrt(G*S0/3), "can")
r("Christodoulou, local: rho c^2 = a0^2/G", sqrt(G*S0), "can")
r("QCD sheet energy as a wall's pull, 2 pi G sigma", .75*c*HL, "can")
print("\n-- checks --")
chk("Milgrom 0.4607", abs(R["Milgrom / Oppenheim-Russo quote, cH/2pi"]-sqrt(2/(3*pi))) < 2e-4)
chk("Verlinde 0.4824", abs(R["Verlinde cH/6"]-.48240) < 2e-4)
chk("Luo v3 equals the register's K741 (0.965)", abs(R["Luo v3: c^2 sqrt(Lambda/3)/3"]-.9648) < 1e-3)
chk("Luo v1 is 1.447", abs(R["Luo v1: c^2 sqrt(Lambda/12)"]-1.4472) < 1e-3)
chk("Stenflo 0.671 and 3.13", abs(O1-.671) < .003 and abs(xc(O1)-3.13) < .02)
chk("Lombriser 0.697", abs(OLo-.697) < .01)
chk("CosMIn within its own range", 2.6e-122 < LL < 3.8e-122)
h = lambda cH: hub(8*pi*cH*1e24/(3*EP**2))
chk("QCD paper: 26 to 53 km/s/Mpc for c_H 0.01 to 0.02", abs(h(.01)-26) < 1.5 and abs(h(.02)-53) < 2)
chk("Ward's 2.4 meV", abs(rho**.25-2.4e-3) < 1e-4)
chk("two units agree: rho_Planck from E_P^4", abs(EP**4*eV4/rhoP-1) < 1e-6)
print("numbers of S tried %d, of kappa %d" % (len(S), len(R)))
sys.exit(0 if ok else 1)
