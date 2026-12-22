"""VAC1 REL: what stops a vacuum energy that runs down, if the galaxy law's sector is the stopper?
MUTATE=1 plants one wrong premise in each of blocks T1, T3, T4, T5; exit code 1 is wanted."""
import os, sys, math
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
MUT = os.environ.get("MUTATE") == "1"
bad = []
def check(name, ok, info=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + str(info) if info != "" else ""))
    if not ok:
        bad.append(name)
c, G, hb, eV, Mpc = 2.99792458e8, 6.67430e-11, 1.054571817e-34, 1.602176634e-19, 3.0856775814913673e22
a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
OL = 0.685
win = {"canonical": (0.456, 0.053), "alt": (0.377, 0.044)}
def kap(q):
    return math.sqrt(8*math.pi/3)/q      # canonical: only vacuum left at the stop

print("== 0. frame: c H = q a0, V = 3 q^2, kappa^2 = 8 pi/V")
qh = math.sqrt(32*math.pi/3)
print(f"q wanted for 1/2: {qh:.4f}")
aa = a0["canonical"]
rho = (aa/(0.5*c))**2/G
HL = math.sqrt(8*math.pi*G*rho/3)
H0 = HL/math.sqrt(OL)
check("0 H of the vacuum in units a0/c, by SI", abs(c*HL/aa-qh) < 1e-9, f"H0 = {H0*Mpc/1e3:.2f} km/s/Mpc, cH0/a0 = {c*H0/aa:.3f}")
for f, (m, s) in win.items():
    k = 1 if f == "canonical" else math.sqrt(OL)
    print(f"q window 2 errors {f}: {kap(1)*k/(m+2*s):.2f} to {kap(1)*k/(m-2*s):.2f}")
def word(q, name):
    kc = kap(q)
    ka = kc*math.sqrt(OL)
    print(f"{name}: q={q:.4f} V={3*q*q:.4g} kappa can {kc:.4f} ({(kc-.456)/.053:+.1f} err) alt {ka:.4f} ({(ka-.377)/.044:+.1f} err)")

print("\n== T0/T1. the adopted action on an expanding background")
t, e, k_, x = sp.symbols("t epsilon k x")
Hs, al = sp.symbols("H alpha", positive=True)
a = sp.exp(Hs*t)
z, n, s_ = [sp.Function(w)(t) for w in ("z", "n", "s")]
C = sp.cos(k_*x)
Z, N1, P = e*z*C, e*n*C, e*s_*C
N = 1+N1
hi = sp.exp(-2*Z)/a**2
R3 = -2*hi*(2*sp.diff(Z, x, 2)+sp.diff(Z, x)**2)
Hz = Hs+sp.diff(Z, t)
div = hi*(sp.diff(P, x, 2)+sp.diff(Z, x)*sp.diff(P, x))   # the (DDpsi)^2 terms are a total derivative at this order
L = N*a**3*sp.exp(3*Z)*(R3+(-6*Hz**2+4*Hz*div)/N**2+al*hi*(sp.diff(N1, x)/N)**2-6*Hs**2)
L2 = sp.diff(L, e, 2).subs(e, 0).doit()/2
c2, s2 = sp.symbols("c2 s2")
L2 = sp.expand(sp.expand(L2).subs(sp.sin(k_*x)**2, 1-C**2))
L2 = sp.simplify(sp.integrate(L2, (x, 0, 2*sp.pi/k_), conds="none").subs(sp.sin(2*sp.pi), 0)*k_/sp.pi)
check("T1 shift constraint gives lapse = zdot/H", sp.simplify(sp.diff(L2, s_).subs(n, sp.diff(z, t)/Hs)) == 0)
L2r = L2.subs(n, sp.diff(z, t)/Hs).doit()
target = al*a*k_**2*sp.diff(z, t)**2/Hs**2*(2 if MUT else 1)
d = sp.expand(sp.simplify(L2r-target))
zd = sp.diff(z, t)
EL = sp.simplify(sp.diff(d, z)-sp.diff(sp.diff(d, zd), t))
check("T1 quadratic action = alpha a k^2 zdot^2/H^2: no gradient term, a0 absent", EL == 0)
u = sp.symbols("u", positive=True)
ser = sp.series(4*(u-sp.log(1+u)), u, 0, 4).removeO()
check("T1 law: alpha = 2, a0 first at third order", ser.coeff(u, 2) == 2 and ser.coeff(u, 3) == -sp.Rational(4, 3))
M = math.sqrt(hb*c/(8*math.pi*G))*c*c/eV
a_e = {f: v*hb/c/eV for f, v in a0.items()}
HLe = HL*hb/eV
for f in a0:
    Hq = math.sqrt(M*a_e[f])
    print(f"T1 {f}: ripples A ~ H^2/M reach a0 at H = {Hq:.2e} eV, vacuum energy ({(3*M*M*Hq*Hq)**.25/1e12:.2f} TeV)^4, V = {3*(Hq/a_e[f])**2:.1e} (hbar stays; order of magnitude only)")
muK = math.sqrt(9.6e24*3)*HLe
check("T1 the clock's stiffness mu_K is negligible at that H", math.sqrt(M*a_e["canonical"])/muK > 1e3, f"H/mu_K = {math.sqrt(M*a_e['canonical'])/muK:.1e}")

print("\n== T2. the law reads the expansion itself")
for nm, co in (("squared tensor", 3.), ("squared trace", 9.)):
    word(1/math.sqrt(co), "T2 "+nm)
    uH = math.sqrt(co)*c*H0/aa
    print(f"   today the argument would be at least {uH:.1f} a0 everywhere, boost of the pull {1+1/uH:.3f} at most")
    check("T2 kills the law (at 0.1 a0 it needs a boost of 11)", 1+1/uH < 1.2)
bmax = (0.1/(c*H0/aa))**2
print(f"   weight of H^2 that leaves the law alone down to 0.1 a0: below {bmax:.1e}; the stop at argument 1 is then q > {1/math.sqrt(bmax):.0f}, kappa < {kap(1/math.sqrt(bmax)):.3f}")

print("\n== T3. the law's clock wall as membrane, one e-fold")
sig = aa*c*c/(4*math.pi*G)
step = 6*math.pi*G*sig**2/c**4*(4 if MUT else 1)
V3 = step/(aa*aa/(8*math.pi*G))
def israel(ep):      # flat outside, negative energy inside, wall radius sent to infinity
    return math.sqrt(8*math.pi*G*ep/3)/c-4*math.pi*G*sig/c**3
ep2 = brentq(lambda y: israel(step*y)*c/aa*c, 1e-3, 1e3)
check("T3 marginal step V = 3, by formula and by junction", abs(V3-3) < 1e-9 and abs(ep2-1) < 1e-9)
word(1.0, "T3 upper end (the final V lies below it, so kappa above)")
for f in a0:
    Hf = (4*math.pi**2*a_e[f]*M*M)**(1/3)
    print(f"T3 {f}: exponent 2 pi^2 sigma/H^3 passes 1 at H = {Hf/1e6:.0f} MeV, vacuum energy ({(3*M*M*Hf*Hf)**.25/1e9:.1e} GeV)^4; at today's H it is {4*math.pi**2*a_e[f]*M*M/HLe**3:.1e}")

print("\n== T4. brake with largest momentum a0/(4 pi G)")
def f4(y):           # 3 H sigma - V', V' = rho = 3 H^2 c^2/(8 pi G); y = cH/a0
    Hh = y*aa/c
    return (3*Hh*aa*c/(4*math.pi*G)-3*Hh*Hh*c*c/(8*math.pi*G)*(.5 if MUT else 1))/(aa*aa/G)
q4 = brentq(f4, 1e-3, 1e3)
check("T4 stop at c H = 2 a0 (SI root)", abs(q4-2) < 1e-9)
word(2.0, "T4a dry friction")
def creep(t_, y):    # units a0/c = 1; v/(1+v) = h = H/2; dlnV/dt = -v
    h = math.exp(y[0]/2)/2
    return [-h/(1-h)]
w = []
for h0 in (0.9, 0.5, 0.1, 0.01):
    s0 = solve_ivp(creep, (0, 1e-4), [2*math.log(2*h0)], rtol=1e-11, atol=1e-13)
    w.append((h0, (s0.y[0, 0]-s0.y[0, -1])/1e-4/(3*2*h0), 1/(6*(1-h0))))
for r in w:
    print(f"   h={r[0]}: 1+w integrated {r[1]:.4f}, formula 1/(6(1-h)) {r[2]:.4f}")
check("T4b the smooth law function never stops: 1+w > 1/6", all(abs(r[1]/r[2]-1) < 5e-3 and r[1] > 1/6 for r in w))
print(f"   today's push over the largest hold: {OL*c*H0/(2*aa):.2f} (above 1: it would still be sliding)")

print("\n== T5. curvature trigger: mass^2 = 12 xi H^2 - (a0/c)^2")
word(1/math.sqrt(2), "T5 conformal, xi = 1/6")
word(2/3, "T5b Hubble friction, xi = 0")
xi = 1/(12*qh*qh)
print(f"   coupling that would give 1/2: xi = {xi:.5f} = 1/{1/xi:.0f} (TRADE)")
Lg = math.log(M/HLe)
def drop(eps):
    def f(N_, y):    # r = chi'/chi, H^2 falls as exp(-2 eps N)
        return [y[1], -y[1]**2-(3-eps)*y[1]-(2-(4 if MUT else 2)*math.exp(2*eps*N_))]
    def ev(N_, y):
        return y[0]-Lg
    ev.terminal = True
    s1 = solve_ivp(f, (0, 50*math.sqrt(3*Lg/2/eps)), [0, 0], events=ev, rtol=1e-8, atol=1e-10, method="LSODA")
    return 1-math.exp(-2*eps*s1.t_events[0][0])
print(f"   log of the growth needed: {Lg:.0f}")
for eps in (1e-3, 1e-5, 1e-7):
    print(f"   1+w={2*eps/3:.1e}: vacuum energy ends below the line by {drop(eps):.4f} (small-step formula {1-math.exp(-math.sqrt(6*Lg*eps)):.4f})")
check("T5 overshoot formula within 3 per cent at 1+w = 6.7e-8", abs(drop(1e-7)/(1-math.exp(-math.sqrt(6*Lg*1e-7)))-1) < .03)
print(f"   overshoot below 10 per cent needs 1+w < {0.01/(9*Lg):.1e}")
print(f"   reach of such a field c^2/a0 = {c*c/aa/Mpc/1e3:.0f} Gpc: it cannot feel single galaxies")

print("\n== T6. horizon heat against a gap hbar a0/c")
word(2*math.pi, "T6 k T = gap")
def Cv(X):
    return X*X*math.exp(X)/(math.exp(X)-1)**2
for lev in (.9, .5, .1):
    X = brentq(lambda y: Cv(y)-lev, 1e-3, 30)
    print(f"   heat capacity {lev:.0%} of full at q={2*math.pi/X:.2f}, kappa {kap(2*math.pi/X):.2f}")
CC = np.array([Cv(v) for v in np.linspace(.01, 30, 4000)])
check("T6 no peak and no jump: a smooth change only", bool(np.all(np.diff(CC) < 0)))

print("\n== Costs of any stopper")
rL = 3*M*M*HLe**2
rr = math.pi**2/30*10.75*(4e6)**4
print(f"vacuum energy today ({rL**.25*1e3:.2f} meV)^4; radiation at 4 MeV is {rr/rL:.1e} times more; H must rise {math.sqrt(rr/rL):.1e} times")
print(f"all of it turned into light: {(rL*15/math.pi**2)**.25/8.617333e-5:.0f} K")
g3 = math.sqrt(.05*9*HLe**2*rL)          # 1+w = slope^2/(9 H^2 rho) = 0.05
Ec = (3*M*M)**.25*(2*math.pi*g3/3)**(1/6)
print(f"plain field, 1+w = 0.05: the roll beats quantum jumps only below ({Ec/1e6:.0f} MeV)^4")
for nm, E in (("there", Ec), ("1 TeV", 1e12)):
    print(f"   from {nm}: {E**8/(2*M*M*g3*g3):.1e} e-folds, {2/math.sqrt(3)*E**6/(M*g3*g3)*hb/eV/3.156e7:.1e} yr")

print("\nFAILED: "+", ".join(bad) if bad else "\nALL PASS")
sys.exit(1 if bad else 0)
