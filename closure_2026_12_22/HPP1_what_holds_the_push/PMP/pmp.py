"""PMP: is there a steady push? Checks of the hand work. PMP_MUTATE=1 alters one input per part; must fail."""
import os, sys
import numpy as np, sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
MUT = os.environ.get("PMP_MUTATE") == "1"
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(("PASS " if cond else "FAIL ") + name)

G, c, hb = 6.67430e-11, 2.99792458e8, 1.054571817e-34
CSQ = {"canonical": 1.8721e-10, "alt": 2.2624e-10}   # c sqrt(G rho)
A2 = CSQ["canonical"]/CSQ["alt"]
Om, Oc, OL = 0.315, 0.264, 0.685
E = lambda z: np.sqrt(Om*(1+z)**3 + OL)

print("== 1 noise")
g, H = sp.symbols("G H", positive=True); pi = sp.pi
S = pi/(g*H**2); rho = 3*H**2/(8*pi*g)
pot = 3*H**4/(16*pi**2)
if MUT: pot = pot*sp.Rational(3, 2)
Vh = sp.Rational(4, 3)*pi/H**3
# full average stress of a free, minimally coupled field in the light limit:
# <(dx)^2> = -m^2<x^2>, so rho = m^2<x^2>/4 = pot/2, less a quarter of the trace anomaly
half = pot/2
an = (sp.Rational(24-36, 180) + sp.Rational(144, 72))*H**4/(16*pi**2)
full = half - an/4
print("   full stress per field / H^4 =", sp.simplify(full/H**4))
r = [sp.simplify(rho/q/S) for q in (pot, half, full)]
print("   N/S: potential only %s, half (no anomaly) %s, full %s = %.3f" % (r[0], r[1], r[2], float(r[2])))
chk("N = 2 S with potential energy only", r[0] == 2)
chk("each field: half of the horizon temperature per horizon volume", sp.simplify(pot*Vh - (H/(2*pi))/2) == 0)
chk("horizon: rho V = T S, so N = 2S is the same count", sp.simplify(rho*Vh - H/(2*pi)*S) == 0)
for f, q in CSQ.items():
    Hh = q*np.sqrt(8*np.pi/3)/c
    Sn = np.pi*c**5/(G*hb*Hh**2); N = 2*Sn
    lam = np.sqrt(N*G*hb/c**3)
    t10 = 5120*np.pi*G**2*(10*1.98841e30)**3/(hb*c**4)/N
    print(f"   {f}: H {Hh:.4e}/s, S {Sn:.3e}, N {N:.3e} (full stress {float(r[2])*Sn:.3e}); species cut-off length {lam:.2e} m = {lam*Hh/c:.2f} horizons; a 10 Msun hole would last {t10:.1e} s")
    chk(f"{f}: black holes gone at once, cut-off length over a tenth of the horizon", t10 < 1 and lam*Hh/c > .1)
k1, k2 = np.sqrt(16*np.pi), np.sqrt(32*np.pi)
print(f"   kappa, FRI reading: potential {k1:.2f} / {k1*A2:.2f}; full stress without anomaly {k2:.2f} / {k2*A2:.2f}")
# d<x^2>/dt = H^3/4pi^2 - 2m^2<x^2>/3H with H^2 = rho (units of the steady state): d rho/dt = mu (rho^1.5 - rho^0.5)
fn = lambda y: y**1.5 - y**.5
d = (fn(1.001)-fn(.999))/.002
print(f"   growth rate of a small offset: {d:+.3f} x 2m^2/(3H)")
chk("the steady noisy state is UNSTABLE", d > 0)
for s0 in (.9, 1.1):
    up = lambda t, y: y[0]-5
    lo = lambda t, y: y[0]-.01
    up.terminal = lo.terminal = True
    q = solve_ivp(lambda t, y: fn(np.maximum(y, 1e-12)), (0, 20), [s0], events=[up, lo], rtol=1e-8)
    print(f"   start at {s0} of it: reaches {q.y[0,-1]:.3g} after {q.t[-1]:.1f} times 3H/(2m^2)")
def back(mu):   # today's universe; noise acts only while space speeds up; units of H0; rho(today) = OL
    def rhs(n, y):
        m = Om*np.exp(-3*n); h2 = m + y[0]
        return [mu*((h2*h2/OL if y[0] > m/2 else 0) - y[0])/h2*OL]   # equilibrium value h2^2/OL
    return solve_ivp(rhs, (0, -np.log(2)), [OL], rtol=1e-8, max_step=.01).y[0, -1]
for mu in (.05, .3, 1.):
    print(f"   2m^2/(3H^2) = {mu}: a0(z=1)/a0(0) = {np.sqrt(back(mu)/OL):.3f}")

print("== law's pull on a purely local spring (H3)")
s = lambda y: y - 2*np.log1p(y) + y/(1+y)
yy, aa = sp.symbols("g a", positive=True)
W = sp.integrate(sp.expand(yy - aa + aa**2/(yy+aa)), yy); W = W - W.subs(yy, 0)
chk("form of the law's pull on a0", abs(float((-sp.diff(W, aa)).subs({yy: 7, aa: 1})) - s(7)) < 1e-12)
for f_, V in (("canonical", 100.5), ("alt", 68.9), ("measured kappa", 121.)):
    y5 = brentq(lambda y: s(y)/V-.05, 1, 100)
    print(f"   {f_}, V {V}: shift of a0 at 0.01, 1, 10, 30 a0 = " + ", ".join(f"{100*s(y)/V:.2g}%" for y in (.01, 1, 10, 30)) + f"; 5% passed at {y5:.1f} a0")
chk("a local spring alone breaks H3 at 30 a0", s(30)/121 > .05)

print("== 2 drive made by growth")
Hs, K, l, p, M, R = sp.symbols("H K l p M R", positive=True); x = sp.symbols("x")
L = l*Hs**p*x - K*x**2/2
xs = sp.solve(sp.diff(L, x), x)[0]; P = sp.simplify(L.subs(x, xs)); U = K*xs**2/2
rh = Hs*sp.diff(P, Hs) - P
chk("energy of the driven push = (2p-1) K x^2/2", sp.simplify(rh/U - ((2*p-1) if not MUT else (2*p+1))) == 0)
print("   p=0 (constant drive): energy = -Kx^2/2; p=1/2: zero; p=1: only rescales G")
def hist(al, z):   # H/H0 with rho_push = OL E^al
    return brentq(lambda e: e*e - Om*(1+z)**3 - OL*e**al, 1e-3, 60)
def wbar(al):
    def w(z):
        om = Om*(1+z)**3/hist(al, z)**2
        return -1 + al/2*om/(1-al/2*(1-om))
    return w(0), quad(w, 0, 1)[0]
for al in (1., 1.2, 1.5):
    w0, wb = wbar(al); e = hist(al, 1.)
    print(f"   energy as H^{al}: H(z=1)/H0 {e:.3f}, a0 (square root of it) x{e**(al/2):.3f}, w today {w0:.3f}, mean to z=1 {wb:.3f}")
chk("the limiting case (energy as H, a0 as sqrt H) breaks H1 twice", hist(1., 1.)**.5 > 1.2 and wbar(1.)[1] > -.9)
print(f"   with the usual H(z=1)/H0 = {E(1):.3f}: a0 larger by at least x{E(1)**.5:.3f}")
kh = np.sqrt(8*np.pi/3)
print(f"   published linear state (push and energy both as H): a0(z=1) x{hist(1., 1.):.2f}; kappa if a0 = cH: {kh:.2f} / {kh*A2:.2f}")
b, q = sp.symbols("b q", positive=True)
f1 = M**2*R/2 + b*R**2
chk("curvature drive R x (= R^2 gravity): no growing empty state", sp.solve(sp.Eq(R*sp.diff(f1, R), 2*f1), R) == [])
fq = M**2*R/2 + b*R**(2*q)   # drive R^q x; empty state at b R^(2q-1) = M^2/(4(q-1)); stable if R f''/f' < 1
rat = sp.simplify((R*sp.diff(fq, R, 2)/sp.diff(fq, R)).subs(b, M**2/(4*(q-1))*R**(1-2*q)))
print("   drive R^q x: R f''/f' at the empty state =", rat, "; the state exists only for q > 1, is stable only below 1")
chk("curvature power drive never steady", sp.simplify(rat - q) == 0)

print("== 3 the cold part leans")
mean = Oc*1.27e11/1e18   # Msun/pc^3, critical density 1.27e11 Msun/Mpc^3 (H0 = 67.6)
for s_ in (1., .5):
    print(f"   x as density^{s_}: a0(z=1) x{8**s_:.2f}; at the Sun (0.01 Msun/pc^3 against mean {mean:.2e}) x{(0.01/mean)**s_:.2e}")
sm = np.log(1.2)/np.log(8)
print(f"   H1 asks a power below {sm:.4f}; then Sun against mean still x{(0.01/mean)**sm:.2f}")
bare = Oc + 2*OL; eps = 2*OL/bare; zb = (1/eps)**(1/3)-1
print(f"   linear lean, push = dark energy today: the cold part has given up {eps:.3f} of its bare weight; nothing left at z = {zb:.3f}")
print(f"   extra pull between cold pieces / gravity = {4*OL/(3*Oc**2):.1f} (m/H)^2, inside the reach 1/m")
chk("linear lean breaks before z = 1", 0 < zb < 1)
print("   total charge, one rigid x: x = coupling x cold density averaged over all space and time")
def av(ae):
    t = quad(lambda n: 1/E(np.exp(-n)-1), -15, np.log(ae), limit=200)[0]
    v = quad(lambda n: np.exp(3*n)/E(np.exp(-n)-1), -15, np.log(ae), limit=200)[0]
    return Oc*t/v
o = []
for ae in (1, 2, 5, 100):
    m = av(ae if not MUT else 1); o.append(m); rr = OL/m
    print(f"   history ends at a = {ae}: mean cold density {m:.3e} of critical; share of weight given up {2*rr/(1+2*rr):.4f}")
chk("the average, and with it the push, goes to zero if history never ends", o[-1] < 1e-4*o[0])
print("ALL PASS" if ok else "SOME FAILED"); sys.exit(0 if ok else 1)
