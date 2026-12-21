#!/usr/bin/env python3
"""SHO27: cold component and dark energy as two phases of one medium. 'python3 sho27.py MUTATE' runs the control that must fail."""
import sys, math
import numpy as np
from scipy.optimize import brentq, minimize_scalar
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
pi, ln = math.pi, math.log
OL, OB, R = 0.685, 0.0493, 5.41; OC = R*OB
LO, HI = 0.47, 0.71
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}; G_, C_, MPC = 6.6743e-11, 2.99792458e8, 3.0857e22
ok, trials = [], []
def chk(n, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + n)
def trial(i, k, note):
    trials.append((i, k))
    if isinstance(k, float):
        a = k*math.sqrt(OL); w = [f for f, v in (('canonical', k), ('alt', a)) if LO <= v <= HI]
        print(f'  trial {i}: kappa canonical {k:.4g}, alt {a:.4g}{"  IN WINDOW "+str(w) if w else "  outside"}. {note}')
    else: print(f'  trial {i}: {k}. {note}')
kap = lambda V: math.sqrt(8*pi/V)
Vof = lambda k: 8*pi/k**2
sgn = -1. if MUT else 1.                       # mutation: the law's term enters the pressure with the wrong sign
G2 = lambda x: sgn*2*(x - np.log1p(x))         # 2G for the adopted law
p = lambda x: x/(1+x)

print('== Round 1 ==')
print('A1 double well')
Xs = {k: brentq(lambda x: G2(x) - Vof(k), 1e-9, 1e7) if not MUT else float('nan') for k in (.1, .47, .5, .71, 1., 5.)}
print('   kappa -> X:', {k: round(v, 3) for k, v in Xs.items()})
chk('A1 every kappa has its X, X(1/2) = 54.278', abs(Xs[.5] - 54.278) < 1e-2)
chk('A1 law phase has the larger pressure only ABOVE X', G2(80.) - Vof(.5) > 0 > G2(30.) - Vof(.5))
chk('A1 at zero field the dust phase (P >= 0) always beats the law phase (P = -V)', all(G2(0.) - Vof(k) < 0 for k in Xs))
trial('A1', 'kappa free (V traded for X)', 'wrong side as well: the law would be on above X')

print('A2 liquid drops in the vacuum')
def mix(V, m0, nl, nbar):                      # volume fraction f of liquid; energy = m n - P with P = -V in both phases
    f = nbar/nl; return f*(m0*nl + V) + (1-f)*V, -V
for V in (10., 100.5, 1e4):
    e, P = mix(V, 3., 1e6, 40.); chk(f'A2 V = {V:g}: energy = V + m0 nbar, pressure = -V', abs(e - V - 120.) < 1e-6*e and P == -V)
print('   mean pressure does not depend on the mean charge, so the mixture has zero sound speed; expansion = constant + (1+z)^3')
trial('A2', 'kappa free, share free', 'V is common to both phases and drops out of the condition')

print('A3 exchange')
r = lambda z: (1+z)**3
print(f'   needed rho_c/rho_DE relative to today: z=1 {r(1):.0f}, z=1100 {r(1100):.2e}; equilibrium says 1')
chk('A3 constant ratio excluded by a factor 8 at z = 1', r(1) == 8)
trial('A3', 'no kappa', 'the condition holds no a0; a fixed ratio is not dust')

print('A4 one root')
W4 = lambda x, V: (V**1.5 + x**3)**(2/3)
c3 = lambda V: (W4(1e-2*V**.5, V) - V)/(1e-2*V**.5)**3
V4 = brentq(lambda V: c3(V) - 2/3, 1e-2, 1e2)
chk('A4 x^3 coefficient 2/3 needs V = 1', abs(V4 - 1) < 1e-5)
trial('A4', kap(V4), 'repeat of SHO19 C3')
W4p = lambda x: 2*x*x*(1+x**3)**(-1/3)
pull = lambda x: x - W4p(x)/2
xs = np.geomspace(1e-3, 1e3, 4000); print(f'   pull peaks at x = {xs[np.argmax(pull(xs))]:.3f} and then falls'); chk('A4 pull falls at strong field', pull(100.) < pull(1.))
print(f'   sound speed squared today of the root in m: {(OL/(OL+OC))**2:.2f} at the measured shares; CFG508 allows 7e-7')

print('A5 cold density in the scale')
for q in (1., .1, .01):
    a = lambda z: math.sqrt((OL + q*OC*(1+z)**3)/(OL + q*OC)); print(f'   weight {q}: a0(z=1)/a0(0) = {a(1):.2f}, a0(z=2.33)/a0(0) = {a(2.33):.2f}, at 1e5 times the mean density {math.sqrt((OL+q*OC*1e5)/(OL+q*OC)):.0f}')
trial('A5', 'kappa free (q1, q2)', 'a0 would change with place and epoch')

print('A6 vacuum at a spinodal')
# stable branch: e(n) = ms n + c (n-1)^3/6 ; c>0 stable for n>1 (m >= ms), c<0 stable for n<1 (m <= ms)
def P3(c, d, stable=True):
    s = (1 if c > 0 else -1)*(1 if stable else -1); n = 1 + s*math.sqrt(2*d/c); return n*d - c*(n-1)**3/6
for c in (2., -2.):
    d = 1e-4*(1 if c > 0 else -1); co = (P3(c, d) - d)/abs(d)**1.5; cu = (P3(c, d, False) - d)/abs(d)**1.5
    print(f'   e\'\'\' = {c:+}: 3/2-power coefficient: stable {co:+.4f}, unstable {cu:+.4f}; linear term {'+' if d>0 else '-'}; the law needs linear +, 3/2-power -')
    chk(f'A6 e\'\'\' = {c:+}: the stable branch has the wrong relative sign', co > 0 > cu)
Y = np.linspace(0, 100, 2001); h = G2(np.sqrt(Y)); dd = np.diff(h, 2)
chk('A6 the law as a function of Y is concave (a stable medium is convex)', dd.max() < 0)
trial('A6', 'no stable solution', 'any P(m + bY) with dn/dm >= 0 is convex in Y')
print('== Round 2 ==')
Wall = lambda u: u - math.log1p(u) - u*u/(2*(1+u)**2)
print('B1 the wall sits where the cosmic share of the cold component is used up')
u = 1/R; trial('B1a', kap(abs(G2(u))), f'relation kappa^2 = 4 pi/[X - ln(1+X)], X = 1/5.41 = {u:.4f}, equal field')
trial('B1b', kap(2*Wall(u)), 'same X, equal flux')
Rn = 1/Xs[.5] if not MUT else float('nan'); print(f'   read backwards: kappa = 1/2 would need a share of {Rn:.4f}, not 5.41')
for rr in (5.0, 6.0): print(f'   share {rr}: kappa {kap(2*(1/rr - math.log1p(1/rr))):.1f}')
print('B2 liquid that does not feel the law')
ms = lambda x, V, m0=3., nl=1e6: brentq(lambda m: (-V + nl*(m-m0)) - (-V + G2(x)), -1e3, 1e3)
chk('B2 the coexistence rate m*(x) does not depend on V', abs(ms(10., 1.) - ms(10., 1e4)) < 1e-9)
print(f'   m*(10) - m0 = {ms(10.,1.)-3:.3e} = 2G/n_l'); trial('B2', 'kappa free', 'V common to both phases')
print('B3 exchange that stops'); zf = (OL/OC)**(1/3) - 1
print(f'   rho_c = rho_DE at z_f = {zf:.2f}; before that there would be no dust-like component at all'); trial('B3', 'no kappa', 'z_f replaces the share; the CMB needs dust at z = 1100')
print('B4 family of roots')
def pk(x, V, k):
    W = (V**k + (2*k/3)*V**(k-1)*x**3 + x**(2*k))**(1/k); return x - W**(1-k)*(2*V**(k-1)*x*x + 2*x**(2*k-1))/2
xs = np.geomspace(1e-3, 1e4, 3000); good = 0
for k in (1.6, 2., 2.5, 3., 4., 6.):
    row = []
    for V in (.1, 1., 10., 50., 110.):
        q = pk(xs, V, k); row.append('push' if q.min() < -1e-6 else ('falls' if q[-1] < .9*q.max() else 'ok')); good += row[-1] == 'ok'
    print(f'   k = {k}: V = .1, 1, 10, 50, 110: {row}')
chk('B4 no member is free of a push and of a falling pull', good == 0)
trial('B4', 'kappa free (k, V)', 'V no longer fixed, and every member is unhealthy')
print('B5 scale set by the liquid density')
for z in (1100, 3400, 1e6): print(f'   liquid must be denser than rho_c(z={z:g}): rho_l/rho_DE > {OC/OL*(1+z)**3:.1e}, so sqrt(q) < {.71/math.sqrt(OC/OL*(1+z)**3):.1e} for kappa 0.71')
trial('B5', 'kappa free (q, rho_l)', 'one more ratio, and a tiny coefficient')
print('B6 one equation of state P(m + b|A|)')
d = np.geomspace(1e-6, 1e4, 500); n = 2*p(d)*sgn
chk('B6 density never falls and never passes its ceiling', np.all(np.diff(n) > 0) and n.max() < 2)
chk('B6 at rest it gives the law: P = -V + 2G', abs(np.interp(5., d, n)/2 - p(5.)) < 1e-3)
chk('B6 small d: P + V = d^2, the K(Q) form', abs(G2(1e-3)/1e-6 - 1) < 1e-3)
for f, a in A0.items():
    muK = 1e9/MPC; rmax = a*muK/(4*pi*G_); H0 = 67.4e3/MPC; rc = OC*3*H0**2/(8*pi*G_)
    zc = (rmax/rc)**(1/3) - 1; x0 = math.sqrt(rc/rmax)
    print(f'   {f}: mu_K = 1e9/Mpc gives b = 1/(c^2 mu_K), largest density {rmax:.2e} kg/m^3 = {rmax/rc:.1e} rho_c, reached at z = {zc:.0f}; mu > 0 needs x > {x0:.1e} at the mean density, x > {x0*1e3:.1e} at 1e6 times it')
    print(f'      density above rho_c(z = 1e6) needs mu_K > {1e9*(1e6/zc)**3:.1e}/Mpc')
xc = 1e-4; chk('B6 with cold density xc: mu = 1 - p(x+xc)/x > 0 only if x^2 > xc(1-x)', all(((1 - p(x+xc)/x) > 0) == (x*x > xc*(1-x)) for x in (1e-3, 5e-3, 9e-3, 1.1e-2, .1, 1.)))
trial('B6', 'kappa free, share free', 'V is still an additive constant; smooth, so no coexistence')
print('== Round 3 ==')
E0 = lambda w: -w - np.log1p(-w)
print('C1 the law phase as a false vacuum over a dense phase of zero energy')
def depth(al, k):                              # V = 2 max over w of (alpha/k) w^k - E0, dense phase only
    t = np.linspace(1e-6, 60, 60001); w = -np.expm1(-t)        # w = 1 - e^-t, E0 = t - w
    return 2*np.max(al/k*w**k - (t - w))
def spin(al, k):                               # first zero of E'' = 1/(1-w)^2 - alpha (k-1) w^(k-2)
    w = np.linspace(1e-6, 1-1e-6, 400001); f = 1/(1-w)**2 - al*(k-1)*w**(k-2); i = np.argmax(f < 0)
    if not f[i] < 0: return None
    ws = w[i]; return ws, ws/(1-ws) - al*ws**(k-1)
tab = {}
for kk in (.47, .5, .71):
    for k in (4, 16, 64, 256, 1024):
        al = brentq(lambda a: depth(a, k) - Vof(kk), 1e-3, 1e6); ws, xs_ = spin(al, k); tab[kk, k] = xs_
        print(f'   kappa {kk}, k = {k}: alpha = {al:.1f}, law phase ends at w = {ws:.3f}, x = {xs_:.2f} a0')
chk('C1 every kappa has a depth, and the end of the law phase moves with k', all(tab[kk, 4] < tab[kk, 1024] for kk in (.47, .5, .71)))
chk('C1 right sign (V > 0) with a rising pull up to the end', all(v > 0 for v in tab.values()))
trial('C1', 'kappa free (alpha, k)', 'V is the depth of a second well put in by hand; the law phase is only metastable')
print('C2 dense phase with zero intercept')
c2 = [G2(x) - 2*w*x for x in (.1, 1., 10., 54.) for w in (p(x), .5*(1+p(x)), 1.)]
chk('C2 V <= 0 in every case', max(c2) < 0); trial('C2', 'no kappa', f'V between {min(c2):.1f} and {max(c2):.4f}: WRONG-SIGN')
print('C3 zero pressure at the critical point')
al = 16/3; w = .5; xc3 = w/(1-w) - al*w**3; E3 = float(E0(w)) - al/4*w**4; V3 = sgn*2*(w*xc3 - E3)
w_ = np.linspace(.01, .99, 99); chk('C3 alpha = 16/3 is where the loop first appears, at w = 1/2', abs(np.min(1/((1-w_)**2*w_**2)/3) - al) < 1e-9)
print(f'   x_c = {xc3:.4f}'); trial('C3', kap(abs(V3)), 'fixed value; the law is already bent at x = 1/3')
print('C4 share as a filling'); trial('C4', kap(abs(G2(R))), 'relation kappa^2 = 4 pi/[R - ln(1+R)]')
print('C5 mean cold density equal to the unit a0^2/(8 pi G c^2)'); trial('C5', math.sqrt(8*pi*OC/OL), 'relation kappa^2 = 8 pi R Omega_b/Omega_DE; holds at one epoch only')
print('== The two fitted numbers ==')
for f, k in (('canonical', .5), ('alt', .5/math.sqrt(OL))):
    xx = brentq(lambda x: abs(G2(x)) - Vof(k), 1e-6, 1e6)
    print(f'   kappa = 1/2 on the {f} footing: X = {xx:.2f}; X = 1/R needs R = {1/xx:.4f}, X = R needs R = {xx:.2f}; C5 needs R = {k*k*OL/OB/(8*pi):.4f}; measured 5.41')
val = [k for _, k in trials if isinstance(k, float)]
hit = [k for k in val if LO <= k <= HI or LO <= k*math.sqrt(OL) <= HI]
chk('no fixed value lies in the window on either footing', not hit)
print(f'   {len(val)} fixed values; chance of at least one in the window by luck: {1-(6/7)**len(val):.2f}')
print(f'== {sum(ok)} of {len(ok)} pass; trials {len(trials)} ==')
sys.exit(0 if all(ok) else 1)
