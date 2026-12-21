#!/usr/bin/env python3
"""SHO34: does a principle say what empty space weighs? 'python3 sho34.py MUTATE' runs the control that must fail."""
import sys, math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
pi = math.pi
G, c, hb = 6.6743e-11, 2.99792458e8, 1.054571817e-34
Mpc = 3.0856776e22; H0 = 67.4e3/Mpc; OM, OL = 0.3153, 0.6847; Msun = 1.98841e30; kpc = Mpc/1e3
rc = 3*H0**2/(8*pi*G); A0C = .5*c*math.sqrt(G*OL*rc); A0A = .5*c*math.sqrt(G*rc)
AM = 0.59/.5*A0C                                      # measured a0 of the record (kappa 0.59 +- 0.12, canonical)
res, trials = [], []
def chk(n, ok): res.append(bool(ok)); print(('PASS ' if ok else 'FAIL ') + n, flush=True)
def trial(i, V=None, note=''):
    trials.append(i)
    if V is None: print(f'  trial {i}: {note}'); return
    if V <= 0: print(f'  trial {i}: V = {V:.4g} <= 0, no kappa. {note}'); return
    k = math.sqrt(8*pi/V); a = k*math.sqrt(OL); w = [n for n, v in (('canonical', k), ('alt', a)) if .47 <= v <= .71]
    print(f'  trial {i}: V = {V:.4g}, kappa canonical {k:.4g}, alt {a:.4g}{"  IN WINDOW " + str(w) if w else "  outside"}. {note}', flush=True)
p = lambda x: x/(1+x)
P = lambda x: x - np.log1p(x) if x > 1e-4 else x*x/2 - x**3/3
print(f'a0 canonical {A0C:.4g}, alt {A0A:.4g}, measured {AM:.4g} m/s^2')

print('\n== K206 checked on an independent path ==')
# linear theory: BBKS spectrum, sigma8 = 0.811; variance of the peculiar Newtonian field
h = .674; ns = .965; Gam = OM*h
def T(k):
    q = k/Gam; return math.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
Pk = lambda k: k**ns*T(k)**2
def W(y): return 3*(math.sin(y)-y*math.cos(y))/y**3 if y > 1e-2 else 1-y*y/10
s8 = quad(lambda l: math.exp(3*l)*Pk(math.exp(l))*W(8*math.exp(l))**2/(2*pi*pi), -9, 3, limit=400)[0]
Am = .811**2/s8
I0 = quad(lambda l: math.exp(l)*Am*Pk(math.exp(l))/(2*pi*pi), -9, 4, limit=400)[0]     # Int P dk/(2 pi^2), (Mpc/h)^2
yN = 1.5*OM*H0**2*math.sqrt(I0)*(Mpc/h)
vr = math.sqrt(I0)*100e3*OM**.55
print(f'  rms peculiar field {yN:.3g} m/s^2 = {yN/A0C:.4f} a0 (canonical), linear rms speed {vr/1e3:.0f} km/s')
def maxw(f, s):
    s1 = s/math.sqrt(3); return quad(lambda t: f(s1*t)*math.sqrt(2/pi)*t*t*math.exp(-t*t/2), 0, 12, limit=200)[0]
xN = lambda y: (y+math.sqrt(y*y+4*y))/2                # adopted law: total pull from Newtonian pull
V12 = 8*pi/.25
out = {}
for nm, a0 in (('canonical', A0C), ('alt', A0A)):
    a = maxw(lambda y: 2*P(xN(y)), yN/a0); b = maxw(lambda y: 2*P(y), yN/a0)
    out[nm] = a; print(f'  {nm}: 2<P> = {a:.3g} if the field is a source for the law, {b:.3g} if it is already the total pull; needed {V12:.1f}: short by 10^{math.log10(V12/a):.1f} to 10^{math.log10(V12/b):.1f}')
rhom = OM*rc
hal = 4*pi*G*rhom*1*Mpc/A0C                            # 2P < x^2; x^2 = G M/(r^2 a0) out to 1 Mpc around all matter
print(f'  upper estimate with all matter in galaxies, field followed to 1 Mpc: 2<P> < {hal:.2g}, short by 10^{math.log10(V12/hal):.1f}')
chk('K206: the law term alone is short by about five orders (3.5 to 7 over all brackets)', 3.5 < math.log10(V12/out['canonical']) < 7 and 3.5 < math.log10(V12/hal) < 7)
mt = 8*pi*G*rhom*c*c/A0C**2
print(f'  the matter term it left out: m = 8 pi G rho_m c^2/a0^2 = {mt:.1f} today')
chk('the matter term m/4 is more than 1e3 times the law term', mt/4/out['canonical'] > 1e3)

print('\n== Round 1, A ==')
E = lambda a, om=OM: math.sqrt(om/a**3 + 1-om)
def avgm(aT, om=OM):                                   # <rho_m>/rho_crit0, spacetime average from the start to scale factor aT
    t = quad(lambda a: 1/(a*E(a, om)), 0, 1, limit=300)[0]
    if aT > 1: t += quad(lambda l: 1/E(math.exp(l), om), 0, math.log(aT), limit=300)[0]
    v = quad(lambda s: (s*aT)**2*aT/E(s*aT, om), 0, 1, limit=300)[0]
    return om*t/v
for aT in (1, 2, 5, 20): print(f'  <rho_m>/rho_crit up to a = {aT}: {avgm(aT):.4g}')
S1 = -1. if not MUT else 1.                           # mutation: the trace of pressureless matter gets the wrong sign
conv = 8*pi*G*rc*c*c/AM**2                             # rho/rho_crit -> V at the measured a0
lawKP = maxw(lambda y: 2*P(xN(y)) - xN(y)*p(xN(y))/2, yN/AM); lawCR = maxw(lambda y: 2*P(xN(y)) - xN(y)*p(xN(y)), yN/AM)
VA1 = lawKP + S1*avgm(1)/4*conv; VA2 = lawCR + S1*avgm(1)/2*conv
trial('A1', VA1, f'law part {lawKP:.2g}, matter part {S1*avgm(1)/4*conv:.3g}, history ends today')
trial('A2', VA2, f'L_m = 0; law part {lawCR:.2g}, matter part {S1*avgm(1)/2*conv:.3g}')
chk('A1 and A2 give negative dark energy', VA1 < 0 and VA2 < 0)
trial('A3', maxw(lambda y: 2*P(xN(y)), yN/AM), 'law alone')
xs = G*Msun/6.957e8**2/AM
num = quad(lambda w: 2*P(xs*w*w), 0, 1, limit=400)[0]  # w = r_s/r; weight x^2 r^2 dr = dw
trial('A4', num, f'one Sun-like star outside its surface, x = {xs:.2g} there; denser stars give more')
for nm, v, R0, R in (('dwarf 30 km/s', 30e3, .5, 30), ('large galaxy 200 km/s', 200e3, 1, 200), ('cluster 1400 km/s', 1400e3, 20, 2000)):
    f = quad(lambda r: 2*P(v*v/(r*kpc)/AM), R0, R, limit=300)[0]/(R-R0); trial('A5 '+nm, f, 'cold mass growing as r; depends on the object')
def patch(hf):                                         # u = sin t : average with weight 3u^2 du
    F = lambda V: quad(lambda t: 3*math.sin(t)**2*math.cos(t)*hf(math.sqrt(V/3)*math.tan(t)), 0, pi/2, limit=400)[0] - V
    Vs = np.logspace(-6, 1.5, 120); f = [F(v) for v in Vs]
    return [brentq(F, Vs[i], Vs[i+1]) for i in range(len(Vs)-1) if f[i]*f[i+1] < 0]
r6 = patch(lambda x: 2*P(x)); print('  A6 roots', r6)
for v in r6: trial('A6', v, 'horizon volume, static-patch observers; V = 0 also solves it')
if not r6: trial('A6', 0., 'only V = 0')
chk('A6 obeys the bound V < 16/3 (kappa > 2.17)', all(v < 16/3 for v in r6))
def a7(V0): return math.exp(brentq(lambda la: maxw(lambda y: 2*P(xN(y)) - xN(y)*p(xN(y)), yN/math.exp(la)) - V0, math.log(1e-16), math.log(1e-10)))
for V0 in (50, 100): print(f'  A7: V = {V0} put in, the constraint gives a0 = {a7(V0):.2g} m/s^2 (measured {AM:.2g})')
trial('A7', None, 'V is an input, a0 comes out far too small: free')
trial('A8', None, 'free flux ratio (repeat of K279, K303)')
print(f'  A9: size of the A2 matter part at a = 20, 1e3: {avgm(20)/2*conv:.2g}, {avgm(1e3)/2*conv:.2g}')
trial('A9', 0., 'whole future')
chk('A9: the averages fall towards zero', avgm(1e3) < 1e-6)

print('\n== Round 1, B ==')
aP = math.sqrt(c**7/(hb*G)); LP = math.log(aP/A0C); MP = 1.220890e28/math.sqrt(8*pi)            # reduced Planck mass, eV
eV = 1.602176634e-19
a0eV = AM*hb/c/eV; rho4 = (OL*rc*c*c*(hb*c)**3/eV**4)**.25
print(f'  ln(a_Planck/a0) = {LP:.2f}; rho_DE^(1/4) = {rho4*1e3:.3f} meV; sqrt(a0 M_P) = {math.sqrt(a0eV*MP)*1e3:.3f} meV; ratio^4 = V = {(rho4/math.sqrt(a0eV*MP))**4:.1f}')
chk('the measured V from the particle-physics units agrees with 8 pi/0.59^2', abs((rho4/math.sqrt(a0eV*MP))**4/(8*pi/.59**2)-1) < .01)
rng = np.random.default_rng(1); worst = -9
for _ in range(200):                                   # B1: random H0 + X O, lowest eigenvalue, second difference in X
    n = 6; A = rng.normal(size=(n, n)); B = rng.normal(size=(n, n)); A = A+A.T; B = B@B.T
    e = [np.linalg.eigvalsh(A+X*B)[0] for X in (.5, .6, .7)]; worst = max(worst, e[0]-2*e[1]+e[2])
print(f'  B1: largest second difference of the ground energy in X over 200 random systems: {worst:.2e}')
chk('B1: ground energy bends downward in X, mu cannot rise', worst < 1e-10)
trial('B1', None, 'no law (mu falls), and the energy is negative')
B, u0 = .3, .2; ch = math.exp(-u0/B-.25); U = lambda x: x**4*(u0+B*math.log(x)); d2 = (U(ch*1.001)-2*U(ch)+U(ch*.999))/(ch*.001)**2
chk("B2: at the stationary point U = -B chi^4/4 and U'' = 4 B chi^2", abs(U(ch)+B*ch**4/4) < 1e-12 and abs(d2/(4*B*ch**2)-1) < 1e-4)
trial('B2', None, 'V < 0 at a stable point: wrong sign')
trial('B3', 1., f'alpha = c_rho = 1; kappa = 5.01 alpha^3/sqrt(c_rho); 1/2 needs alpha = {(.25/8/pi)**(1/6):.3f} at c_rho = 1: free')
VB4 = math.log(MP/a0eV)/(64*pi*pi)                    # m^2 = a0 M_P, so ln(M_P^2/m^2) = ln(M_P/a0)
trial('B4', VB4, f'xi = 1; the window needs xi near {V12/VB4:.0f}: free')
trial('B5', LP, 'b = 1, known from SHO26, a repeat; b free')
S = 3*c**5/(8*hb*G*G*OL*rc); print(f'  horizon entropy (dark energy only) {S:.3g}, ln S = {math.log(S):.2f}')
trial('B6', math.log(S), f'no action; a log term in S changes the energy only by about ln S/S = {math.log(S)/S:.1g}')
aL = rho4*eV/(hb*c)*c*c; print(f'  B7: response at {aL:.2g} m/s^2 = {aL/AM:.1g} a0')
trial('B7', None, 'an order-one coupling makes the scale Lam, not Lam^2/M_P: no law')
chk('B7: too large by more than 1e30', aL/AM > 1e30)
print('\n== Rounds 2 to 4 ==')
def solve_om(aT): return brentq(lambda o: (1-o) - avgm(aT, o)/2, .02, .999)     # flat universe, Lambda = <rho_m>/2, history ends at aT
kapA = lambda r: AM/(c*math.sqrt(G*r*rc))
o1 = solve_om(1); trial('R1', (1-o1)*conv, f'own solution Omega_Lambda = {1-o1:.3f} (observed {OL}); a0 does not enter Lambda, kappa is the measured a0 divided by it')
wB = .0493/.3153
trial('R2', (wB-.5)*avgm(1)*conv, 'baryons as particles, cold dark energy as a field fluid')
chk('R2: negative again', wB < .5)
def rar_pair():                                       # x(y), p(y) for nu = 1/(1-exp(-sqrt y)); P as a function of x
    y = np.logspace(-10, 5, 60001); q = y/np.expm1(np.sqrt(y)); top = np.argmax(q); q2 = q.copy(); q2[top:] = q[top]    # held at its top: a pull that never falls
    x = y+q2; PP = np.concatenate([[0], np.cumsum(.5*(q2[1:]+q2[:-1])*np.diff(x))])+x[0]**2/2
    return lambda z: 2*(np.interp(z, x, PP) if z < x[-1] else PP[-1]+q2[-1]*(z-x[-1]))
for v in patch(rar_pair()): trial('R3', v, 'RAR kernel, pull held at its largest value')
r4 = patch(lambda x: 2*P(x)-x*p(x)/2)
for v in r4: trial('R4', v, 'trace combination')
if not r4: trial('R4', 0., 'only V = 0')
trial('R5', 216., 'c_rho = 1; c_rho is a number of the hidden sector, not known')
trial('R6', None, 'a law is allowed if the bare term is cancelled exactly at zero field; energy at zero field and level are two numbers of the sector')
for aT in (.8, 1.2, 1.5, 2.): o = solve_om(aT); trial(f'R7 a_end {aT}', (1-o)*conv, f'own Omega_Lambda = {1-o:.3f}, H0 held')
print('  R8: C = -V + 2<P>, so for kappa 0.1, 0.5, 5: C =', [round(-8*pi/k**2, 2) for k in (.1, .5, 5)])
trial('R8', None, 'every kappa: free')
def two(u0, B, D):
    r = np.roots([4*D, 4*B+2*D, 4*u0+B]); o = []
    for L in r[np.isreal(r)].real:
        u, u1, u2 = u0+B*L+D*L*L, B+2*D*L, 2*D
        o.append((u, 12*u+7*u1+u2))
    return o
print('  R9: (U, U\'\')/chi^4 at the stationary points:', [tuple(round(z, 4) for z in t) for q in ((.1, -.4, 1.), (.1, -.4, .5)) for t in two(*q)])
pts = [(u, w, q[2]) for q in ((.1, -.4, 1.), (.1, -.4, .5)) for u, w in two(*q)]
chk('R9: at a stationary point, stable means D > 8 U/chi^4; stable points with V > 0 exist', all((w > 0) == (d > 8*u) for u, w, d in pts) and any(u > 0 and w > 0 for u, w, d in pts))
trial('R9', None, 'V > 0 possible, size set by couplings of equal order: free, and the loop series is not under control')
trial('R10', None, 'sign right; V = c_rho/alpha^6 free; any other breaking of supersymmetry above a meV swamps it')
print(f'  R11: V in 50 to 114 needs a level of at least {math.sqrt(3*50/16):.2f} a0'); trial('R11', None, 'needs a level above 3 a0')
lamb = np.array([.3, 1.2, .1]); w = np.array([.2, .5, .3]); K = 7.3; e1 = lamb-(w*lamb).sum(); e2 = (lamb+K)-(w*(lamb+K)).sum()
chk('R12: a constant added to the averaged trace drops out', np.allclose(e1, e2)); trial('R12', None, 'the hidden energy drops out: A1 and B exclude each other')
print(f'  R13: V = b ln: d ln(kappa)/d ln H = {1/(2*LP):.4f}; from redshift 2 to 0, H falls by {E(1/3):.2f}: kappa moves by {math.log(E(1/3))/(2*LP)*100:.2f} per cent')
trial('R13', None, 'small drift, allowed; b still free')
print(f'\ntrials: {len(trials)}'); print(f'{sum(res)} of {len(res)} checks pass'); sys.exit(0 if all(res) else 1)
