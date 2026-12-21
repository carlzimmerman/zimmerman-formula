"""SHO26: checks behind the review of SHO13 and SHO19. First argument MUTATE flips the sign of dJ/dx (must fail)."""
import sys, math, random
sys.dont_write_bytecode = True
sys.path.insert(0, '../SHO19_gap_map')
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
SG = 1 if MUT else -1                    # dj/dx = SG * 2 p
res = []
def check(name, ok, note=''):
    res.append(bool(ok)); print(('PASS ' if ok else 'FAIL ') + name + (f'  | {note}' if note else ''))
print('MUTATE RUN (sign of dJ/dx flipped)' if MUT else 'NORMAL RUN')
OL = 0.6847; FAC = math.sqrt(OL)
kap = lambda V: math.sqrt(8*math.pi/V) if V > 0 else None

print('\n== 1. Own derivation: stress of the J part ==')
def num_EL(p, dp, j0, x0):               # numeric j, j', j''
    P = quad(p, 0, x0)[0]; J0 = j0 + SG*2*P; J1 = SG*2*p(x0); J2 = SG*2*dp(x0)
    # rho = -[ -j + x j' ] + d/dz( -j' ) with j' constant along the uniform field  ->  j - x j'
    return J0 - x0*J1
p_s = lambda t: t/(1+t); dp_s = lambda t: 1/(1+t)**2
j0 = 3.0; x0 = 2.7; P0 = quad(p_s, 0, x0)[0]
check('1a energy density of a uniform field = j + 2xp (j0 - 2P + 2xp)', abs(num_EL(p_s, dp_s, j0, x0) - (j0 - 2*P0 + 2*x0*p_s(x0))) < 1e-10)
# finite-difference check of the lapse variation itself, free lapse on a grid, no use of the formula
def action(Nv, dz):
    Nm = .5*(Nv[1:]+Nv[:-1]); xl = np.abs(np.diff(Nv)/dz)/Nm
    Pn = xl - np.log1p(xl)
    return -np.sum(Nm*(j0 + SG*2*Pn))*dz
z = np.linspace(0, .4, 401); dz = z[1]-z[0]; Nv = np.exp(x0*z); i = 200; e = 1e-5
up, dn = Nv.copy(), Nv.copy(); up[i] += e; dn[i] -= e
rho_fd = -(action(up, dz)-action(dn, dz))/(2*e*dz)
check('1b same by brute variation of a lapse on a grid', abs(rho_fd - (j0 - 2*P0 + 2*x0*p_s(x0))) < 1e-3, f'{rho_fd:.5f} against {j0-2*P0+2*x0*p_s(x0):.5f}')
# spatial metric: P_along = 2 d/dh_zz (-sqrt h j(x/sqrt h)); P_across = -j
f = lambda h: -math.sqrt(h)*(j0 + SG*2*(x0/math.sqrt(h) - math.log1p(x0/math.sqrt(h))))
Pa = 2*(f(1+1e-6)-f(1-1e-6))/2e-6
check('1c pressure along the field = -(energy density)', abs(Pa + (j0 - 2*P0 + 2*x0*p_s(x0))) < 1e-6, f'{Pa:.5f}')

print('\n== 2. What each zero gives, laws whose pull rises to a level ==')
def lawQ(q):
    A = (q+1)/(2*q); return A, (lambda t: A*(1-(1+t/(A*q))**(-q))), (lambda t: (1+t/(A*q))**(-q-1))
def run(q):
    A, p, dp = lawQ(q)
    xp = quad(lambda t: t*dp(t), 0, 1, limit=200)[0] + quad(lambda t: t*dp(t), 1, np.inf, limit=500)[0]
    return A, xp
for q in (1.5, 2, 3):
    A, xp = run(q); D = A*A*q/(q-1)
    check(f'2a law q={q}: Int x p\' = missing area D', abs(xp-D) < 1e-4, f'level {A:.3f}, energy zero gives V = {SG*2*D:.3f}')
    # energy density at large x with V = -2D must go to zero
    _, p, _ = lawQ(q); X1 = 1e7
    G = A*X1 - A*A*q/(q-1)*(1-(1+X1/(A*q))**(1-q)); en = -2*D + SG*2*G + 2*X1*p(X1)
    check(f'2b law q={q}: V = -2D makes the energy density vanish at strong field', abs(en) < 2e-2, f'{en:.2e}')
    print(f'      plain zero of j (no subtraction): V = +infinity; at x = 1e7 it would be {2*G:.3g}')
    print(f'      j + 2xp - n p^2 at strong field: V = n A^2 - 2D = {-2*D:.3f}, {A*A-2*D:.3f}, {2*A*A-2*D:.3f}, {3*A*A-2*D:.3f} for n = 0, 1, 2, 3')
# finite positive value for n = 2
xp = quad(lambda t: t*(1-2*t), 0, .5)[0]; V8 = 2/16 - 2*xp
check('2c n = 2 can be positive: p = x - x^2 up to 1/2, then level 1/4', abs(V8-1/24) < 1e-12, f'V = 1/24, kappa = {kap(V8):.1f}: far outside')
check('2d n = 2 needs a level above 6.3 a0 for kappa <= 0.63 (V <= A^2)', math.sqrt(8*math.pi)/.63 > 6.3 and math.sqrt(8*math.pi)/.63 > 7.9, f'level needed >= {math.sqrt(8*math.pi)/.63:.2f}')
# energy at equal source, whole system
h = 1e-5; F = lambda t: SG*2*quad(p_s, 0, t)[0] + p_s(t)**2
d6 = (F(x0+h)-F(x0-h))/(2*h)
check('2e excess energy over Newton at equal source, j + p^2, FALLS with field (-2p dy/dx)', abs(d6 + 2*p_s(x0)*(1-dp_s(x0))) < 1e-6, 'so its zero gives V = +2 Int p dy = +infinity, not a negative V')

print('\n== 3. The zero SHO13 does not list: rising pull, level, INFINITE missing area ==')
print('   law q < 1: level A = (q+1)/(2q), A - p falls as x^-q. Remove the level term and the pure power x^(1-q), as SHO13 removes the level term (and the log at q = 1).')
for q in (.25, .5, .75, .9):
    A, p, dp = lawQ(q); V = (q+1)**2/(2*q*(1-q)); vals = []
    for X1 in (1e8, 1e12):
        import mpmath as mp
        mp.mp.dps = 50; qm = mp.mpf(q); Am = (qm+1)/(2*qm); Xm = mp.mpf(X1)
        G = Am*Xm - Am**2*qm/(1-qm)*((1+Xm/(Am*qm))**(1-qm)-1)
        C = Am**2*qm/(1-qm)*(Am*qm)**(qm-1)
        vals.append(float(V + SG*2*G + 2*Am*Xm - 2*C*Xm**(1-qm)))
    check(f'3a q={q}: pull rises, mu = x at low field, V = (q+1)^2/(2q(1-q)) > 0 makes the finite part vanish', V > 0 and abs(vals[1]) < abs(vals[0]) + 1e-12 and abs(vals[1]) < 5e-2, f'V = {V:.3f}, kappa = {kap(V):.3f}, remainder {vals[0]:.1e} then {vals[1]:.1e}')
Vq = lambda q: (q+1)**2/(2*q*(1-q))
qs = {kk: brentq(lambda q: Vq(q)-8*math.pi/kk**2, .4, 1-1e-9) for kk in (.45, .5, .63)}
check('3b kappa stays free: every kappa below sqrt(2 pi) = 2.51 has a q; adopted law q = 1 sits on the pole', abs(min(Vq(q) for q in np.linspace(.01, .99, 9801)) - 4) < 1e-3, 'q for kappa 0.45, 0.50, 0.63: ' + ', '.join(f'{v:.4f}' for v in qs.values()))

print('\n== 4. The mass density the uniform field leaves out ==')
GM = 1.327e20; a0 = 9.98e-11; c = 2.998e8
for xs in (1, 54.3, 1e4):
    y = xs - p_s(xs); r = math.sqrt(GM/(y*a0)); ph = 2*(2*p_s(xs)/r)*c*c/a0
    print(f'   one solar mass, x = {xs:g}: 2 div p is up to about {ph:.1e} in the units of V (V = 100 for kappa = 1/2)')

print('\n== 5. SHO19: closest candidate and the size condition ==')
y_ = lambda t: brentq(lambda yy: yy/(1-math.exp(-math.sqrt(yy)))-t, 1e-14, t)
Fs = lambda t: 2*quad(y_, 0, t, limit=200)[0]
s0 = brentq(lambda t: t*t + Fs(t) - 2*t*y_(t), 3, 12)
check('5a M3a recomputed: s, kappa canonical, alt', abs(s0-6.633) < 2e-3, f's = {s0:.3f}, {kap(s0*s0):.3f} / {kap(s0*s0)*FAC:.3f}')
print(f'   size: kappa 0.47 to 0.71 is V = {8*math.pi/.71**2:.1f} to {8*math.pi/.47**2:.1f} canonical, but {8*math.pi*OL/.71**2:.1f} to {8*math.pi*OL/.47**2:.1f} if the window is read on alt')
aP = 5.5608e51
print(f'   hbar inside a logarithm: ln(Planck acceleration / a0) = {math.log(aP/a0):.1f}; as V it gives kappa = {kap(math.log(aP/a0)):.3f}. Order-one numbers from hbar are possible (example only, no mechanism)')

print('\n== 6. SHO19: random sample of the register ==')
import regmap
rows = regmap.load(); sm = random.Random(20261221).sample(rows, 40)
WRONG = {'K110': 'given M (wrong value); its kappa 0.557 is inside; it fell on a chosen radius and a menu (C)',
 'K200': 'given B (no root); the report finds a definite boundary at 0 and that its "kappa" is not this kappa',
 'K458': 'given M; the report builds it as Z(1/2)/sqrt 2, so 1/2 is put in (P)'}
DOUBT = {'K192': 'given N; it reports three failed constructions', 'K699': 'given N; closes a model by a wrong-sign kinetic term (U)',
 'K768': 'given N; it is a zero-mode result (Z)', 'K789': 'given N; it is a no-selection result (F)', 'K240': 'given U; first reason in the report is that nothing selects the number (F)'}
REPORT10 = ['K110','K200','K240','K272','K281','K458','K516','K535','K595','K674']
ids = [r['kid'] for r in sm]; print('   seed 20261221: ' + ' '.join(ids))
for kk, v in WRONG.items(): print('   WRONG', kk, v)
for kk, v in DOUBT.items(): print('   DOUBTFUL', kk, v)
check('6a every judged row is in the sample', all(kk in ids for kk in list(WRONG)+list(DOUBT)+REPORT10))
att = sum(regmap.classify(r) != 'N' for r in sm)
print(f'   wrong {len(WRONG)} of 40 = {len(WRONG)/40:.1%}; with doubtful {len(WRONG)+len(DOUBT)} of 40 = {(len(WRONG)+len(DOUBT))/40:.1%}; attempts in the sample {att}')
print(f'   against the original report (10 rows): wrong {sum(k in WRONG for k in REPORT10)}, doubtful {sum(k in DOUBT for k in REPORT10)}')
aud = [r for r in rows if r['cls'] == 'audit']; import re
hid = [r['kid'] for r in aud if re.search(r'closure|nonselection|no selection|obstruction', r['verdict'], re.I)]
print(f'   rows of class audit ({len(aud)}) all go to N by rule; {len(hid)} of them say closure, obstruction or nonselection')

print('\n== 7. Old kills against the present value ==')
k15, e15 = .533, .087
S = math.sqrt(8*math.pi/3)
print(f'   SHO15 canonical 0.533 +- 0.087, 95 % 0.386 to 0.735; alt 95 % 0.320 to 0.608. Old campaign window 0.227 to 0.607')
for nm, v in [('entropy count of the horizon, a = cH/4 (K134, K412)', S/4), ('van Putten today (K740)', S/math.sqrt(.685)*math.sqrt(2*.685+.5*.315)/(2*math.pi)),
              ('van Putten in pure de Sitter', S*math.sqrt(2)/(2*math.pi)), ('brane 5-d product (K603)', math.sqrt(3/(2*math.pi))), ('static lattice cell count (K821)', math.sqrt(.5)),
              ('dark-energy elastic response (K354, K489)', S/6), ('vacuum integral of the RAR kernel (K205)', .984), ('virial menu S4+C2+D2 (CFG264 R1)', math.sqrt(108*math.pi/625))]:
    print(f'   {nm:52s} kappa {v:.3f} alt {v*FAC:.3f}  ({(v-k15)/e15:+.1f} sigma)  95 % canonical {"in" if .386<=v<=.735 else "out"}, alt {"in" if .320<=v*FAC<=.608 else "out"}')
check('7a K412 / K134 value is sqrt(8 pi/3)/4', abs(S/4-.7236) < 1e-4)
f = lambda zz: math.sqrt((2*.685+.5*.315*(1+zz)**3)/(2*.685+.5*.315)); print(f'   van Putten: a0(z)/a0(0) = {f(1):.2f} at z = 1, {f(2):.2f} at z = 2')
ys = np.geomspace(1e-3, 1e3, 4001); r = np.log10((ys+np.sqrt(ys))/((ys+np.sqrt(ys*ys+4*ys))/2))
m = np.sqrt(ys*ys+ys); r2 = np.log10((ys+np.sqrt(ys))/m)
print(f'   linear sum y + sqrt y against the adopted law (point mass, same a0): at most {r.max():.3f} dex, at y = {ys[r.argmax()]:.2f}; against the quadrature law CFG117 used: {r2.max():.3f} dex')
print(f'\n{sum(res)} of {len(res)} checks pass'); sys.exit(0 if all(res) else 1)
