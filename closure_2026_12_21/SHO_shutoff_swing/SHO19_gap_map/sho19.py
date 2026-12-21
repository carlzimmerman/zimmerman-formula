#!/usr/bin/env python3
"""SHO19: map of failures and the candidates of regions A to D.  Run with MUTATE=1 for the control that must fail."""
import os, sys, math, collections
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import regmap
MUT = os.environ.get('MUTATE') == '1'
pi = math.pi; OL = 0.685; LO, HI = 0.47, 0.71; PRIOR = 168
ok = []; trials = []
def chk(n, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + n)
def trial(i, k, note):
    """k = kappa on the canonical footing, None if no value exists, 'free' if a family."""
    trials.append(i)
    if k is None: print(f'  trial {i}: no kappa. {note}'); return
    if k == 'free': print(f'  trial {i}: kappa free. {note}'); return
    print(f'  trial {i}: kappa canonical {k:.4g}, alt {k*math.sqrt(OL):.4g}. {note}')
    for f, v in (('canonical', k), ('alt', k*math.sqrt(OL))):
        if LO <= v <= HI:
            n = PRIOR + len(trials); print(f'    IN WINDOW on {f}: chance of at least one such value in {n} trials = 1 - {(6/7)**n:.1e}')
Z0 = math.sqrt(8*pi/3)

print('== 0. The map ==')
rows = regmap.load(); cnt = collections.Counter(regmap.classify(r) for r in rows)
for k, v in cnt.most_common(): print(f'  {v:4d}  {regmap.NAMES.get(k,k)}')
chk('every one of the 848 rows has one primary reason', len(rows) == 848 and '?' not in cnt and sum(cnt.values()) == 848)
print(f'  Delta = 8 pi/kappa^2 window: {8*pi/HI**2:.1f} to {8*pi/LO**2:.1f}')

# laws: mu as a function of x, and F(u) = Int_0^u 2 s mu ds
simple = lambda x: x/(1+x);  Fs = lambda u: u*u - 2*u + 2*np.log1p(u)
std = lambda x: x/np.sqrt(1+x*x); Fst = lambda u: u*np.sqrt(1+u*u) - np.arcsinh(u)
yr = lambda x: brentq(lambda y: y/(-math.expm1(-math.sqrt(y))) - x, 1e-14*min(1, x*x)+1e-300, x+1e-12)
rar = lambda x: yr(x)/x
def Frar(u):
    Y = yr(u); return 2*u*Y - quad(lambda t: 2*t*t/(-math.expm1(-t))*2*t if t > 0 else 0., 0, math.sqrt(Y))[0]
def signroot(f, grid):
    v = [f(g) for g in grid]
    return [brentq(f, a, b) for a, b, p, q in zip(grid, grid[1:], v, v[1:]) if p*q < 0]
grid = list(np.geomspace(1e-2, 1e6, 600))

print('== 1. Round 1 ==')
fac = 0.25 if MUT else 1.0                    # mutation: a quarter of the 2 u^2 mu term in the time-time equation
print('C1: 2 u^2 mu = F(u)')
c1 = lambda u: fac*2*u*u*simple(u) - Fs(u)
r = signroot(c1, grid); chk('C1 no expanding empty state (no root, difference > 0)', not r and min(map(c1, grid)) > 0)
trial('C1', None, 'region A empty for this law')
print('C2: clock scalar, minisuperspace N[-6h^2 - 2J]: 6h^2 - 2J + 2 h J_h = 0, checked by finite difference')
G = lambda u: 2*(u - np.log1p(u))
def c2(u, sg):
    J = lambda v: -sg*G(v)                    # sg=+1 even, -1 odd ; u = sqrt3 h/a
    h = 1e-5*u; Ju = (J(u+h) - J(u-h))/(2*h)
    return 2*u*u - 2*J(u) + fac*2*u*Ju
for sg, nm in ((1, 'even'), (-1, 'odd')):
    v = [c2(u, sg) for u in np.geomspace(1e-1, 1e4, 200)]
    chk(f'C2 {nm}: time-time expression positive, no root', min(v) > 0)
    trial(f'C2 {nm}', None, 'region A empty')
chk('C2 even equals twice C1', all(abs(c2(u, 1)/(2*(2*u*u*simple(u)-Fs(u))) - 1) < 1e-4 for u in (0.5, 3., 40.)))
print('C3: perfect square, W = (1+x^3)^(2/3)')
W3 = lambda x, b=1.: (b**3 + 2*b*b*x**3 + x**6)**(1/3)
chk('C3 inversion W(x) = (x^2/b) W(b/x), b = 1 and 7', all(abs(W3(x, b)/((x*x/b)*W3(b/x, b)) - 1) < 1e-12 for b in (1., 7.) for x in (.1, 2., 30.)))
trial('C3', math.sqrt(8*pi), 'MISS; the pull falls as 1/x^2')
print('C4: ln(1+s) = s/(1+s)')
c4 = lambda s: s*s + Fs(s) - 2*s*s*simple(s)
chk('C4 reduces to 2[ln(1+s) - s/(1+s)] and is positive for s > 0', all(abs(c4(s) - 2*(math.log1p(s) - s/(1+s))) < 1e-9*(1+s*s) for s in (.3, 2., 50.)) and all(math.log1p(s) > s/(1+s) for s in grid))
trial('C4', None, 'the smooth self-dual point does not exist')
print('C5: Int_0^s 2x dy - s^2')
xy = lambda y: (y + math.sqrt(y*y + 4*y))/2
c5 = [quad(lambda y: 2*xy(y), 0, s)[0] - s*s for s in (.1, 1, 10, 100)]
chk('C5 no root: 2 Int x dy > s^2', min(c5) > 0); trial('C5', None, 'the boost itself forbids it')
print('C6: kappa = sqrt(8 pi/3) v/c')
for v in (50., 200., 300.): print(f'   v = {v:.0f} km/s: kappa = {Z0*v/299792.458:.2e}')
trial('C6', Z0*200/299792.458, 'v = 200 km/s; goes as M^(1/4)')
if '--r1' in sys.argv: sys.exit(0 if all(ok) else 1)
print('== 2. Round 2 ==')
Isp = {'simple': lambda u: np.log1p(u) - u/(1+u)}      # Int_0^u s p'(s) ds, p = x/(1+x), p' = 1/(1+x)^2
chk('identity: C2 even / 2 = u^2 - 2 Int s p\' ds at w = 1', all(abs((2*(2*u*u*simple(u)-Fs(u)))/2 - (u*u - 2*Isp['simple'](u))) < 1e-9*(1+u*u) for u in (.2, 3., 50.)))
def ev(w): return signroot(lambda u: u*u/w - 2*Isp['simple'](u), grid)
chk('no root for w = 0.5, 1', not ev(.5) and not ev(1.))
for i, w in (('M1', 2.), ('M2', 3.)):
    u = ev(w); chk(f'{i} exactly one root', len(u) == 1)
    trial(i, Z0*math.sqrt(3*w)/u[0], f'w = {w:.0f}, u = {u[0]:.4f}, cH/a0 = {u[0]/math.sqrt(3*w):.4f}')
for i, mu, F in (('M3a', rar, Frar), ('M3b', std, Fst)):
    f = lambda s: s*s + F(s) - 2*s*s*mu(s)
    g = list(np.geomspace(3e-2, 60, 120)); r = signroot(f, g)
    print(f'  {i}: roots s =', [round(q, 4) for q in r], ' residual sign at both ends', f(g[0]) > 0, f(g[-1]) > 0)
    if not r: trial(i, None, 'no smooth self-dual point')
    if i == 'M3a': r_m3a = r[0]
    for q in r: trial(i, math.sqrt(8*pi)/q, f's = {q:.4f}, V = {q*q:.3f}; above s the pull is the mirror image and falls')
mu3 = lambda x, b: (b*b*x + x**4)/W3(x, b)**2
xs = np.geomspace(1e-3, 1e3, 4000)
mx = lambda b: float(np.max(mu3(xs, b))) - 1
bs = [b for b in np.geomspace(.05, 200, 400) if mx(b) <= 1e-9]
bmax = max(bs); print(f'  M4: mu <= 1 everywhere for b up to {bmax:.3f}: kappa >= {math.sqrt(8*pi/bmax):.3f}; mu max at b = 100: {mx(100)+1:.2f}')
trial('M4', 'free', 'a bound only; the bound lies above the window' if math.sqrt(8*pi/bmax) > HI else 'a bound only')
trial('M5', Z0, 'a0 = c H')
trial('D1', None, 'R3 constant outside bodies, no deep law (Lean: lapse_linear_no_law)')
if '--r2' in sys.argv: sys.exit(0 if all(ok) else 1)
print('== 3. Round 3 ==')
wneed = lambda k: brentq(lambda L: 2*(math.log1p(math.exp(L)) - 1 + 1/(1+math.exp(L))) - 8*pi/k**2, .5, 300)
for k in (LO, .5, HI):
    L = wneed(k); print(f'  M6: kappa = {k}: ln u = {L:.2f} (1 + 4 pi/kappa^2 = {1+4*pi/k**2:.2f}), log10 w = {(2*L - math.log(8*pi/k**2))/math.log(10):.1f}')
chk('M6 the window needs w above 1e19', (2*wneed(HI) - math.log(8*pi/HI**2))/math.log(10) > 19)
trial('M6', 'free', 'w is a free coupling')

def fam(a):
    nu = lambda y: 1 + a/math.expm1(a*math.sqrt(y)); xofy = lambda y: y*nu(y)
    yof = lambda x: brentq(lambda y: xofy(y) - x, 1e-30, x + 1e-12)
    def F(x):                                 # Int_0^x 2 y dx = 2 x y - 2 Int x dy
        Y = yof(x); return 2*x*Y - quad(lambda t: 2*xofy(t*t)*2*t if t > 0 else 0., 0, math.sqrt(Y), epsabs=1e-12, epsrel=1e-12)[0]
    return yof, F
def sroot(a):
    yof, F = fam(a); f = lambda s: s*s + F(s) - 2*s*yof(s); r = signroot(f, list(np.geomspace(.1, 60, 50))); return r
yof, F = fam(1.0); s0 = sroot(1.0)[0]; b0 = s0*s0
chk('M3a rebuilt through the a-family at a = 1 (two code paths)', abs(s0 - r_m3a) < 1e-6)
p = lambda x: x - yof(x) if x <= s0 else -((2*x/b0)*(b0 + F(b0/x)) - 2*yof(b0/x))/2 + x
D = 2*(quad(p, 0, s0, limit=200)[0] + quad(p, s0, 2000, limit=400)[0]) + 2*b0*b0/(3*2000)
chk('M3a: Delta = 2 Int p dx equals V = s^2, so P1 comes out of the symmetry', abs(D/b0 - 1) < 2e-3)
print(f'   Delta = {D:.3f}, V = {b0:.3f};  a0 = {math.sqrt(8*pi)/s0/0.5*9.36e-11:.3g} m/s^2 if kappa = 1/2 is 9.36e-11 (record value, not recomputed)')
print('   extra pull in a0: x, M3a, RAR kernel:', [(x, round(p(x), 4), round(x - yof(x), 4)) for x in (3, 6.6, 10, 20, 44, 100, 1000)])
xsat = 6.5e-5/1.4e-10; print(f'   left-over pull at Saturn b^2/(3x^2) = {b0*b0/(3*xsat**2)*1.4e-10:.1e} m/s^2')
xx = np.geomspace(1e-3, 3e4, 6000); pp = np.array([p(x) for x in xx]); dp = np.diff(pp)
Ps, Pv = dp[dp > 0].sum(), -dp[dp < 0].sum(); print(f'   M7: levels of the two carriers {Ps:.3f}, {Pv:.3f} a0; pull peaks at x = {xx[pp.argmax()]:.2f}')
chk('M7: the pull falls, so one carrier is not enough; the two levels agree to 1 %', abs(Ps/Pv - 1) < .01 and pp.argmax() < len(pp) - 10)
trial('M7', math.sqrt(8*pi)/s0, 'same number as M3a; level scalar fails equal fall of Sun and planets (SHO12)')
def Sder(a, s):
    """third derivative of S(t) = [s^2 + F(x)]/x at x = s, by the exact chain: S = W/x, t = ln x."""
    yof, F = fam(a); h = .02
    S = lambda t: (s*s + F(s*math.exp(t)))/(s*math.exp(t))
    d = lambda h: (S(2*h) - 2*S(h) + 2*S(-h) - S(-2*h))/(2*h**3)
    return (4*d(h/2) - d(h))/3/s
tab = []
for a in np.linspace(.2, 2., 19):
    r = sroot(a); tab.append((a, r[0] if r else None, Sder(a, r[0]) if r else None))
for a, s, d in tab: print(f'   M8: a = {a:.1f}: ' + (f's = {s:.3f}, kappa = {math.sqrt(8*pi)/s:.3f}, S\'\'\'/s = {d:+.4f}' if s else 'no self-dual point'))
hits = [(q, t) for q, t in zip(tab, tab[1:]) if q[2] is not None and t[2] is not None and q[2]*t[2] < 0]
if not hits: trial('M8', None, "S''' never vanishes for 0.2 <= a <= 2")
for q, t in hits:
    a = brentq(lambda a: Sder(a, sroot(a)[0]), q[0], t[0], xtol=1e-6); s = sroot(a)[0]
    trial('M8', math.sqrt(8*pi)/s, f'a = {a:.4f}, s = {s:.4f}')
inw = [(round(a,1), round(math.sqrt(8*pi)/s,3)) for a, s, d in tab if s and LO <= math.sqrt(8*pi)/s <= HI]
print(f'   scan values of the a-family inside the window: {inw}. The scan is one family; counted value by value the total would be {PRIOR+19+18}: 1 - {(6/7)**(PRIOR+37):.1e}')
trial('M9', 'free', 'b free')
trial('M10', 'free', 'no scale')
print(f'== trials here {len(trials)}, total {PRIOR+len(trials)}, chance figure 1 - {(6/7)**(PRIOR+len(trials)):.1e}; for the {len(trials)} alone {1-(6/7)**len(trials):.3f}')
print(f'== checks {sum(ok)} of {len(ok)}'); sys.exit(0 if all(ok) else 1)
