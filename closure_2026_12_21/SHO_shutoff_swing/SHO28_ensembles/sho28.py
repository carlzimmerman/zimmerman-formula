#!/usr/bin/env python3
"""SHO28: ensembles with w = -1. 'python3 sho28.py MUTATE' runs the control that must fail."""
import sys, math, os, glob
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, dblquad
MUT = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
pi = math.pi; OL = 0.685; LO, HI = 0.47, 0.71
ok, trials = [], []
def chk(n, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + n, flush=True)
def trial(i, k, note=''):
    trials.append(i)
    if isinstance(k, float):
        a = k*math.sqrt(OL); w = [f for f, v in (('canonical', k), ('alt', a)) if LO <= v <= HI]
        print(f'  trial {i}: kappa canonical {k:.4g}, alt {a:.4g}{"  IN WINDOW "+str(w) if w else "  outside"}. {note}', flush=True)
    else: print(f'  trial {i}: {k}. {note}', flush=True)
def kap(cr, sig): return math.sqrt(8*pi*cr/sig**3)      # cr = C/rho
kKT = lambda cE, n, N=1: kap(N*cE/(4*pi), n)
SUB = 0. if MUT else 1.                                # mutation: the cut-off term d^2 is NOT subtracted

print('== Round 1 ==')
chk('KT5 reproduced: N = 1, n = 2, c_E = 1 gives 0.5', abs(kKT(1, 2) - .5) < 1e-12)
print('A1 sheets: zero-point energy per site of a 2D lattice, units hbar c/a')
q = (np.arange(1200) + .5)/1200*2*pi
KX, KY = np.meshgrid(q, q)
Ksq = 4 - 2*np.cos(KX) - 2*np.cos(KY)
Ktri = 2/3*(6 - 2*np.cos(KX) - 2*np.cos(KY) - 2*np.cos(KX+KY))     # small k: k^2; site area sqrt(3)/2
def e2(K, m, area=1.): return .5*np.sqrt(K + m*m).mean()/area
sq0, tr0 = e2(Ksq, 0), e2(Ktri, 0, math.sqrt(3)/2)
b2 = .5*(1/np.sqrt(Ksq)).mean()                        # coefficient of m^2/2
print(f'   e2 square {sq0:.5f}, triangular {tr0:.5f} (spacing a), triangular with a = sqrt(site area) {tr0*(math.sqrt(3)/2)**1.5:.5f}')
ms = [.4, .2, .1]; cub = [(e2(Ksq, m) - sq0 - SUB*b2*m*m/2)/m**3 for m in ms]
print('   (e2(m) - e2(0) - b m^2/2)/m^3:', [round(c, 5) for c in cub], ' -1/(12 pi) =', round(-1/(12*pi), 5), ' b =', round(b2, 5))
chk('A1 cubic term -m^3/(12 pi) is there once the m^2 term is removed', abs(cub[-1]*12*pi + 1) < .05)
trial('A1 square', kKT(1/sq0, 2), f'c_E = {1/sq0:.4f}, sigma = 2')
trial('A1 triangular', kKT(1/tr0, 2), f'c_E = {1/tr0:.4f}, m0 a = 1, a = spacing')
trial('A1 triangular, area', kKT(1/(tr0*(math.sqrt(3)/2)**1.5), 2), 'a = sqrt(site area)')
print('A2 driven thermal cells')
for r in (10., 1e6): print(f'   T/(hbar w) = {r:g}: true w = {math.log(r):+.2f}; density held fixed by creation')
print('   w = -1 within 0.05 needs s T < 0.05 rho, that is ln(T/hbar w) between -1.05 and -0.95: T =', round(math.exp(-1), 3), 'hbar w, not classical')
trial('A2', 'c_E = 1 by count, but gravity sees the true pressure > 0', 'old value 0.500, not a hit')
print('A3 several fields: signs s_i, slopes c_i; S0 = sum s, S2 = sum s c^2, S3 = sum s c^3')
def S(f): return [sum(s*c**k for s, c in f) for k in (0, 2, 3)]
for M in (0, 1, 3, 10):
    f = [(1, 1.)] + [(1, 0.)]*M; s0, s2, s3 = S(f); print(f'   one field that feels the law, {M} that do not: c_E = {s3/s0:.4f}, kappa(sigma 2) = {kKT(s3/s0, 2):.4f}')
trial('A3', 'kappa free', 'fields that do not feel the law change rho and not the law')
print('A4 critical point: V = -f T m^3, C = 3 f T m0^3, rho = T/a^3 by count, m0 a free')
trial('A4', 'kappa free', 'f replaces 1/(12 pi); the count and m0 a stay inputs')
print('A5 condensate')
def Vcond(d, r, b): x = r*d/b; return -r*d*x*x/2 + b*x**3/3
for r, b in ((1., 1.), (3., .5)): print(f'   r {r}, b {b}: V(d)/d^3 =', [round(Vcond(d, r, b)/d**3, 6) for d in (.1, .5, 1.)], ' -r^3/(6 b^2) =', round(-r**3/6/b**2, 6))
chk('A5 V = -r^3 d^3/(6 b^2) exactly: the d^2 law without fluctuation, T or hbar', abs(Vcond(.3, 3., .5) + 27*.027/6/.25) < 1e-12)
trial('A5', 'kappa free', 'rho = V + constant, and the constant is not fixed')
trial('A6', 'kappa free', 'T is replaced by hbar times a cut-off frequency; without one the determinant is a delta(0)')
trial('A7', 'kappa free', 'the charge unit e stays (K144, K208, K303)')
print('\n== Round 2 ==')
print('B1 circular cut-off at k = m0')
e_c = quad(lambda k: k/(2*pi)*k/2, 0, 1)[0]; cE_c = 1/e_c
trial('B1', kKT(cE_c, 2), f'c_E = {cE_c:.3f} = 12 pi: same number as KT5 loop reading')
print('B2 keep the m^2 term. Equation: sigma g^2/(8 pi G) = V\'(chi) = -b m0^2 d + (m0^3/4 pi) d^2 (units of the cell)')
def rhs(d, sub): return -b2*(1-sub)*d + d*d/(4*pi)
ds = np.linspace(.001, .999, 999)
chk('B2 with the m^2 term kept no d in (0,1) solves the law', (rhs(ds, 0.) < 0).all())
if MUT: chk('law exists as KT5 states it', (rhs(ds, SUB) > 0).all())
G3 = 0.252731009859                                    # simple cubic lattice Green function at 0 (Watson)
print(f'   thermal lattice of KT6: m^2 term over m^3 term in V\' = 4 pi G(0)/(m a) = {4*pi*G3/.1:.0f} at m a = 0.1, {4*pi*G3/.01:.0f} at 0.01')
for x in (.1, .01): d = x/2; print(f'   to keep the law within 10 per cent at g = {x} a0 a bare term must cancel it to {.1*d/(4*pi)/b2:.1e} (sheet), {.1*d/(4*pi)/G3:.1e} (KT6 lattice)')
trial('B2', 'no law', 'every state with mean square >= 0 has V\' <= 0')
print('B3 zero energy on the Newtonian side: rho = -V(d = 1), so C = 3 rho')
def Delta(n):                                          # missing area of the law from its own kernel, x = g/a0
    k2 = 24*pi/n**3
    x = lambda c: math.sqrt(8*pi*3/n*c**(1-n))*(1-c)/math.sqrt(k2)
    f = lambda c: x(c)*c**n*2                          # 2 x (1-mu) dx
    dx = lambda c: -(x(c+1e-6)-x(c-1e-6))/2e-6
    return quad(lambda c: f(c)*dx(c), 1e-5, 1-2e-6, limit=400)[0]
for n in (2, 3, 6): print(f'   n = {n}: Delta from the kernel {Delta(n):.4f}, n^3/3 = {n**3/3:.4f}, 8 pi/kappa^2 = {n**3/3:.4f}')
chk('B3 is the offset reading: Delta = 8 pi/kappa^2 = n^3/3', all(abs(Delta(n)*3/n**3-1) < 2e-3 for n in (2, 3, 6)))
for n in range(2, 8): trial(f'B3 sigma {n}', kap(3, n), 'KT5/KT7 value at 2' if n == 2 else '')
print(f'   sigma for the window: {(24*pi/HI**2)**(1/3):.3f} to {(24*pi/LO**2)**(1/3):.3f}; for 1/2: {(96*pi)**(1/3):.3f}')
print('B4 viscous creation: rho (1 + w) = 3 zeta H, H^2 = 8 pi G rho/3 (G = 1)')
for z in (.1, 1., 10.):
    r = brentq(lambda r: r*4/3 - 3*z*math.sqrt(8*pi*r/3), 1e-9, 1e9); print(f'   zeta {z}: rho = {r:.4g}')
trial('B4', 'kappa free', 'rho goes as zeta^2: zeta takes the place of the constant')
print('B5 cells that appear freely, rho(n) = e n - b n^2/2 + c n^3/3')
def sta(e, b, c):
    D = b*b-4*c*e
    return [] if D < 0 else [((b+s*math.sqrt(D))/2/c) for s in (-1, 1)]
rr = lambda n, e, b, c: e*n-b*n*n/2+c*n**3/3
for e, b, c in ((-1., 0., 1.), (1., 2.2, 1.), (1., 3., 1.)):
    print(f'   e {e} b {b} c {c}: stationary (n, rho, curvature):', [(round(n, 3), round(rr(n, e, b, c), 4), round(-b+2*c*n, 3)) for n in sta(e, b, c) if n > 0])
chk('B5 convex case: rho < 0 at the free state', rr(sta(-1., 0., 1.)[1], -1., 0., 1.) < 0)
chk('B5 non-convex case can have rho > 0 at a local minimum', rr(sta(1., 2.2, 1.)[1], 1., 2.2, 1.) > 0)
trial('B5', 'wrong sign', 'for a convex energy or a true minimum rho <= 0; see C1')
print('B6 field content with S2 = 0')
r2 = math.sqrt(2)
for t in (1.2, r2, 1.8):                               # bosons {t, u, 0...}, fermions {1, 1}: t^2 + u^2 = 2
    u = math.sqrt(max(2-t*t, 0)) if t <= r2 else None
    if u is None: continue
    f = [(1, t), (1, u), (1, 0.), (-1, 1.), (-1, 1.)]; s0, s2, s3 = S(f)
    print(f'   bosons {t:.3f}, {u:.3f}, 0; fermions 1, 1: S0 {s0:.0f}, S2 {s2:.1e}, S3 {s3:.4f}, kappa(sigma 2, square sheet) = {kKT(s3/s0/sq0, 2):.4f}')
trial('B6', 'kappa free', 'S3/S0 runs continuously with the slopes at S2 = 0')
print('\n== Round 3 ==')
print('C1 false vacuum: rho at the local minimum in units e^1.5/c^0.5, B = b/sqrt(e c)')
for B in (2.02, 2.1, 2.2, 2.3, 2.309): n_ = sta(1., B, 1.)[1]; print(f'   B {B}: n {n_:.3f}, rho {rr(n_, 1., B, 1.):.4f}')
trial('C1', 'kappa free', 'rho runs from 1/3 to 0 with the ratio b^2/(e c); m0 against the cell size is free too')
print('C2 P(d) = (1-d)/(1+s d), sigma = 1 + s, V = -rho d^3')
def lawP(P, dP):                                       # returns x/kappa-free: Y(d) with rho = 1 units: x^2 (-P') = (8 pi 3/k2...) d^2
    sig = -dP(0.); k2 = 24*pi/sig**3; return sig, k2, lambda d: math.sqrt(24*pi*d*d/(-dP(d))/k2)
for s_ in (1., 4.4, 5.):
    P_ = lambda d: (1-d)/(1+s_*d); dP = lambda d: -(1+s_)/(1+s_*d)**2
    sig, k2, x = lawP(P_, dP)
    De = quad(lambda d: x(d)**2*(-dP(d)), 0, 1)[0]     # Int 2x(1-mu)dx = - Int x^2 dP, end term x^2 P = 0 at both ends
    g = [x(d)*(1-P_(d)) for d in np.linspace(.01, .99, 99)]; pl = [x(d)*P_(d) for d in np.linspace(.01, .99, 99)]
    print(f'   s {s_}: sigma {sig}, Delta {De:.4f}, sigma^3/3 {sig**3/3:.4f}, x mu rising {all(np.diff(g) > 0)}, extra pull x(1-mu) falls {any(np.diff(pl) < 0)}')
    chk(f'C2 s {s_}: 8 pi/kappa^2 = Delta', abs(De*3/sig**3-1) < 1e-6)
trial('C2 s 4.4', kap(3, 5.4), 'any value can be had: sigma is continuous')
print('C3 shape read off the SPARC files (KT5 cuts and mass-to-light 0.5, 0.7), kappa tied by 24 pi/n^3')
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '../../../real_research/data/sparc_data')
def load():
    gb, go, gal, i = [], [], [], 0
    for fn in sorted(glob.glob(os.path.join(DATA, '*_rotmod.dat'))):
        try: D = np.genfromtxt(fn, comments='#')
        except Exception: continue
        if D.ndim != 2 or D.shape[1] < 6 or len(D) < 3: continue
        R, Vo, eV, Vg, Vd, Vb = (D[:, j] for j in range(6)); m = (R > 0) & (Vo > 0) & (eV > 0); m[m] = eV[m]/Vo[m] < .1
        if m.sum() < 3: continue
        R, Vo, Vg, Vd, Vb = R[m], Vo[m], Vg[m], Vd[m], Vb[m]; B = Vg*abs(Vg)+.5*Vd*abs(Vd)+.7*Vb*abs(Vb); k = B > 0
        if k.sum() < 3: continue
        r = R[k]*3.0857e19; gb.append(B[k]*1e6/r); go.append(Vo[k]**2*1e6/r); gal.append(np.full(k.sum(), i)); i += 1
    return [np.concatenate(a) for a in (gb, go, gal)]
gb, go, gal = load(); cc, Gn = 2.99792458e8, 6.6743e-11; rc = 3*(67.4e3/3.0857e22)**2/(8*pi*Gn)
S0_ = {'canonical': cc*math.sqrt(Gn*OL*rc), 'alt': cc*math.sqrt(Gn*rc)}
print(f'   {gal.max()+1} galaxies, {len(gb)} points; c sqrt(G rho): {S0_["canonical"]:.3e}, {S0_["alt"]:.3e} m/s^2')
def table(n):                                          # d grid -> (y = x mu, x)
    if n is None: x = np.logspace(-6, 7, 6000); return x*x/(1+x), x
    c = np.concatenate([np.logspace(-14, -2, 3000), np.linspace(.01, 1, 6000)[1:-1], 1-np.logspace(-3, -8, 2000)]); c = np.unique(c)[::-1]
    x = n*(1-c)*c**(-(n-1)/2); return x*(1-c**n), x
def nu_f(n):
    y, x = table(n); ly, lr = np.log(y), np.log(x/y)
    return lambda q: np.exp(np.interp(np.log(q), ly, lr, right=0.))
def stat(nu, a0):
    r = np.log10(go) - np.log10(gb*nu(gb/a0)); return math.sqrt((np.bincount(gal, r**2)/np.bincount(gal)).mean()), float(np.median(r))
best = {}
for f, s_ in S0_.items():
    row = []
    for n in np.arange(3, 9.01, .25): k = math.sqrt(24*pi/n**3); row.append((stat(nu_f(n), k*s_)[0], n, k))
    best[f] = min(row); print(f'   [{f}] best n = {best[f][1]:.2f}, tied kappa {best[f][2]:.3f}, rms {best[f][0]:.4f} dex')
    for n in (5, 6, 7): k = math.sqrt(24*pi/n**3); a = stat(nu_f(n), k*s_); print(f'      n {n}: a0 {k*s_:.2e}, rms {a[0]:.4f}, median {a[1]:+.4f}')
    ad = min((stat(nu_f(None), a*1e-10), a) for a in np.arange(.4, 2.5, .05)); print(f'      adopted law, a0 free: rms {ad[0][0]:.4f}, median {ad[0][1]:+.4f} at a0 = {ad[1]:.2f}e-10')
kk = best['canonical'][2]; print('  (one number read off data; the alt fit is a separate trial)')
trial('C3 canonical fit', float(kk), 'a fit, not a derivation'); trial('C3 alt fit', 'kappa alt %.3f' % best['alt'][2], 'a fit, not a derivation')
def cassini(n, a0, ge=2.32e-10):                       # quasi-linear quadrupole integral of KT5, no screen
    nu = nu_f(n); et = ge/a0; eN = brentq(lambda y: y*float(nu(y))-et, 1e-9, 1e6)
    v = np.linspace(1e-3, 30, 6001); m, w = np.polynomial.legendre.leggauss(200)
    M, Vv = np.meshgrid(m, v); D = np.sqrt(np.maximum(eN**2+Vv**4+2*eN*Vv**2*M, 1e-24))
    I = (nu(D)-1)*(eN*(3*M-5*M**3)+Vv**2*(1-3*M*M)); q_ = abs(1.5*getattr(np, "trapezoid", getattr(np, "trapz", None))((I*w).sum(1), v))
    return q_*1.5*a0**1.5/math.sqrt(6.6743e-11*1.98892e30)
print('   Cassini quadrupole without screen, line 5.2e-27 s^-2')
Qv = {}
for f, s_ in S0_.items():
    for n in (2, 6): k = .5 if n == 2 else math.sqrt(24*pi/n**3); Qv[f, n] = cassini(n, k*s_); print(f'      [{f}] n {n}, a0 {k*s_:.3e}: {Qv[f, n]:.2e} = {Qv[f, n]/5.2e-27:.2f} x line')
chk('C3 integral reproduces KT5 for n = 2 (3.92 x line, canonical) within 3 per cent', abs(Qv['canonical', 2]/5.2e-27/3.92-1) < .03)
chk('C3 n = 6 fails Cassini without a screen on both footings', all(Qv[f, 6] > 5.2e-27 for f in S0_))
print('C4 same treatment for constant and m^2 term, square sheet, m0 a = 1')
left = -(e2(Ksq, 1.) - sq0 - b2/2); trial('C4', kap(1/(4*pi)/left, 2), f'rho = {left:.5f}, c_E = {1/left:.2f} (12 pi = {12*pi:.2f})')
print('C5 stress of the sheet lattice: energy per area ~ a^-3')
print('   carried along: a^2 ~ area, E ~ area^(-1/2), w in the sheet = +1/2; sheets fixed in number: stress (-1,-1,0) rho, average w = -2/3')
trial('C5', 'no w = -1', 'fixed cell size needs new cells, each costing positive energy (Lean: linear_count)')
print('\n== Round 4 ==')
print('D1 second coefficient of mu(x) for the kernel n: -(n-1)/n; adopted law -1')
for n in (2, 6, 50):
    f = lambda d: (n*d*(1-d)**(-(n-1)/2), 1-(1-d)**n); x, m = f(1e-4); print(f'   n {n}: (mu - x)/x^2 = {(m-x)/x**2:.4f}, -(n-1)/n = {-(n-1)/n:.4f}')
trial('D1', 0., 'needs n infinite, and then kappa = sqrt(24 pi/n^3) = 0')
print('D2 a pull x(1-mu) that never falls and is not zero makes Delta infinite (SHO2, clock_health_no_finite_delta)')
trial('D2', 0., 'MISS')
print('D3 E(V) = N eps(V/N), eps(v) = v^(-1/3) + v: minimum at v0 = 3^(-3/4)')
eps = lambda v: v**(-1/3)+v; de = lambda v: -v**(-4/3)/3+1; v0 = 3**-.75
for t in (1., 1.03, 1.3): v = v0*t; print(f'   volume x {t}: w = {-de(v)*v/eps(v):+.3f}')
chk('D3 at rest w = 0, not -1', abs(de(v0)) < 1e-12)
trial('D3', 'no w = -1', 'dust at rest; under tension w only reaches -1 when the energy per volume is the vacuum term itself')
print('D4 V = -N f T m^3: C = 3 N f T m0^3 and rho = N f T m0^3')
for N, f in ((1, 1/(12*pi)), (3, .019), (40, .2)): print(f'   N {N}, f {f:.4f}: kappa(sigma 6) = {kap(3*N*f/(N*f), 6):.6f}')
trial('D4', 'same as B3', 'number of fields and interaction drop out; no new value')
print('Law of B3: limits and size of the extra pull (x in a0)')
for n in (5, 6, 7):
    f = nu_f(n); y, x = table(n); pull = x-y; j = pull.argmax(); at10 = float(np.interp(10., x, pull))
    i0, i1 = np.searchsorted(x, 1e-4), np.searchsorted(x, 1e5); 
    print(f'   n {n}: g/sqrt(gN a0) = {x[i0]/math.sqrt(y[i0]):.5f} at x = 1e-4; g/gN - 1 = {x[i1]/y[i1]-1:.1e} at 1e5; largest extra pull {pull[j]:.3f} a0 at x = {x[j]:.2f}; at 10 a0 {at10:.3f} (adopted {10/11:.3f})')
    if n == 6: chk('B3 n = 6 has both limits', abs(x[i0]/math.sqrt(y[i0])-1) < 1e-3 and x[i1]/y[i1]-1 < 1e-3)
print(f'\ntrials: {len(trials)}'); print(f'{sum(ok)} of {len(ok)} checks pass'); sys.exit(0 if all(ok) else 1)
