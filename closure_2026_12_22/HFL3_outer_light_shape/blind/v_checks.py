"""Checks, mutation and sensitivity. usage: v_checks.py HFL1_BLIND_DIR WANGPAGE.png v_raw.json"""
import sys, json, numpy as np
ARG = list(sys.argv); import v_predict as V
from scipy.integrate import quad
from scipy.special import gammaincinv, gamma
L, P = V.L, V.P; raw = json.load(open(ARG[3])); old = json.load(open(ARG[1]+'/b_pred.json'))
print('C1 factor 1 against the old blind baseline (ratio)')
for l, law, foot in (('Acanonical', 'A', 'canonical'), ('Aalt', 'A', 'alt'), ('Rcanonical', 'R', 'canonical')):
    print('  ', l, ['%.6f' % (V.score(raw[l], s)['one']/old[f"red|{lab.replace('all red','all')}|{law}|{foot}"]['f']) for lab, s in V.SEL])
R = np.array([3., 10., 30., 100.])
# C2: r^4 moment of the ramped l=2 light, own deprojection with adaptive quadrature, against grid and against the far aperture signal
b = gammaincinv(8, .5); S0 = 1/(8*np.pi*gamma(8)*b**-8); mdS = lambda r: S0*np.exp(-b*r**.25)*b/4*r**-.75
rho = lambda r: quad(lambda u: mdS(r*np.cosh(u)), 0, 14, epsabs=0, epsrel=1e-10, limit=300)[0]/np.pi
w = lambda r, F, a, c: 1 if r <= a else F if r >= c else 1+(F-1)*np.log(r/a)/np.log(c/a)
def mom(F, a, c):                      # Int r^4 (-dlnr rho) w dr = Int rho d(r^5 w)/dr dr by parts
    dw = lambda r: (F-1)/np.log(c/a) if a < r < c else 0
    f = lambda t: rho(np.exp(t))*np.exp(5*t)*(5*w(np.exp(t), F, a, c)+dw(np.exp(t)))
    e = [np.log(v) for v in (1e-3, a, c, 50, 1e3, 1e5)]; return sum(quad(f, p, q, epsrel=1e-7, limit=200)[0] for p, q in zip(e, e[1:]))
for o in ((.42, 1.5, 6.), (.42, 1., 4.), (.74, 1.5, 6.)):
    r0, r2 = L.light(4, o); A = L.project(r0, r2, np.array([2e4]))[2][0]; m = mom(*o)
    print('C2 ramp', o, 'grid/own quadrature %.5f' % (L.cum(r2*L.x**5)[-1]/m), ' far signal/(6*16/15*moment/R^4) %.5f' % (A*2e4**4/(6.4*m)))
# C3: joining in F is exact
for law in 'AR':
    f = V.cells(law, 'canonical', out=(.48, 1.5, 6.)); j = V.join(raw[law+'canonical']['base'], .48); print('C3 direct solve at F = 0.48 over joined', law, np.abs(f/j-1).max())
# C4 and mutation: F may not touch the round light
for m in (False, True):
    V.MUT[0] = m; r0, r2 = L.light(4, (.42, 1.5, 6.)); q0, q2 = L.light(4); a = L.solve(r0, r2, 3., 'A'); c = L.solve(q0, q2, 3., 'A')
    M = 4*np.pi*L.cum(r0*L.x**3)[-1]; dr = np.abs(L.project(*a, R)[1]/L.project(*c, R)[1]-1).max(); ok = abs(M-1) < 1e-6 and dr < 1e-6
    print('C4', 'MUTATION F on the round part too' if m else 'as run', 'star mass %.4f, largest change of round signal %.2e:' % (M, dr), 'PASS' if ok else 'FAIL')
V.MUT[0] = False
r0, r2 = L.light(4); c = L.cum(r2*L.x**5); print('share of the far l=2 moment from beyond x half-light radii (n=4):', [(v, round(1-np.interp(v, L.x, c)/c[-1], 2)) for v in (2, 6, 10, 20)])
rr = np.array([1.5, 3, 5, 8]); t = L.light(4, (.42, 1.5, 6.)); print('factor seen on the sky for F=0.42 at', rr, np.round(L.project(*t, rr)[3]/L.project(r0, r2, rr)[3], 2))
print('\nSENSITIVITY (after the fact)')
lin = lambda F: F*(2-.32)/(2-.32*F)           # F given in 1-b/a, turned to (1-q)/(1+q) at the mean body flattening 0.32
C = [('no z3 low bin', dict(drop=[(2, 0)])), ('F in the units of the estimator', dict(F=lin(V.F0), lo_=lin(V.FL), hi_=lin(V.FH))), ('without light bracket', dict(skip=['light'])), ('without mass bracket', dict(skip=['mass'])), ('F x 1.25', dict(F=V.F0*1.25, lo_=V.FL*1.25, hi_=V.FH*1.25)), ('F = 1 everywhere, same brackets', dict(F=np.ones(3), lo_=V.FL/V.F0, hi_=V.FH/V.F0))]
for l in raw:
    if l[0] == 'R': continue
    for nm, k in C:
        print(nm)
        for lab, s in V.SEL: V.show(l, lab, V.score(raw[l], s, **k), False)
    for lab, s in V.SEL:
        out = []
        for lev in (3, 2):
            g = [k for k in np.arange(.2, 4, .01) if V.score(raw[l], s, F=V.F0*k, lo_=V.FL*k, hi_=V.FH*k)['edge'] < lev]; out.append('%.2f' % g[0] if g else 'none')
        q = V.score(raw[l], s); ups = np.prod([max([float(v) for v in d.split(' ')[1].split('/')]+[1]) for d in q['det'].split('; ')])
        print(l, lab, 'F must grow by x', out, 'for the edge to come within 3 and 2 errors; all brackets up at once gives %.3f' % (q['f']*ups))
