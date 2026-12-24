#!/usr/bin/env python3
"""FWT1B: blind second program for question 1 of FWT1 (does the threshold give the weight?).

Written from the frozen page alone. Two routes that share only the pull g(r):

A (votes)  ONE integral. Equal spreads in all directions give rho s^2(r) = int_r^inf rho g dr'.
           Sum that over the cylinder R < Rh and swap the order: every shell r' counts with the
           volume of the cylinder that lies inside it,
             s_ap^2 = int rho g V dr / (light in the cylinder),
             V(r) = (4 pi/3) [r^3 - (r^2 - Rh^2)^(3/2)],  second term only for r > Rh.
B (check)  stars DRAWN from the distribution function f(energy) that Eddington's inversion gives for
           a Plummer ball in that pull; the spread is read off the drawn line-of-sight speeds.
C (check)  drawn stars followed along their orbits in the pull: does the spread hold still?

Run: python3 -B fwt1b.py > fwt1b.out      Information only; adopts nothing.
"""
import hashlib, json, math, os, sys
import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
SDR = os.path.join(HERE, '..', 'SDR1_satellites_under_the_drag')
sys.path.insert(0, SDR)
import sdr1_orbits as so                                    # read only: the list and two constants

G, A0 = so.G, so.A0
D0, EPS = 0.0741, 0.003
H0, OM = 67.4, 0.315
GIVES, PART, NOHELP = 'THE THRESHOLD GIVES THE WEIGHT', 'PART OF THE WEIGHT', 'NO HELP'
FEET = ('canonical', 'alt')

# ---------------------------------------------------------------- the pull
def D_of(E, d0):                                            # the page's line
    return np.maximum(d0, E/(1 + E)) + EPS*E

def solve_E(Es, d0):
    """Upper root of E = Es + D(E), by halving. Below lo the law's side turns back (eps)."""
    Es = np.asarray(Es, float)
    lo = np.full(Es.shape, (1 - EPS)**-0.5 - 1)
    hi = (Es + 1.0)/(1 - EPS)
    for _ in range(75):
        mid = 0.5*(lo + hi)
        low = mid - D_of(mid, d0) < Es
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return 0.5*(lo + hi)

def law_E(Es):                                              # closed root, no threshold
    b = EPS + Es
    return (b + np.sqrt(b*b + 4*(1 - EPS)*Es))/(2*(1 - EPS))

def stars(x, M, a):                                         # Plummer pull at x = r/a
    return G*M/a**2*x/(1 + x*x)**1.5

def pull(x, M, a, a0, d0=D0, law=False, edge=None):
    """a*g(a x) in km^2/s^2. Past an edge the charge inside stays, so its pull falls as 1/r^2."""
    x = np.asarray(x, float)
    y = x if edge is None else np.minimum(x, edge)
    Es = stars(y, M, a)/a0
    cold = a0*((law_E(Es) if law else solve_E(Es, d0)) - Es)
    return a*(stars(x, M, a) + cold*(y/np.where(x > 0, x, 1))**2)

def pull_nfw(x, M, a, M200=1e9, c=21.0, own=1.0):           # ordinary halo plus the stars
    rho_c = 3*(H0*1e-3)**2/(8*math.pi*G)
    r200 = (3*M200/(4*math.pi*200*rho_c))**(1/3)
    y = np.asarray(x, float)*a*c/r200
    m = M200*(np.log1p(y) - y/(1 + y))/(math.log1p(c) - c/(1 + c))
    return a*(own*stars(x, M, a) + G*m/(x*a)**2)

# ---------------------------------------------------------------- route A
def nodes(k=1):
    t, w = np.polynomial.legendre.leggauss(8)
    cut = np.unique(np.concatenate([np.linspace(0, math.pi/4, 100*k + 1),
          np.linspace(math.pi/4, math.atan(3), 60*k + 1), np.linspace(math.atan(3), math.pi/2, 100*k + 1)]))
    mid, half = 0.5*(cut[1:] + cut[:-1]), 0.5*(cut[1:] - cut[:-1])
    th = (mid[:, None] + half[:, None]*t).ravel()
    x = np.tan(th)
    V = np.where(x <= 1, x**3, (3*x**4 - 3*x**2 + 1)/(x**3 + np.maximum(x*x - 1, 0)**1.5))
    base = (half[:, None]*w).ravel()*(1 + x*x)*(1 + x*x)**-2.5
    return x, base*V, base*x**3
X, W, WALL = nodes()
def spread(h, whole=False):                                 # h = a*g at X; half the light is inside Rh
    return math.sqrt(np.sum(WALL*h) if whole else 2*np.sum(W*h))    # whole ball: the virial sum

# ---------------------------------------------------------------- route B
LX = np.linspace(math.log(1e-4), math.log(1e4), 1601)
XG = np.exp(LX)
def distribution(hf):
    """f(E) of a Plummer ball (rho0 = a = 1) in the potential of hf, energy counted from the centre."""
    t, w = np.polynomial.legendre.leggauss(6)
    ed = np.concatenate([[0.0], XG]); half = 0.5*np.diff(ed)
    q = 0.5*(ed[1:] + ed[:-1])[:, None] + half[:, None]*t
    phi = np.cumsum((hf(q.ravel()).reshape(q.shape)*w).sum(1)*half)
    h = hf(XG); dh = (hf(XG*1.0001) - hf(XG*0.9999))/(2e-4*XG)
    r1 = -5*XG*(1 + XG**2)**-3.5; r2 = 5*(6*XG**2 - 1)*(1 + XG**2)**-4.5
    d2 = (r2 - r1*dh/h)/h**2                                # d^2 rho / d phi^2
    s = np.diff(d2)/np.diff(phi)
    u = np.maximum(phi[None, :] - phi[:, None], 0)
    u1, u2 = u[:, :-1], u[:, 1:]
    c = d2[:-1] - s*u1
    part = 2*c*(np.sqrt(u2) - np.sqrt(u1)) + (2/3)*s*(u2**1.5 - u1**1.5)
    f = np.triu(part, 0).sum(1)/(math.sqrt(8)*math.pi**2)
    t, w = np.polynomial.legendre.leggauss(40); z = 0.5*(t + 1); w = 0.5*w
    tt = 1 - z*z                                            # softens the root at the turning point
    ph = np.interp((XG[:, None]*tt).ravel(), np.concatenate([[0], XG]), np.concatenate([[0], phi]))
    dos = 16*math.pi**2*XG**3*(w*2*z*tt**2*np.sqrt(2*np.maximum(phi[:, None] - ph.reshape(-1, 40), 0))).sum(1)
    return phi, f, dos

def draw(hf, n, rng):
    phi, f, dos = distribution(hf)
    lE = np.log(phi); p = f*dos*phi
    cell = 0.5*(np.abs(p[1:]) + np.abs(p[:-1]))*np.diff(lE)
    signed = 0.5*(p[1:] + p[:-1])*np.diff(lE)
    mass = signed.sum()/(4*math.pi/3); neg = -signed[signed < 0].sum()/(4*math.pi/3)
    cdf = np.concatenate([[0], np.cumsum(cell)]); cdf /= cdf[-1]
    le = np.interp(rng.random(n), cdf, lE); E = np.exp(le)
    sgn = np.sign(np.interp(le, lE, f)); xm = np.interp(E, phi, XG)
    P0, X0 = np.concatenate([[0], phi]), np.concatenate([[0], XG])
    x = np.empty(n); todo = np.arange(n)
    while todo.size:
        tr = xm[todo]*rng.random(todo.size)**(1/3)
        ok = rng.random(todo.size) < np.sqrt(np.maximum(1 - np.interp(tr, X0, P0)/E[todo], 0))
        x[todo[ok]] = tr[ok]; todo = todo[~ok]
    v = np.sqrt(2*np.maximum(E - np.interp(x, X0, P0), 0))
    return x, v, sgn, mass, neg, phi, f

def onsky(x, v, rng):
    return x*np.sqrt(1 - rng.uniform(-1, 1, x.size)**2), v*rng.uniform(-1, 1, x.size)

def drawn(hf, n, rng):
    """(spread with f as it is, spread and half-light radius if places with f < 0 are left empty, ...)"""
    x, v, s, mass, neg, _, _ = draw(hf, n, rng)
    R, vl = onsky(x, v, rng); i = R < 1
    full = math.sqrt((s*vl*vl)[i].sum()/s[i].sum())
    g = s > 0; rh = np.median(R[g]); j = g & (R < rh)
    return full, math.sqrt(np.mean(vl[j]**2)), rh, mass, neg, s[i].sum()/s.sum()

def orbits(hf, sA, rng, n=20000, turns=24, dt=0.01):
    x, v, s, *_ = draw(hf, n, rng); x, v = x[s > 0], v[s > 0]
    def ball(r):
        c = rng.uniform(-1, 1, r.size); p = rng.uniform(0, 2*math.pi, r.size); q = np.sqrt(1 - c*c)
        return (r*np.array([q*np.cos(p), q*np.sin(p), c])).T
    q, u = ball(x), ball(v); xs = np.concatenate([[0], np.exp(np.linspace(-12, 12, 4001))]); hs = hf(np.maximum(xs, 1e-9))
    def acc(q):
        r = np.sqrt((q*q).sum(1)) + 1e-12
        return -(np.interp(r, xs, hs)/r)[:, None]*q
    def read(q, u):
        out = []
        for k in range(3):
            i = (q*q).sum(1) - q[:, k]**2 < 1
            out.append((np.sum(u[i, k]**2), i.sum()))
        return np.array(out).sum(0)
    h = dt/sA; a = acc(q); first = read(q, u); late = np.zeros(2); N = int(turns/dt)
    for k in range(N):
        u = u + 0.5*h*a; q = q + h*u; a = acc(q); u = u + 0.5*h*a
        if k >= N//2 and k % 20 == 0: late += read(q, u)
    return math.sqrt(first[0]/first[1]), math.sqrt(late[0]/late[1])

# ---------------------------------------------------------------- the page's counting
S = so.satellites()
NAME = [s['name'] for s in S]
RH, SIG, ESIG, MS = (np.array([float(s[k]) for s in S]) for k in ('Rh', 'sig', 'esig', 'Ms'))
CL = np.array([bool(s['classical']) for s in S]); ALL = np.ones(len(S), bool)

def predict(foot, d0=D0, law=False, edge=None, ml=1.0, whole=False):
    d = np.broadcast_to(d0, RH.shape)
    return np.array([spread(pull(X, ml*MS[i], RH[i], A0[foot], d[i], law, edge), whole) for i in range(len(S))])
def off(p, m=SIG):
    return (m - p)/np.sqrt(ESIG**2 + (0.1*p)**2)
def score(p, m=SIG, k=ALL):
    return float(np.median(np.log10(m/p)[k])), int((np.abs(off(p, m))[k] >= 3).sum())
def word(g, n3, gl):
    return GIVES if abs(g) <= 0.10 and n3 <= 3 else PART if abs(g) <= 0.5*abs(gl) else NOHELP
def slope(p):
    a, y = np.log10(RH), np.log10(SIG/p); b, c = np.polyfit(a, y, 1)
    return b, math.sqrt(((y - b*a - c)**2).sum()/(a.size - 2)/((a - a.mean())**2).sum())
def h_ratio(gyr):                                           # H/H0 that long ago, flat, closed form
    rl, th = math.sqrt(1 - OM), 977.7922/H0
    t0 = th*2/(3*rl)*math.asinh(math.sqrt((1 - OM)/OM))
    return rl/np.tanh(1.5*rl*(t0 - gyr)/th)

def main():
    rng = np.random.default_rng(20261224); fails = []
    def check(label, ok, text):
        print(f"  {'PASS' if ok else 'FAIL'}  {label}: {text}")
        if not ok: fails.append(label)
    print('FWT1B, blind second program for question 1 of FWT1; information only; adopts nothing')
    for fn in ('sdr1_orbits.py', 'sdr1_runs_canonical_main.jsonl', 'sdr1_runs_alt_main.jsonl'):
        print('  read', fn, hashlib.sha256(open(os.path.join(SDR, fn), 'rb').read()).hexdigest()[:12])
    gyr = {}
    for f in FEET:
        d = {}
        for l in open(os.path.join(SDR, f'sdr1_runs_{f}_main.jsonl')):
            if l.strip(): r = json.loads(l); d[r['name']] = r.get('gyr') or 0.0
        gyr[f] = np.array([d.get(n, 0.0) for n in NAME])

    print('\nKNOWN ANSWERS')
    k = math.pi/16*(1 - 2**-1.5)                            # closed form, Plummer ball alone, R < a
    r = [spread(RH[i]*stars(X, MS[i], RH[i]))/math.sqrt(k*G*MS[i]/RH[i]) - 1 for i in range(len(S))]
    check('(1) stars alone, one integral', max(map(abs, r)) < 0.01, f'worst of 26 against the closed form {max(map(abs, r)):.1e}')
    ball = lambda x: x/(1 + x*x)**1.5
    b = drawn(ball, 400000, rng)
    check('(1) stars alone, drawn stars', abs(b[0]/math.sqrt(k) - 1) < 0.01, f'{b[0]/math.sqrt(k) - 1:+.4f}; mass back {b[3]:.4f}; share with f < 0 {abs(b[4]):.1e}')
    r = spread(X)/math.sqrt(math.log(2)) - 1
    check('(1b) pull growing as radius, s^2 = ln 2', abs(r) < 1e-4, f'{r:+.1e}')
    w2 = max(np.max(np.abs(solve_E(e, 0.0)/law_E(e) - 1)) for f in FEET for i in range(len(S)) for e in [stars(X, MS[i], RH[i])/A0[f]])
    g2 = max(np.max(np.abs(predict(f, 0.0)/predict(f, law=True) - 1)) for f in FEET)
    check('(2) D0 = 0 gives the law back', max(w2, g2) < 1e-10, f'pull {w2:.1e}, spread {g2:.1e}')
    w3 = 0
    for f in FEET:
        for i in range(len(S)):
            h = pull(X, MS[i], RH[i], A0[f])/RH[i]; E = h/A0[f]
            w3 = max(w3, np.max(np.abs(stars(X, MS[i], RH[i]) + A0[f]*D_of(E, D0) - A0[f]*E)/(A0[f]*E)))
    check('(3) push against pull', w3 < 1e-6, f'worst {w3:.1e} over all radii, 26 satellites, both footings')
    x2, wt2, _ = nodes(2)
    r = max(abs(math.sqrt(2*np.sum(wt2*pull(x2, MS[i], RH[i], A0[f])))/spread(pull(X, MS[i], RH[i], A0[f])) - 1) for f in FEET for i in range(len(S)))
    check('grid twice as fine', r < 1e-4, f'worst {r:.1e}')

    f0 = distribution(lambda x: np.ones_like(x))[1][0]       # constant pull: f at rest in the centre
    g_ = math.gamma; z0 = 2.5*g_(.25)*g_(4.25)/g_(4.5)*(6/13 - 1)/(math.sqrt(8)*math.pi**2)
    check('constant pull, f at the centre', abs(f0/z0 - 1) < 0.03, f'{f0:+.4f}, closed form {z0:+.4f}: below zero, so strictly no such ball exists; the share of stars this touches is under route B')
    print('\nROUTE B, 400,000 drawn stars for each satellite, against route A')
    for law in (False, True):
        for f in FEET:
            A = predict(f, law=law)
            B = np.array([drawn(lambda x: pull(x, MS[i], RH[i], A0[f], D0, law), 400000, rng) for i in range(len(S))])
            d = B[:, 0]/A - 1; e = B[:, 1]/A - 1
            check(f"{'law' if law else 'threshold'}, {f}", np.max(np.abs(d)) < 0.01, f'worst {np.max(np.abs(d)):.4f}, mean {d.mean():+.4f}, mass back within {np.max(np.abs(B[:, 3] - 1)):.4f}')
            print(f'        share of stars where f < 0 at most {B[:, 4].max():.1e}; with those places left empty: spread {e.min():+.4f} to {e.max():+.4f}, half-light radius x {B[:, 2].min():.4f} to {B[:, 2].max():.4f}')
    for n in ('bootes_1', 'segue_1'):
        i = NAME.index(n); hf = lambda x: pull(x, MS[i], RH[i], A0['canonical']); sA = spread(hf(X))
        a, z = orbits(hf, sA, rng)
        check(f'route C, orbits, {n}', abs(z/sA - 1) < 0.02, f'drawn {a/sA - 1:+.4f}, after 12 to 24 crossings {z/sA - 1:+.4f} of route A (line here 2 per cent)')

    P = {f: predict(f) for f in FEET}; L = {f: predict(f, law=True) for f in FEET}
    N = np.array([spread(pull_nfw(X, MS[i], RH[i])) for i in range(len(S))])
    print('\nTABLE (km/s; off = (measured - predicted)/error, error = measured one and 10 per cent of the prediction)')
    print(f"{'name':17s}{'Rh pc':>6s}{'measured':>15s}{'canon':>7s}{'alt':>7s}{'off c':>7s}{'off a':>7s} |{'law c':>7s}{'law a':>7s}{'off c':>7s}{'off a':>7s} |{'halo':>6s}{'off':>6s}")
    oc, oa, lc, la, on = off(P['canonical']), off(P['alt']), off(L['canonical']), off(L['alt']), off(N)
    for i in np.argsort(RH):
        print(f"{NAME[i] + ('*' if CL[i] else ''):17s}{1000*RH[i]:6.0f}{SIG[i]:8.2f} +-{ESIG[i]:5.2f}{P['canonical'][i]:7.2f}{P['alt'][i]:7.2f}{oc[i]:7.1f}{oa[i]:7.1f} |{L['canonical'][i]:7.2f}{L['alt'][i]:7.2f}{lc[i]:7.1f}{la[i]:7.1f} |{N[i]:6.2f}{on[i]:6.1f}")
    print('  * = one of the classical nine')

    for f in FEET:
        dz = D0*h_ratio(gyr[f])
        print(f'\n{f.upper()}   (G, N3 with the threshold | G, N3 of the law without it)')
        rows = [('THE PAGE', {}, {}, SIG, ALL), ('stars 1 per light', dict(ml=.5), dict(ml=.5), SIG, ALL),
                ('stars 4 per light', dict(ml=2.), dict(ml=2.), SIG, ALL), ('D0 at arrival', dict(d0=dz), {}, SIG, ALL),
                ('edge at 3 Rh', dict(edge=3.), dict(edge=3.), SIG, ALL), ('speeds one error lower', {}, {}, SIG - ESIG, ALL),
                ('classical nine', {}, {}, SIG, CL), ('faint seventeen', {}, {}, SIG, ~CL)]
        words = []
        for lab, a, b, m, kk in rows:
            g, n = score(predict(f, **a), m, kk); gl, nl = score(predict(f, law=True, **b), m, kk)
            words.append(word(g, n, gl))
            print(f'  {lab:24s}{g:+.3f} {n:3d}  |{gl:+.3f} {nl:3d}   half {abs(gl)/2:.3f}   {words[-1]}')
        turn = [rows[j][0] for j in range(1, 6) if words[j] != words[0]]
        print(f"  WORD: {words[0]}{', FRAGILE: turned by ' + '; '.join(turn) if turn else ', not fragile'}")
        print(f'  D0 at arrival: {dz.min():.4f} to {dz.max():.4f}')
        far = [f'{NAME[i]} {off(P[f])[i]:+.1f}' for i in np.argsort(-np.abs(off(P[f]))) if abs(off(P[f])[i]) >= 3]
        print('  3 errors or more off:', ', '.join(far) or 'none')
        y, yl = np.log10(SIG/P[f]), np.log10(SIG/L[f]); one = [np.delete(np.arange(26), i) for i in range(26)]
        g1 = [np.median(y[j]) for j in one]; o = np.abs(off(P[f]))
        print('  nearest to the 3 error line:', ', '.join(f'{NAME[i]} {off(P[f])[i]:+.3f}' for i in np.argsort(np.abs(o - 3))[:5]))
        def turns(step):
            for k in range(1, 401):
                q = P[f]*(1 + step*k)
                if word(*score(q), score(L[f])[0]) != words[0]: return f'{100*step*k:+.2f} per cent ({word(*score(q), score(L[f])[0])}, N3 {score(q)[1]})'
            return 'not within 20 per cent'
        print(f'  the word turns if every prediction is moved by {turns(-0.0005)} or by {turns(0.0005)}')
        lim = D0/(1 - D0)*(1 - EPS) - D0
        print(f'  threshold rules at every radius in {sum(np.max(stars(X, MS[i], RH[i]))/A0[f] < lim for i in range(26))} of 26')
        w1 = {word(np.median(y[j]), int((o[j] >= 3).sum()), np.median(yl[j])) for j in one}
        print(f"  leave one out: G {min(g1):+.3f} to {max(g1):+.3f}; words: {', '.join(sorted(w1))}")
        for lab, p in (('threshold', P[f]), ('law', L[f])):
            print('  slope of log(measured/predicted) with log Rh, %s: %+.3f +- %.3f' % ((lab,) + slope(p)))
        sg, sn = score(predict(f, 10*D0)); sw = word(sg, sn, score(L[f])[0])
        check('sabotage, D0 = 0.741', sw != GIVES, f'G {sg:+.3f}, N3 {sn}, word {sw}')
        g, n = score(predict(f, edge=3.)); print(f'  other reading, edge row against the law with no edge: {word(g, n, score(L[f])[0])}')
        g, n = score(predict(f, whole=True)); gl = score(predict(f, law=True, whole=True))[0]
        q = off(predict(f, whole=True)); q = ', '.join(f'{NAME[i]} {q[i]:+.1f}' for i in np.argsort(-np.abs(q)) if abs(q[i]) >= 3)
        print(f'  other reading, spread of the whole ball, not only inside Rh: G {g:+.3f}, N3 {n}, G_law {gl:+.3f}, {word(g, n, gl)}; off: {q}')
        g, n = score(predict(f, D0*h_ratio(gyr[f])**2)); print(f'  other reading, D0 as H squared at arrival: G {g:+.3f}, N3 {n}, {word(g, n, score(L[f])[0])}')

    g, n = score(N); print(f'\nBESIDE, NO VOTE: ordinary halo of 1e9 Msun, concentration 21, plus the stars: G {g:+.3f}, N3 {n}; slope %+.3f +- %.3f' % slope(N))
    print('  3 errors or more off:', ', '.join(f'{NAME[i]} {on[i]:+.1f}' for i in np.argsort(-np.abs(on)) if abs(on[i]) >= 3) or 'none')
    print('  the same halo without the pull of the stars: G %+.3f, N3 %d' % score(np.array([spread(pull_nfw(X, MS[i], RH[i], own=0.0)) for i in range(len(S))])))
    for lab, k in (('classical nine', CL), ('faint seventeen', ~CL)): print('  %s: G %+.3f, N3 %d' % ((lab,) + score(N, SIG, k)))
    print(f"\nCHECKS: {'all passed' if not fails else 'FAILED: ' + '; '.join(fails)}")
    print('FWT1B; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled')
    return 1 if fails else 0

if __name__ == '__main__':
    sys.exit(main())
