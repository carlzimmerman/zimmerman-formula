"""Speed, forecast, taking-out, crowding number, slope and errors (PAGE.md sections 4 to 6). Blind second program."""
import json, os
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE))
NUM = json.load(open(os.path.join(HERE, 'given', 'numbers.json')))
G = 4.30091e-6                      # kpc (km/s)^2 / Msun
KPC = 3.0856775814913673e19         # m
A0 = {'canonical': 9.36e-11, 'alt': 1.13e-10}
CKMS = 299792.458
# numpy with Apple's Accelerate raises empty floating point flags in matmul; the results are checked to be finite instead
np.seterr(divide='ignore', over='ignore', invalid='ignore')
END = 'Adopts nothing. kappa = 1/2 FITTED; not theory closed.'
GH = np.polynomial.hermite_e.hermegauss(7)

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d)*np.cos(a), np.cos(d)*np.sin(a), np.sin(d)]

# ---------- speed and law ----------
def mbx(lms, lmhi):
    lmg = lmhi + np.log10(1.33); mb = np.log10(10**lms + 10**lmg)
    return mb, lmg - lms - np.polyval(NUM['usual_gas_share'], np.clip(mb, 8.5, 11.5))
def logv(d, tel, x):
    p = NUM['width_fashi' if tel != 'A' else 'width_alfalfa']
    return np.log10(150.) + p['p0'] + p['p1']*np.log10(d.W.values/(2*np.sin(np.radians(d.inc.values)))/150.) + NUM['lean']*x
def loglaw(lms, lmhi, a0):
    """log V of the law at the ring; a0 in m/s^2"""
    r = 1.10*10**(0.506*lmhi - 3.293)/2
    b = G*(1.12*10**lms + 1.28*1.33*10**lmhi)/r
    a = a0*KPC/1e6                  # (km/s)^2 per kpc
    return 0.5*np.log10((b + np.sqrt(b*b + 4*a*r*b))/2)
def moved(lms, lmhi, egas, h=0.15, st=0.02):
    """each log mass moved by error^2 times the slope of ln(density) of the sample itself"""
    lo1, lo2 = lms.min()-1, lmhi.min()-1
    n1, n2 = int((lms.max()+1-lo1)/st)+2, int((lmhi.max()+1-lo2)/st)+2
    H, e1, e2 = np.histogram2d(lms, lmhi, bins=[n1, n2], range=[[lo1, lo1+n1*st], [lo2, lo2+n2*st]])
    F = gaussian_filter(H, h/st, truncate=6); L = np.log(np.maximum(F, 1e-12))
    g1, g2 = np.gradient(L, st)
    i, j = ((lms-lo1)/st).astype(int), ((lmhi-lo2)/st).astype(int)
    return lms + 0.12**2*g1[i, j], lmhi + egas**2*g2[i, j]
def forecast(d, tel, a0, lms=None, lmhi=None, move=True, sharp=False):
    lms = d.lms.values if lms is None else lms; lmhi = d.lmhi.values if lmhi is None else lmhi
    if tel == 'A': eg = np.full(len(d), 0.06)
    else:
        e = pd.to_numeric(d.egas).values; e = np.where(np.isfinite(e), np.clip(e, 0, 0.3), 0.05); eg = np.hypot(e, 0.05)
    m, h = moved(lms, lmhi, eg) if move else (lms, lmhi)
    def av(a):
        if sharp: return loglaw(m, h, a)
        w = GH[1]/GH[1].sum()
        return sum(wi*loglaw(m+0.12*zi, h, a) for zi, wi in zip(GH[0], w))
    return av(a0), (av(a0*10**0.1) - av(a0*10**-0.1))/0.2

# ---------- crowding ----------
class Big:
    def __init__(s, MK=-24., Dhi=140., other=None):
        t = pd.read_csv(os.path.join(TOP, 'real_research/data/2mrs_catalog.csv')).dropna()
        L, B = np.radians(264.02), np.radians(48.25)
        # galactic place of each galaxy from J2000
        ag, dg, lc = np.radians(192.85948), np.radians(27.12825), np.radians(122.93192)
        a, de = np.radians(t.RAJ2000.values), np.radians(t.DEJ2000.values)
        sb = np.sin(dg)*np.sin(de) + np.cos(dg)*np.cos(de)*np.cos(a-ag)
        l = lc - np.arctan2(np.cos(de)*np.sin(a-ag), np.cos(dg)*np.sin(de) - np.sin(dg)*np.cos(de)*np.cos(a-ag))
        b = np.arcsin(sb)
        v = t.cz.values + 369.8*(np.sin(b)*np.sin(B) + np.cos(b)*np.cos(B)*np.cos(l-L))
        D = v/70.; k = (D >= 5) & (D <= Dhi)
        M = np.where(k, t.Ktmag.values - 5*np.log10(np.maximum(D, 1e-3)) - 25, 99)
        k &= M < MK
        s.u = unit(t.RAJ2000.values[k], t.DEJ2000.values[k]); s.D = D[k]; s.cz = t.cz.values[k]; s.M = M[k]
        s.b = np.degrees(b[k]); s.tree = cKDTree(s.u*s.D[:, None]); s.sky = cKDTree(s.u); s.n = k.sum()
    def own(s, ra, dec, cz):
        c = 2*np.sin(np.radians(1/60.)/2)
        return [[j for j in l if abs(s.cz[j]-v) <= 300] for l, v in zip(s.sky.query_ball_point(unit(ra, dec), c), cz)]
    def count(s, u, D, own, R=8.):
        D = np.asarray(D, float)
        l = s.tree.query_ball_point(u*D[:, None], R)
        if own is None: return np.array([len(x) for x in l], float)
        return np.array([len(x) - sum(j in x for j in o) for x, o in zip(l, own)], float)
def overmean(N, D, use):
    p = np.polyfit(D[use], N[use], 2); m = np.maximum(np.polyval(p, D), 0.1)
    return N/m, m

# ---------- taking out ----------
def design(d, xg, stepdec=True, extra=(), dec2=False, minside=30, inc=None):
    """terms of the miss e, and the mass step of each disc"""
    mb = d.mb.values; k = np.clip(((mb-9)/0.25+1e-9).astype(int), 0, 9); X = []
    for i in range(10):
        s = k == i
        if s.sum() == 0: continue
        X.append(s*1.)
        if s.sum() >= 60: X.append(s*(mb-mb[s].mean())/0.25)
    def z(v): return (v-v.mean())/v.std()
    t = z(d.inc.values); L = z(np.log10(d.D.values)); x = z(xg)
    X += [x, x*x, t, t*t, L, L*L, L**3]
    N = d.dec.values > 32.375
    if stepdec and min(N.sum(), (~N).sum()) >= minside: X.append(N*1.)
    if dec2: q = z(d.dec.values); X += [q, q*q]
    for v in extra: q = z(np.asarray(v, float)); X += [q, q*q]
    return np.array(X).T, k
def spread(r, k):
    s = np.empty(len(r)); al = 1.4826*np.median(np.abs(r-np.median(r)))
    for i in np.unique(k):
        q = k == i
        s[q] = 1.4826*np.median(np.abs(r[q]-np.median(r[q]))) if q.sum() >= 10 else al
    return s
def robust(X, e, k, it=12, c=1.5):
    """Huber fit, spread by mass step"""
    s = np.full(len(e), e.std()); w = np.ones(len(e))
    for _ in range(it):
        W = np.sqrt(w)/s; b = np.linalg.lstsq(X*W[:, None], e*W, rcond=None)[0]
        r = e - X@b; s = spread(r, k); w = np.minimum(1, c/np.maximum(np.abs(r)/s, 1e-9))
    return b, r, s
def groups(d, byside=True):
    D = d.D.values; q = np.argsort(np.argsort(D, kind='stable'), kind='stable')*10//len(D)
    return q*2 + ((d.dec.values > 32.375) if byside else 0)
def demean(u, g):
    n = np.bincount(g, minlength=20); return u - (np.bincount(g, u, minlength=20)/np.maximum(n, 1))[g]
def takeout(X, k, g, e, cut=3.):
    b, r, s = robust(X, e, k); return demean(np.clip(r/s, -cut, cut), g), s, b
def dummies(g): return (g[:, None] == np.unique(g)[None]).astype(float)

# ---------- slope and its errors ----------
class Slope:
    """u = q (S/s) y + m (S/s) + terms/s + group levels; only q is kept. Redraws of cubes refit everything."""
    def __init__(s, u, y, S, sp, X, g, pos, boot=True, nb=1000, side=40., seed=11, draws=None):
        t = S/sp; Z = np.c_[t*y, t, X/sp[:, None], dummies(g)]
        n = np.sqrt((Z**2).sum(0)); Z = Z[:, n > 1e-9]; s.nrm = n[0]; Z = Z/n[n > 1e-9]
        s.Z = Z; s.ga = g; s.u = u; s.n = len(u); p = Z.shape[1]
        s.A = Z.T@Z; s.h = np.linalg.pinv(s.A, rcond=1e-10, hermitian=True)[0]
        s.v = Z@s.h/s.nrm; s.boots = []; assert np.isfinite(s.v).all() and np.isfinite(u).all()
        if boot:
            for c, C in cubes(pos, nb, side, seed) if draws is None else draws:
                K = C.shape[1]; o = np.argsort(c, kind='stable'); cu, st = np.unique(c[o], return_index=True)
                Zo = Z[o]; E = np.r_[st, len(o)]
                gr = np.array([(Zo[i:j].T@Zo[i:j]).ravel() for i, j in zip(E[:-1], E[1:])])
                Cn = C[:, cu].astype(float); A = (Cn@gr).reshape(-1, p, p)
                rhs = np.zeros((len(A), p, 1)); rhs[:, 0, 0] = 1
                hb = np.linalg.solve(A + 1e-9*np.eye(p), rhs)[:, :, 0]
                assert np.isfinite(hb).all(); s.boots.append((o, st, Cn, hb/s.nrm))
    def q(s, u=None): return float(s.v@(s.u if u is None else u))
    def bq(s, u=None):
        """slopes of the redraws, one row per shift"""
        u = s.u if u is None else u; R = []
        for o, st, Cn, hb in s.boots:
            gz = np.add.reduceat((s.Z*u[:, None])[o], st, axis=0)
            R.append(((hb@gz.T)*Cn).sum(1))
        return np.array(R)
    def shuf(s, n=1000, seed=5, u=None):
        rng = np.random.default_rng(seed); u = s.u if u is None else u; r = np.empty(n)
        for i in range(n): r[i] = s.v@u[perm(s.ga, rng)]
        return r
def perm(g, rng):
    p = np.arange(len(g)); 
    o1 = np.lexsort((rng.random(len(g)), g)); o0 = np.argsort(g, kind='stable'); p[o0] = o1; return p
def cubes(poslist, nb=1000, side=40., seed=11, nshift=8):
    """whole cubes drawn again; one list of cubes for all the discs given"""
    rng = np.random.default_rng(seed); out = []
    for j in range(nshift):
        sh = np.array([(j >> i) & 1 for i in range(3)])*side/2
        c = np.floor((poslist+sh)/side).astype(int)+1000
        _, c = np.unique(c[:, 0]*10**8+c[:, 1]*10**4+c[:, 2], return_inverse=True); K = c.max()+1
        out.append((c, rng.multinomial(K, np.full(K, 1./K), nb)))
    return out
def pos(d): return unit(d.ra, d.dec)*d.D.values[:, None]

# ---------- one sample prepared; pair of telescopes ----------
class Prep:
    def __init__(s, d, tel, a0, big, own=None, stepdec=True, byside=True, dec2=False, extra=(), cut=3., lms=None):
        d = d.copy()
        if lms is not None:
            d['lms'] = lms; d['mb'], d['x'] = mbx(d.lms, d.lmhi); d = d[(d.mb >= 9) & (d.mb <= 11.5)]
        s.d = d = d.reset_index(drop=True); s.tel = tel; s.cut = cut
        s.lv = logv(d, tel, d.x.values); s.ll, s.S = forecast(d, tel, a0); s.e = s.lv - s.ll
        s.X, s.k = design(d, d.x.values, stepdec, [d[c].values for c in extra], dec2)
        s.g = groups(d, byside); s.pos = pos(d); s.u_, s.s, s.b = takeout(s.X, s.k, s.g, s.e, cut)
        s.D = d.D.values; s.use = (s.D >= 20) & (s.D <= 120)
        s.own = big.own(d.ra, d.dec, d.cz); s.big = big
        s.N = big.count(unit(d.ra, d.dec), s.D, s.own)
        s.n, s.Nm = overmean(s.N, s.D, s.use); s.y = np.log10(1+s.n)
    def slope(s, use=None, y=None, u=None, sp=None, **k):
        use = s.use if use is None else use; y = s.y if y is None else y; u = s.u_ if u is None else u; sp = s.s if sp is None else sp
        return Slope(u[use], y[use], s.S[use], sp[use], s.X[use], s.g[use], s.pos[use], **k)
def pairdraws(pa, pb, seed=11, nb=1000):
    """the same cubes for both telescopes"""
    dr = cubes(np.r_[pa, pb], nb, seed=seed); n = len(pa)
    return [(c[:n], C) for c, C in dr], [(c[n:], C) for c, C in dr]
def result(slopes, seed=5):
    """slopes: list of Slope made with the same draws. Returns list of dicts, the last for all together."""
    out, B, Q, H = [], [], [], []
    for i, s in enumerate(slopes):
        b = s.bq(); h = s.shuf(seed=seed+i); q = s.q(); eb = float(np.median(b.std(1))); eh = float(h.std())
        e = max(eb, eh); out.append(dict(q=q, err=e, z=q/e, eboot=eb, eshuf=eh, n=s.n)); B.append(b); H.append(h); Q.append(q)
    if len(slopes) > 1:
        w = np.array([1/o['err']**2 for o in out]); w /= w.sum()
        q = float(w@Q); eb = float(np.median(sum(wi*b for wi, b in zip(w, B)).std(1))); eh = float(sum(wi*h for wi, h in zip(w, H)).std())
        e = max(eb, eh); out.append(dict(q=q, err=e, z=q/e, eboot=eb, eshuf=eh, n=sum(o['n'] for o in out)))
    return out
def both(pf, pa, uf=None, ua=None, yf=None, ya=None, uuf=None, uua=None, nb=1000):
    uf = pf.use if uf is None else uf; ua = pa.use if ua is None else ua
    da, db = pairdraws(pf.pos[uf], pa.pos[ua], nb=nb)
    return [pf.slope(uf, yf, uuf, draws=da), pa.slope(ua, ya, uua, draws=db)]
def fmt(o): return '%+.4f +- %.4f (cubes %.4f, shuffles %.4f) z %+.2f n %d' % (o['q'], o['err'], o['eboot'], o['eshuf'], o['z'], o['n'])
class Log:
    def __init__(s, name): s.f = open(os.path.join(HERE, name), 'w')
    def __call__(s, *x): print(*x, flush=True); print(*x, file=s.f, flush=True)
    def close(s): s(END); s.f.close()
def load(k): return pd.read_pickle(os.path.join(HERE, 'scratch', 's_%s.pkl' % k))
