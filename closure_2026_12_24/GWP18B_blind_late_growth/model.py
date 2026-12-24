"""GWP18B: a disc or lens whose cold charge came late and may run short. Tables of the miss and of the light from halos.py's runs, and the word.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import PchipInterpolator
import halos as HL
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..'); EXT = HL.E
FT = ('canonical', 'alt'); AK = dict(canonical=2888.307771, alt=3490.54384)          # a0 in (km/s)^2 / kpc, as in GWP17
G18, G16 = os.path.join(EXT, 'runs'), os.path.join(ROOT, '_external_data', 'gwp16')
ETA, LAM = (0., 1., 2., 3., 4.5, 7.), (0., .15, .3, .47, .67, 1., 1.5); CEIL = .47
XA, AA = (5.41, 8., 12.5, 20., 30., 60.), (.25, .5, .7, 1., 1.4, 2.8); MM = (1e10, 1e11)
VAR = {'': {}, 'middle growth 0.5': dict(mid=.5), 'middle growth 1': dict(mid=1.), 'runs of 1e10 alone': dict(mm=(1e10,)), 'runs of 1e11 alone': dict(mm=(1e11,))}
GN = 4.300917e-6                                                                      # (km/s)^2 kpc / Msun
LX = np.linspace(np.log(.0059), np.log(1.), 160)
MID = np.poly1d(json.load(open(os.path.join(ROOT, 'closure_2026_12_22', 'GSH1_gas_share_of_equal_discs', 'gsh1_width.json')))['mid'])
RH = {1e10: 4., 1e11: 8.}
def late_share(Ms, Mg): return np.log10(Mg / Ms) - MID(np.clip(np.log10(Ms + Mg), 8.5, 11.5))
_r = {}
def raw(ft, M, X, a, src='own', **k):
    """ordinary pull over a0, miss of the pull in dex, shells (radius, mass)"""
    key = (ft, M, X, a, src, tuple(k.items()))
    if key not in _r:
        if src.startswith('own'):      # own: seed 1; own2: seed 2 (an attack, no vote)
            p = HL.name(ft, M, X, a, seed=2 if src == 'own2' else 1, **k); t = dict(q.split('=', 1) for q in open(p + '.txt').read().split() if '=' in q); d, r = (np.array(t[c].split(','), float) for c in ('lm', 'r'))
            x = GN * M / (r + RH[M] / (1 + 2 ** .5)) ** 2 / AK[ft]; s = np.loadtxt(p + '.shells', usecols=(0, 2)).T
        else:
            z = np.load('%s/%s_%g_%g_%g.npz' % (G16, ft, M, X, a)); d = z['d']; y = z['g'] / 10 ** d / AK[ft]; x = y * y / (1 + y); s = np.array([z['r'], z['m']])
        _r[key] = x, d, s
    return _r[key]
def curve(*a, **k): x, d, _ = raw(*a, **k); o = np.argsort(x); return np.interp(LX, np.log(x[o]), d[o])
class Table:
    """f[pull or mass.., X, a]: straight lines in log X and log a between the runs; growth is not told apart from X 30 on; flat 'mean': the mean of growths 0.5 and 1 everywhere, GWP17's rule"""
    def __init__(s, cell, flat=False, smooth=False, src='own', only=None):
        """cell(X, a) -> array"""
        ax = AA if src.startswith('own') and not flat else (.5, 1.)
        if only: ax = only
        half = lambda X: .5 * (cell(X, .5) + cell(X, 1.)); T = np.array([[half(X) if flat or X >= 30 else cell(X, a) for a in ax] for X in XA]); s.X, s.a = np.log(XA), np.log(ax)
        if smooth:
            u, w = np.linspace(s.X[0], s.X[-1], 61), np.linspace(s.a[0], s.a[-1], 61); T = PchipInterpolator(s.X, T, axis=0)(u); T = PchipInterpolator(s.a, T, axis=1)(w); s.X, s.a = u, w
        s.T = T
    @staticmethod
    def at(ax, v): v = np.clip(v, ax[0], ax[-1]); i = np.clip(np.searchsorted(ax, v, side='right') - 1, 0, len(ax) - 2); return i, (v - ax[i]) / (ax[i + 1] - ax[i])
    def __call__(s, X, a, i, h):
        """i, h: place and share between two entries on the first axis of a cell"""
        jx, hx = s.at(s.X, np.log(X)); ja, ha = s.at(s.a, np.log(a)); o = 0.; full = s.T.ndim == 4; w_ = (lambda w: w[..., None]) if full else (lambda w: w)
        for p, wp in ((0, 1 - hx), (1, hx)):
            for q, wq in ((0, 1 - ha), (1, ha)):
                for k, wk in ((0, 1 - h), (1, h)): o = o + w_(wp * wq * wk) * s.T[jx + p, ja + q, i + k]
        return o
_t = {}
def miss_table(ft, mm=MM, **k):
    key = ('m', ft, mm, tuple(sorted(k.items())))
    if key not in _t: src = k.get('src', 'own'); _t[key] = Table(lambda X, a: np.mean([curve(ft, M, X, a, src) for M in mm], 0), **k)
    return _t[key]
class Law:
    """model for the disc readings. bare: the law with no miss at all"""
    def __init__(s, ft, eta=0., lam=0., mid=.7, mm=MM, bare=False, **k): s.ft, s.eta, s.lam, s.mid, s.bare = ft, eta, lam, mid, bare; s.t = None if bare else miss_table(ft, mm, **k)
    def supply(s, Ms, Mg): return 5.41 * (1 + s.eta * Ms / (Ms + Mg))
    def growth(s, Ms, Mg): return s.mid * 10 ** (s.lam * late_share(Ms, Mg))
    def miss(s, x, Ms, Mg): i, h = Table.at(LX, np.log(np.maximum(x, 1e-9))); return s.t(s.supply(Ms, Mg), s.growth(Ms, Mg), i, h)
    def logv(s, T):
        """log speed at rings r (kpc), V^2 of stars st and gas gs, masses Ms and Mg"""
        g = (T['st'] + T['gs']) / T['r']; a = AK[s.ft]; v = .5 * np.log10(T['r'] * (g / 2 + np.sqrt(g * g / 4 + a * g))); return v if s.bare else v + .5 * s.miss(g / a, T['Ms'], T['Mg'])
# ---- light
RHOC = 3 * (100 * .674) ** 2 / (8 * np.pi * GN) / 1e6 * (.0224 / .674 ** 2) * 5.41     # mean cold density today, Msun / kpc^3
RP = np.exp(np.linspace(np.log(1.5), np.log(6000.), 560))
def bend(ft, M, X, a, src='own'):
    """radius times excess surface density (Msun / pc^2) at RP: shells seen in projection, less the mean density out to the last shell; the galaxy itself as a point.
    The surface density comes from the slope of the projected mass: a parabola fitted over 13 points (0.18 in log radius)"""
    r, m = raw(ft, M, X, a, src)[2]; o = np.argsort(r); r, m = r[o], m[o]; c = np.r_[0, np.cumsum(m)]; j = np.searchsorted(r, RP); ro = r[-1]
    P = np.array([c[k] + np.sum(m[k:] * (1 - np.sqrt(1 - (R / r[k:]) ** 2))) for R, k in zip(RP, j)]) - 4 * np.pi / 3 * RHOC * (ro ** 3 - np.clip(ro ** 2 - RP ** 2, 0, None) ** 1.5)
    from scipy.signal import savgol_filter; S = savgol_filter(P, 13, 2, deriv=1, delta=np.log(RP[1] / RP[0])) / (2 * np.pi * RP ** 2)
    return RP * ((P + M) / (np.pi * RP ** 2) - S) / 1e6
LM = np.arange(7.5, 12.81, .02)
_b = {}
def rings_of(ft, M0, X, a, src, ring, RM):
    """rings of lenses of mass 10^LM: lengths go as root M"""
    k = (ft, M0, X, a, src)
    if k not in _b: y = bend(ft, M0, X, a, src); x = RM[None] / np.sqrt(10 ** LM / M0)[:, None]; _b[k] = ring(np.interp(np.log(x), np.log(RP), y) / x)
    return _b[k]
class Light:
    def __init__(s, ft, ring, RM, mm=MM, src='own', **k): s.ft, s.mm = ft, mm; s.t = [Table(lambda X, a: rings_of(ft, M0, X, a, src, ring, RM), src=src, **k) for M0 in mm]
    def __call__(s, M, Ms, Mg, eta, lam, mid=.7):
        """M: mass that gives the spin (sets the size); supply and growth go with the listed stars and gas"""
        X, a = 5.41 * (1 + eta * Ms / (Ms + Mg)), mid * 10 ** (lam * late_share(Ms, Mg)); i, h = Table.at(LM, np.log10(M)); q = [t(X, a, i, h) for t in s.t]
        if len(q) == 1: return q[0]
        w = np.clip(np.log10(M / 1e10), 0, 1)[:, None]; return (1 - w) * q[0] + w * q[1]
# ---- the word
FE, FL = np.linspace(0, 7, 701), np.linspace(0, 1.5, 301)
def fine(z):
    """a table over ETA x LAM, straight lines between its values"""
    z = np.asarray(z, float); i, h = Table.at(np.array(ETA), FE); j, g = Table.at(np.array(LAM), FL); h, g = h[:, None], g[None]; return (1 - h) * (1 - g) * z[i][:, j] + h * (1 - g) * z[i + 1][:, j] + (1 - h) * g * z[i][:, j + 1] + h * g * z[i + 1][:, j + 1]
def word(Z, D=None, ceil=CEIL, lim=2.):
    """Z: tables of errors for A, B, light shape, light height. D: lower and upper half. Returns word, least lam that works, best allowed point"""
    f = np.array([fine(z) for z in Z]); ok = (np.abs(f) < lim).all(0); L = np.broadcast_to(FL[None], ok.shape); al = ok & (L <= ceil + 1e-9); least = float(L[ok].min()) if ok.any() else None; ss = (f ** 2).sum(0)
    def best(m): k = np.unravel_index(np.where(m, ss, np.inf).argmin(), ss.shape); return dict(eta=float(FE[k[0]]), lam=float(FL[k[1]]), z=f[:, k[0], k[1]].tolist(), D=None if D is None else [float(fine(d)[k]) for d in D])
    if al.any(): b = best(al); w = 'LATE GROWTH CARRIES IT' + (', IN THE WRONG PLACE' if b['D'] and max(map(abs, b['D'])) >= 2.5 else '')
    elif ok.any(): b = best(ok); w = 'ONLY WITH MORE SPREAD THAN HALOS HAVE'
    else: b = best(np.ones_like(ok)); w = 'NOT ENOUGH'
    m = np.where(L <= ceil + 1e-9, np.abs(f).max(0), np.inf); k = np.unravel_index(m.argmin(), m.shape)
    return dict(word=w, least=least, best=b, worst=float(m.min()), at=(float(FE[k[0]]), float(FL[k[1]])), z=f[:, k[0], k[1]].tolist(), window=None if not ok.any() else [float(FE[ok.any(1)].min()), float(FE[ok.any(1)].max())])
