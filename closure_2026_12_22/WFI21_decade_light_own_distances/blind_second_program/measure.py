"""From per-lens sums to amplitudes, with redraws of lenses."""
from common import *
L = dict(np.load(BIG+'lenses.npz')); N = len(L['z'])
_sim = np.load(BIG+'simulated_signal.npz')['T'][:, :, :NR]
MB_ = np.floor((L['m']-CL[L['cls']])/.05+1e-9).astype(int); TI = _sim[L['cls'], MB_]; assert np.isfinite(TI).all()
COUNT = ZPUB[None] > L['z'][:, None]+.2
GR = L['cls']*2+L['red'].astype(int)               # six groups: class x colour (0 blue, 1 red)
def draws(kind, sel, n=1000, seed=7):
    if kind == 'jack': return np.array([(L['strip'] != s)*1. for s in range(20)])*sel
    if kind == 'full': return sel[None]*1.
    rng = np.random.default_rng(seed); i = np.flatnonzero(sel); W = np.zeros((n, N), np.float32)
    for d in range(n): W[d, i] = np.bincount(rng.integers(0, len(i), len(i)), minlength=len(i))
    return W
class M:
    """AL: lens sums [N,4,NR,3]; AR: random sums, nr points per lens; shift of source distances; bins: which count"""
    def __init__(s, AL, AR, nr=60, shift=0., bins=(0, 1, 2, 3), repair=True, sel=None, hcol=False, s_=None, comp=0):
        s.sel = np.ones(N, bool) if sel is None else sel; s.repair = repair; s.hcol = hcol
        sc = scinv(L['z'], L['south'], shift) if s_ is None else s_
        use = COUNT*np.isin(np.arange(4), bins)
        a = (sc*COUNT)[:, :, None]; f = lambda x, p: x*a**p
        s.LN, s.LX, s.LD = f(AL[..., comp], 1), f(AL[..., 1], 1), f(AL[..., 2], 2)
        s.RN, s.RD = f(AR[..., comp], 1), f(AR[..., 2], 2)/nr; s.RN = s.RN/nr
        s.use = np.isin(np.arange(4), bins); u = s.use[None, :, None]
        s.wi = (s.LD*u).sum((1, 2)); s.TW = TI*s.wi[:, None]
        X = [s.LN, s.LD, s.RN, s.RD]; s.X = np.concatenate([x.reshape(N, -1) for x in X]+[s.TW, s.wi[:, None]], 1)
        x = (s.LX*u).sum(1); d = (s.LD*u).sum(1); s.var = {}
        for g in range(9):
            q = s.sel & ((GR == g) if g < 6 else (L['cls'] == g-6)); s.var[g] = (x[q]**2).sum(0)/d[q].sum(0)**2
    def groups(s, W):
        o = np.stack([W[:, GR == g]@s.X[GR == g] for g in range(6)], 1); D = len(W); k = 4*NR
        LN, LD, RN, RD = [o[:, :, i*k:(i+1)*k].reshape(D, 6, 4, NR) for i in range(4)]; return LN, LD, RN, RD, o[:, :, 4*k:4*k+NR], o[:, :, -1]
    def factors(s, G):
        LN, LD, RN, RD, _, _ = G; C = np.divide(LD, RD, out=np.ones_like(LD), where=RD > 0)
        if s.hcol: H = (LD[:, :2, 2:].sum(2)/RD[:, :2, 2:].sum(2))[:, [0, 1]*3][:, :, None]       # own colour
        else: H = (LD[:, :2, 2:].sum((1, 2))/RD[:, :2, 2:].sum((1, 2)))[:, None, None]
        return C, H
    def amp(s, W, prof=False):
        """[draw, 9]: class x colour (6), then the three classes with both colours"""
        G = s.groups(np.asarray(W, float)); LN, LD, RN, RD, TW, wi = G; C, H = s.factors(G)
        F = C/H if s.repair else np.ones_like(C); u = s.use; A = np.zeros((len(W), 9)); pr = {}
        n, d, rn, rd = (LN*F)[:, :, u].sum(2), LD[:, :, u].sum(2), RN[:, :, u].sum(2), RD[:, :, u].sum(2)
        for g in range(9):
            q = [g] if g < 6 else [2*(g-6), 2*(g-6)+1]
            y = n[:, q].sum(1)/d[:, q].sum(1)-rn[:, q].sum(1)/rd[:, q].sum(1); t = TW[:, q].sum(1)/wi[:, q].sum(1)[:, None]
            v = 1/s.var[g]; A[:, g] = (y*t*v).sum(1)/(t*t*v).sum(1); pr[g] = (y, t, s.var[g])
        return (A, pr) if prof else A
def errs(m, n=1000, stat=lambda a: a):
    """value and errors (larger of jackknife and bootstrap) of stat(amplitudes)"""
    v = stat(m.amp(draws('full', m.sel)))[0]; j = stat(m.amp(draws('jack', m.sel))); b = stat(m.amp(draws('boot', m.sel, n)))
    ej = np.sqrt(19/20*((j-j.mean(0))**2).sum(0)); eb = b.std(0, ddof=1); return v, ej, eb, np.maximum(ej, eb)
def fl(a): return a[:, 6:9].mean(1)
