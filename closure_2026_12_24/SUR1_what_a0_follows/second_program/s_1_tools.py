"""Local expansion, density, depth at the discs, and one joint robust fit (nothing pulled in beforehand)."""
import os, sys, importlib.util
_h = os.path.dirname(os.path.abspath(__file__)); C23 = os.path.join(_h, '..', '..', '..', 'closure_2026_12_23')
def grab(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
rfs = grab('rfs', os.path.join(C23, 'RFS1_speed_through_the_cosmos', 'second_program', 's_1_tools.py'))
from s_0_common import GAL, VEXT_GAL, BETA, CELL, NG, BOX, SMOOTH
from scipy import fft
from scipy.ndimage import map_coordinates, gaussian_filter
np, pd, SETS, FOOT, unit, shuffle = rfs.np, rfs.pd, rfs.SETS, rfs.FOOT, rfs.unit, rfs.shuffle
NUM = rfs.T3.NUM['width_fashi']; VEXT = VEXT_GAL @ GAL
RULES = {'E': ('E', 1.), 'T': ('T', 1.), 'P1': ('P', .434), 'P2': ('P', .193), 'P3': ('P', .217)}
FAKE = {'E': (.015, .05), 'T': (.03, .10), 'P': (.002, .002)}; SNE = {'E': .046, 'T': .075, 'P': .0018}   # from the criteria
VARS = ('E', 'T', 'P', 'V')                                            # V: 0.5 log10(1 + dm), its slope is sigma

def potential(delta):
    """Flow potential (km/s x Mpc/h) whose slope is the streams' velocity; high where matter gathers."""
    N2 = 2 * NG; k = np.fft.fftfreq(N2, 1 / N2) * CELL; r = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
    r[0, 0, 0] = CELL / 2.38; K = (BETA * 100 / (4 * np.pi) * CELL ** 3 / r).astype(np.float32)
    return fft.irfftn(fft.rfftn(delta, s=(N2,) * 3, workers=3) * fft.rfftn(K, workers=3), s=(N2,) * 3, workers=3)[:NG, :NG, :NG]

class Field:
    def __init__(self, M, wide=None):
        self.delta = M.delta if wide is None else gaussian_filter(M.delta, np.sqrt(wide ** 2 - SMOOTH ** 2) / CELL, mode='constant')
        self.psi = potential(self.delta)
    def at(self, q, Dcol='Dm', R=None):
        """Columns E, T, P, V at the discs' places. R: the whole map, outside flow too, turned about us."""
        p = unit(q.ra, q.dec) * (q[Dcol].values * .7)[:, None]; p = p if R is None else p @ R; c = (p.T + BOX / 2) / CELL
        dl, psi = (map_coordinates(F, c, order=1, mode='nearest') for F in (self.delta, self.psi)); dm = np.maximum(dl * .43 / .516, -.9)
        return np.c_[np.log10(np.maximum(1 + .258 * (1 - (1 + dm) ** (2 / 3)), .3)), .5 * np.log10(.3 * (1 + dm) + .7), 87.3 * (psi + p @ VEXT) / 1e6, .5 * np.log10(1 + dm)], dm

def load(name='map.npz'):
    d, M = rfs.load(name); d = rfs.put_speed(d, M); F = Field(M); v, d['dm'] = F.at(d); d[list(VARS)] = v; return d, M, F

K = 1.5
class Joint:
    """miss = S (m + c v + ...) + own terms and levels of each set. Huber fit, all at once, with the spread of each mass step."""
    def __init__(self, P):
        self.P = P; n = [len(p['e']) for p in P]; self.n = sum(n); self.at = np.r_[0, np.cumsum(n)]; cat = lambda k: np.concatenate([p[k] for p in P])
        self.e, self.S = cat('e'), cat('S'); self.q = pd.concat([p['q'] for p in P], ignore_index=True)
        w = [p['T'].shape[1] + p['g'].max() + 1 for p in P]; N = np.zeros((self.n, sum(w))); a = 0; self.bin = np.empty(self.n, int); self.g = np.empty(self.n, int)
        for i, p in enumerate(P):
            s = slice(self.at[i], self.at[i + 1]); N[s, a:a + w[i]] = np.c_[p['T'], np.eye(p['g'].max() + 1)[p['g']]]; a += w[i]
            self.bin[s] = 100 * i + p['b']; self.g[s] = 100 * i + p['g']
        few = [k for k, c in zip(*np.unique(self.bin, return_counts=True)) if c < 20]; self.few = np.isin(self.bin, few)
        self.bin = np.unique(self.bin, return_inverse=True)[1]; self.g = np.unique(self.g, return_inverse=True)[1]; self.N = np.c_[N, self.S]
    def spread(self, r):
        mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v))); out = np.empty(self.n)
        for k in range(self.bin.max() + 1): o = self.bin == k; out[o] = mad(r[o])
        out[self.few] = mad(r); return out
    @staticmethod
    def solve(G, h):
        s = np.sqrt(np.maximum(np.diag(G), 1e-12)); return np.linalg.solve(G / s[:, None] / s + 1e-9 * np.eye(len(G)), h / s) / s
    def fit(self, V=None, e=None):
        """Whole fit. Returns the slopes of the columns V, the misses over their spread, the spread, the fitted part."""
        e = self.e if e is None else e; X = self.N if V is None else np.c_[self.N, self.S[:, None] * V]; k = 0 if V is None else V.shape[1]
        t = np.linalg.lstsq(X, e, rcond=1e-10)[0]; r = e - X @ t; sp = self.spread(r)
        for i in range(60):
            Z = X / sp[:, None]; u = r / sp; a = np.minimum(1, K / np.maximum(np.abs(u), 1e-9)); ZW = Z * a[:, None]
            step = self.solve(ZW.T @ Z, ZW.T @ u); t = t + step; r = e - X @ t; sp = self.spread(r) if i < 25 else sp
            if i > 4 and np.abs(X @ step).max() < 2e-5: break
        return t[len(t) - k:], r / sp, sp, X @ t
    def base(self): _, self.u0, self.sp0, self.f0 = self.fit(); self.Z0 = self.N / self.sp0[:, None]
    def onestep(self, V, sel, u=None, w=None):
        """One Newton step from the fit without V, for each choice of columns in sel. Used for the errors only."""
        u = self.u0 if u is None else u; Z = np.c_[self.Z0, (self.S / self.sp0)[:, None] * V]; a = (np.abs(u) < K) * 1.; psi = np.clip(u, -K, K)
        if w is not None: a, psi = a * w, psi * w
        n0 = self.N.shape[1]; G = (Z * a[:, None]).T @ Z; h = Z.T @ psi; out = []
        for s in sel: i = np.r_[np.arange(n0), n0 + np.array(s)]; out.append(self.solve(G[np.ix_(i, i)], h[i])[n0])
        return out

def errors(J, F, V, sel, rng, nb=120, ns=120, nt=100, Dcol='Dm', nv=4):
    """Four errors of the first column of each choice in sel: cubes 40, cubes 80, misses dealt again, the map turned. The first nv columns come from the map."""
    J.base(); out = []
    for key in ('c40', 'c80'):
        c = np.unique(J.q[key].values, return_inverse=True)[1]; m = c.max() + 1
        out.append(np.std([J.onestep(V, sel, w=np.bincount(rng.integers(0, m, m), minlength=m)[c]) for _ in range(nb)], 0))
    out.append(np.std([J.onestep(V, sel, u=shuffle(J.u0, J.g, rng)) for _ in range(ns)], 0)); tu = []
    for R in rfs.turns(nt, rng): tu.append(J.onestep(np.c_[F.at(J.q, Dcol, R)[0], V[:, nv:]], sel))
    out.append(np.std(tu, 0)); return np.array(out)

def total(k, s, held, q):
    if k == 'V':     # not in the criteria: T's allowances carried over by the straight-line slope of T, and of crowding, on V
        g = np.polyfit(q.V, q['T'], 1)[0]; return np.sqrt(s ** 2 + (FAKE['T'][held] * g) ** 2 + (.027 * np.polyfit(q.V, q.y, 1)[0]) ** 2)
    return np.sqrt(s ** 2 + FAKE[k][held] ** 2 + SNE[k] ** 2)

def word(c, e, rule):
    c, e = np.asarray(c), np.asarray(e)
    return 'RULED OUT' if np.all(rule - c >= 5 * e) else 'CONFIRMED' if np.all((np.abs(c - rule) <= 2 * e) & (c >= 3 * e)) else 'CANNOT TELL'
def widen(d, dloga):
    """A change of log a0 put into the raw widths: log speed moves by 0.22 of it, carried back through the width rule."""
    d = d.copy(); f = 10 ** (.22 * np.asarray(dloga) / NUM['p1']); d['W20'] *= f; d['W50'] *= f; return d
