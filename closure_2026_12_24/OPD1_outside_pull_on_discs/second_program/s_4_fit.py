"""Columns of the rules and their strengths A, with four errors. Used by the controls, the main run and the attacks."""
from s_1_tools import *
def load():
    d, M, F = sur.load(); a = np.load(os.path.join(EXT, 'pull.npz')); b = np.load(os.path.join(EXT, 'disc.npz')); assert np.allclose(a['ra'], d.ra)
    d['row'] = np.arange(len(d)); return d, dict(a), dict(b)
def ladder(dw, lad, e):
    e = np.clip(e, 0, lad[-1]); l = np.log(lad[1:]); x = np.clip(np.searchsorted(l, np.log(np.maximum(e, 1e-9))), 1, len(l) - 1); t = (np.log(np.maximum(e, 1e-9)) - l[x - 1]) / (l[x] - l[x - 1]); i = np.arange(len(e))
    return np.where(e < lad[1], dw[i, 1] * e / lad[1], dw[i, x] * (1 - t) + dw[i, x + 1] * t)
def column(B, rule, p, mid, c=0, row=slice(None), half=False):
    """Change of log speed by the width rule: at the disc's pull less at the middle pull."""
    e, m = RULE[rule](p), np.full(len(p), RULE[rule](mid))
    if half: z = B['zhalf'][row]; return .5 * np.log10(nu(z, e) / nu(z, m))
    w = B['dw'][c][row]; return NUM['p1'] * (ladder(w, B['lad'], e) - ladder(w, B['lad'], m))
NAMES = ('M21 full', 'M21 far', 'M21 fingerprint', 'A20 full', 'N21 full', 'M21 full, alone', 'M21 far, alone', 'A20 full, alone'); FAKE = np.array([.05, .05, .05, .06, .10, .05, .05, .06])
SEL = [[0, 4], [1, 4], [0, 4, 5], [2, 4], [3, 4], [0], [1], [2]]
class Run:
    def __init__(s, D, A, B, a0, soft=0, c=0, half=False, ex=(), Dcol='Dm', p='p', **kw):
        s.J = Joint(rfs.prepare(D, a0, Dcol=Dcol, **kw)); s.B, s.soft, s.c, s.half = B, soft, c, half; s.row = s.J.q.row.values; s.A = A; P = A[p]; s.mid = np.median(P, 1); s.ex = list(ex)
        s.fixed = np.c_[s.J.q.y.values, np.zeros(s.J.n), s.J.q[s.ex].values]; s.V = s.cols(P[:, s.row]); s.sel = [k + [6 + i for i in range(len(s.ex))] for k in SEL]
    def cols(s, P):
        f, g = P[s.soft], P[2]; m, n = s.mid[s.soft], s.mid[2]; k = lambda r, p, q: column(s.B, r, p, q, s.c, s.row, s.half) / s.J.S
        F = s.fixed.copy(); F[:, 1] = np.log10(f / m); return np.c_[k('M21', f, m), k('M21', g, n), k('A20', f, m), k('N21', f, m), F]
    def value(s, e=None, which=range(8)): return np.array([s.J.fit(s.V[:, s.sel[i]], e)[0][0] for i in which])
    def errors(s, rng, nb=60, ns=60, nt=60):
        J = s.J; J.base(); out = []
        for key in ('c40', 'c80'): c = np.unique(J.q[key].values, return_inverse=True)[1]; m = c.max() + 1; out.append(np.std([J.onestep(s.V, s.sel, w=np.bincount(rng.integers(0, m, m), minlength=m)[c]) for _ in range(nb)], 0))
        out.append(np.std([J.onestep(s.V, s.sel, u=shuffle(J.u0, J.g, rng)) for _ in range(ns)], 0)); out.append(np.std([J.onestep(s.cols(s.A['turned'][t][:, s.row]), s.sel) for t in range(nt)], 0)); return np.array(out)
LINE = {'M21 full': (.56, .63), 'M21 far': (.68, .75), 'A20 full': (.46, .54)}
def words(A, e):
    a = dict(zip(NAMES, A)); s = dict(zip(NAMES, e)); f, g, h, k = 'M21 full', 'M21 far', 'M21 fingerprint', 'A20 full'; below = lambda n: LINE[n][0] - a[n] >= 3 * s[n]
    w1 = 'RULED OUT' if below(f) and below(g) else 'THERE' if a[f] >= 3 * s[f] and a[g] >= 3 * s[g] and a[h] >= 2 * s[h] else 'CANNOT TELL'
    w2 = 'NONE SEEN' if all(abs(a[n]) <= 2 * s[n] for n in (f, g, h)) else ('SOMETHING FOLLOWS THE PULL, ' + ('LIKE AN OUTSIDE PULL' if a[g] >= 2 * s[g] else 'ONLY NEAR NEIGHBOURS')) if a[f] >= 3 * s[f] else 'CANNOT TELL'
    return w1, w2, 'RULED OUT' if below(k) else 'THERE' if a[k] >= 3 * s[k] else 'CANNOT TELL'
