"""KMP3 shared functions. Clean-up, crowding and slope are KMP1B's (b_lib.py), unchanged; new here: the width at 20 per cent of the peak, lone discs, any number of sets together, and the split of a slope into a shift of all discs and a growing slow tail."""
from kmp3_old import *; BIG = L.Big(); FT = L.A0; SETS = ("one", "edge", "cf4"); T = TOP + "/_external_data/kmp3/fresh.csv"
def fresh(): t = pd.read_csv(T); return {s: t[t.set == s].reset_index(drop=True) for s in SETS}
def old():
    a = B.atlas(); tree = cKDTree(B.unit(a.ra, a.dec)); no = lambda *_: 0; o = {"F": B.fashi(a, tree, log=no), "A": B.alfalfa(a, tree, log=no)}
    for d in o.values(): d["W50"] = d.W
    return o
def width(d, how):
    d = d.copy(); w5 = d.W50 if "W50" in d else d.W; d["W"] = np.where(np.isfinite(w5), np.maximum(d.W20, w5), d.W20) if how == "W20" else np.where(np.isfinite(w5), w5, d.W20); d["shape"] = np.where(np.isfinite(w5), np.clip(np.log10(np.maximum(d.W20, w5) / w5), 0, .6), 0.) + 1e-9 * np.arange(len(d)); d["size"] = np.log10(d.d26 * d.D); return d
def prep(d, s, ft="canonical", how="W20", cut=3., extra=(), big=None): return L.Prep(width(d, how), "A" if s == "A" else "F", FT[ft], BIG if big is None else big, cut=cut, extra=[e for e in extra if not (s == "cf4" and e == "shape")])
def lone(P, R=1., dv=1000.):
    """no 2MRS galaxy brighter than -24 and heavier than the disc's stars within R Mpc across and dv km/s; own entry (1 arcmin, 300 km/s) left out"""
    d, b = P.d, BIG; ms = -.4 * (b.M - 3.28) - .2; o = np.ones(len(d), bool); u = B.unit(d.ra, d.dec)
    for i, l in enumerate(b.sky.query_ball_point(u, R / d.D.values)):
        if l: l = np.array(l); own = np.isin(l, P.own[i]); o[i] = not (~own & (abs(b.cz[l] - d.cz.values[i]) < dv) & (ms[l] > d.lms.values[i])).any()
    return o
def many(Ps, us=None, ys=None, uu=None, nb=300, extra=None):
    """slopes of several sets with the same cubes; last = joined by 1/error^2"""
    us = [p.use for p in Ps] if us is None else us; pos = [p.pos[u] for p, u in zip(Ps, us)]; dr = L.cubes(np.concatenate(pos), nb); e = np.cumsum([0] + [len(q) for q in pos]); return L.result([p.slope(u, None if ys is None else ys[i], None if uu is None else uu[i], draws=[(c[e[i]:e[i + 1]], C) for c, C in dr]) for i, (p, u) in enumerate(zip(Ps, us))])
# ---------- shift of all discs, or a slow tail
G = lambda z, m, s: np.exp(-.5 * ((z - m) / s) ** 2) / s / 2.5066283
def template(z):
    """two core parts and one broad slow part, by repeated weighting"""
    w, m, s = np.array([.55, .35, .1]), np.array([.35, -.4, -2.6]), np.array([.7, 1., 1.5])
    for _ in range(300):
        p = w[:, None] * np.array([G(z, a, b) for a, b in zip(m, s)]); p /= p.sum(0) + 1e-300; n = p.sum(1); w = n / n.sum(); m = p @ z / n; s = np.maximum(np.sqrt((p * (z - m[:, None]) ** 2).sum(1) / n), .3); m[2] = min(m[2], -2.); s[2] = np.clip(s[2], 1., 2.5)
    return w, m, s
def split_scores(P, use=None, z=None, y=None):
    """for one set: scores and information for (q: shift of all, in the reading; c: growth of the slow share per unit of y)"""
    use = P.use if use is None else use; z = (P.u_ if z is None else z)[use]; y = (P.y if y is None else y)[use]; t = (P.S / P.s)[use]; X = np.c_[P.X[use] / P.s[use][:, None], L.dummies(P.g[use]), t]; res = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]; a, b = res(t * y), res(y); w, m, s = template(z)
    def both(q, c):
        d = z - q * a; k = [G(d, i, j) for i, j in zip(m, s)]; core = (w[0] * k[0] + w[1] * k[1]) / (w[0] + w[1]); tail = k[2]; tau = np.clip(w[2] + c * b, .002, .9); p = (1 - tau) * core + tau * tail; dcore = (w[0] * k[0] * (d - m[0]) / s[0] ** 2 + w[1] * k[1] * (d - m[1]) / s[1] ** 2) / (w[0] + w[1]); dtail = k[2] * (d - m[2]) / s[2] ** 2; return np.c_[a * ((1 - tau) * dcore + tau * dtail) / p, b * (tail - core) / p]
    return both, P.pos[use], (w, m, s)
def split(Ps, uses=None, zs=None, ys=None, nb=400, seed=4):
    """joined maximum: (q, c), their errors by whole cubes of 40 Mpc, and how they go together"""
    F = [split_scores(p, None if uses is None else uses[i], None if zs is None else zs[i], None if ys is None else ys[i]) for i, p in enumerate(Ps)]; v = np.zeros(2)
    for _ in range(12): U = np.concatenate([f[0](*v) for f in F]); I = U.T @ U; st = np.linalg.solve(I, U.sum(0)); v = v + st
    pos = np.concatenate([f[1] for f in F]); H = U @ np.linalg.inv(I); C = []
    for sh in range(6): c = np.floor(pos / 40. + np.random.default_rng(seed + sh).random(3)).astype(int); _, i = np.unique(c, axis=0, return_inverse=True); g = np.array([np.bincount(i.ravel(), H[:, k]) for k in (0, 1)]); C.append(g @ g.T)
    C = np.median(C, 0); e = np.sqrt(np.diag(C)); return dict(q=v[0], c=v[1], eq=e[0], ec=e[1], r=C[0, 1] / e[0] / e[1], tail=[round(float(f[2][0][2]), 3) for f in F], n=len(U))
def deal(P, rng): return P.u_[L.perm(P.g, rng)]
def show(r): return f"shift of all {r['q']:+.3f} +- {r['eq']:.3f} ({r['q'] / r['eq']:+.1f}); slow share per unit of y {r['c']:+.3f} +- {r['ec']:.3f} ({r['c'] / r['ec']:+.1f}); go together {r['r']:+.2f}; slow share {r['tail']}"
