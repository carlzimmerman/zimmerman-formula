"""TID1, the flow: do the stars of a cluster stream out along the line to the Galaxy's centre? Tools only. For every cluster the slope of speed with place on the sky, in the directions l and b, is read from its stars and laid beside the same slope read from made-up clusters in the tide, seen from the same side."""
import os, numpy as np
from tid1_lib import *
def frame(l, b): l, b = np.radians(l), np.radians(b); c, s, C, S = np.cos(l), np.sin(l), np.cos(b), np.sin(b); return np.stack([np.stack([C * c, C * s, S], -1), np.stack([-s, c, 0 * l], -1), np.stack([-S * c, -S * s, C], -1)], -2)      # line of sight, l, b
def bulk(l, b, D, pl, pb, rv): F = frame(l, b); return np.array([rv, K * D / 1e3 * pl, K * D / 1e3 * pb]) @ F
def slopes(l, b, pl, pb, el, eb, l0, b0, D, rv, V0, it=30):
    """places s (pc) and speeds v (km/s) against the cluster, its own motion in space taken out star by star (line-of-sight speed rv given), then v = c + G s by a fit that gives stars far off the heap no weight. -> G (l l, l b, b l, b b), its errors, stars used"""
    F0 = frame(np.float64(l0), np.float64(b0)); F = frame(l, b); s = D * np.stack([F[:, 0] @ F0[1], F[:, 0] @ F0[2]], 1) / (F[:, 0] @ F0[0])[:, None]; h = K * D / 1e3; v = np.stack([h * pl, h * pb], 1); e = h * np.stack([el, eb], 1); V = np.array(V0, float)
    for _ in range(4):
        r = v - np.stack([F[:, 1] @ V, F[:, 2] @ V], 1); c = np.median(r, 0); V = V + c[0] * F0[1] + c[1] * F0[2]
    r = v - np.stack([F[:, 1] @ V, F[:, 2] @ V], 1); near = (abs(r - np.median(r, 0)) < WIN).all(1); s, r, e = s[near], r[near], e[near]; X = np.c_[np.ones(len(s)), s - np.median(s, 0)]; G, E = np.full(4, np.nan), np.full(4, np.nan)
    if len(s) < 12: return G, E, len(s), s, r
    for j in (0, 1):
        y = r[:, j]; q = np.zeros(3); q[0] = np.median(y)
        for _ in range(it):
            d = y - X @ q; t = max(1.4826 * np.median(abs(d)), .03); in2 = max(t * t - np.median(e[:, j]) ** 2, .02 ** 2); z = d / np.sqrt(in2 + e[:, j] ** 2) / 4.; w = np.where(abs(z) < 1, (1 - z * z) ** 2, 0) / (in2 + e[:, j] ** 2); A = (X * w[:, None]).T @ X; q2 = np.linalg.solve(A, (X * w[:, None]).T @ y); done = abs(q2 - q).max() < 1e-5; q = q2
            if done: break
        d = y - X @ q; u = d / np.sqrt(in2 + e[:, j] ** 2) / 4.; psi = np.where(abs(u) < 1, (1 - u * u) * (1 - 5 * u * u), 0) / (in2 + e[:, j] ** 2); B = np.linalg.inv((X * psi[:, None]).T @ X); C = B @ ((X * (w * d)[:, None] ** 2).T @ X) @ B; G[2 * j:2 * j + 2] = q[1:]; E[2 * j:2 * j + 2] = np.sqrt(np.diag(C))[1:] * np.sqrt(len(s) / (len(s) - 3))
    return G, E, len(s), s, r
def sky(L, j, r, S, V, g, muse, mlist, n=None, errs=None, kern=None, share=0., blow=1.15, RJ=None, M=None, extra=None):
    """one made-up cluster at the real one's place, as Gaia would list it: l, b, proper motions along l and b. Each star at its own depth. errs: the real stars' errors (el, eb), or none"""
    RJ = r.RJ if RJ is None else RJ; M = r.M if M is None else M; x, v, _ = stars(L, j, S, RJ, M, muse, mlist, n, g) if extra is None else extra; k = len(x); D = r.distance_50; F = frame(np.float64(r.l), np.float64(r.b)); P = D * F[0] + np.stack([x @ S[0], x @ S[1], x @ S[2]], 1) @ F; W = V + np.stack([v @ S[0], v @ S[1], v @ S[2]], 1) @ F; d = np.linalg.norm(P, axis=1); l, b = np.degrees(np.arctan2(P[:, 1], P[:, 0])), np.degrees(np.arcsin(P[:, 2] / d)); f = frame(l, b); h = K * d / 1e3; t = 0.
    if share: o = g.integers(0, len(kern), k); t = (g.random(k) < share)[:, None] * np.stack([kern[o], kern[g.permutation(o)]], 1)
    p = (np.stack([(W * f[:, 1]).sum(1), (W * f[:, 2]).sum(1)], 1) + t) / h[:, None]
    if errs is None: return l, b, p[:, 0], p[:, 1], 0 * l + 1e-4, 0 * l + 1e-4
    i = g.permutation(len(errs))[:k]; e = errs[i]; p = p + blow * e * g.normal(size=e.shape); return l, b, p[:, 0], p[:, 1], e[:, 0], e[:, 1]
def flowload(motions=False):
    """clusters with their own mean motion and line-of-sight speed from the catalogue; usable stars; errors along l and b"""
    import pyarrow.parquet as pq
    c, m = load(motions=motions); q = pq.read_table(os.path.join(L3.BIG, "clusters.parquet"), columns=["id", "pmra", "pmdec", "radial_velocity", "radial_velocity_error", "radial_velocity_n_stars"]).to_pandas().set_index("id").loc[c.id]
    for k in ("radial_velocity", "radial_velocity_error", "radial_velocity_n_stars"): c[k] = q[k].values
    c["pl"], c["pb"] = turn(c.ra.values, c.dec.values, q.pmra.values, q.pmdec.values); return c, m
_T = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]])
def turn(ra, de, pa, pd):
    """proper motions from right ascension and declination to l and b"""
    a, d = np.radians(ra), np.radians(de); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1); n = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1); W = (np.asarray(pa)[:, None] * p + np.asarray(pd)[:, None] * q) @ _T.T; N = n @ _T.T; l, b = np.degrees(np.arctan2(N[:, 1], N[:, 0])), np.degrees(np.arcsin(np.clip(N[:, 2], -1, 1))); f = frame(l, b); return (W * f[:, 1]).sum(1), (W * f[:, 2]).sum(1)
def turnerr(ra, de, ea, ed, rho):
    a = turn(ra, de, ea, 0 * ea); d = turn(ra, de, 0 * ed, ed); return np.sqrt(a[0] ** 2 + d[0] ** 2 + 2 * rho * a[0] * d[0]), np.sqrt(a[1] ** 2 + d[1] ** 2 + 2 * rho * a[1] * d[1])
COL = ["id", "ll", "lb", "bl", "bb", "fll", "flb", "fbl", "fbb", "kll", "klb", "kbl", "kbb", "nst", "wide", "nmade"]
def flowasked(tag):
    import pandas as pd
    return pd.DataFrame(np.concatenate([np.load(f)["R"] for f in sorted(glob.glob(os.path.join(BIG, f"flow_{tag}_[0-9]*.npz")))]), columns=COL).astype({"id": "int64"}).set_index("id").sort_index()
class Stack:
    """all clusters together. Measured slopes g (km/s per pc; order l l, l b, b l, b b), errors e; asked: flow F and shape H = all - F. Fit g = f F + s H + kappa, kappa (l l and b b only) the same growth in all directions; weights 1 / (e^2 + own^2), own (scatter from cluster to cluster) from the residuals"""
    def __init__(s, g, e, A, rvd=0., use=(0, 3), one=False, diff=False):
        G, F = A[["ll", "lb", "bl", "bb"]].values, A[["fll", "flb", "fbl", "fbb"]].values; H = G - F; n = len(g); e = np.sqrt(e ** 2 + np.outer(np.broadcast_to(rvd, n) ** 2, [1, 0, 0, 1])); c = lambda M: np.concatenate([M[:, u] for u in use])
        if diff: y, v, X = g[:, 0] - g[:, 3], e[:, 0] ** 2 + e[:, 3] ** 2, [F[:, 0] - F[:, 3], H[:, 0] - H[:, 3]]; s.c = np.arange(n)
        else: y, v, X = c(g), c(e) ** 2, [c(F), c(H)] + ([np.concatenate([np.full(n, float(u in (0, 3))) for u in use])] if any(u in (0, 3) for u in use) else []); s.c = np.tile(np.arange(n), len(use))
        if one: X = [X[0] + X[1]] + X[2:]
        ok = np.isfinite(y) & np.isfinite(v); s.y, s.v, s.X, s.c, s.n = y[ok], v[ok], np.stack(X, 1)[ok], s.c[ok], n; s.own = .004
        for _ in range(6):
            b, C, r, q = s.fit(); s.own = np.sqrt(np.clip(s.own ** 2 * np.clip(np.median(r * r * q) / .455, .2, 5), 1e-3 ** 2, .03 ** 2)) if _ else s.own
    def fit(s, w=None):
        q = (1. if w is None else w[s.c]) / (s.v + s.own ** 2); k = np.ones(len(s.y))
        for _ in range(8): C = np.linalg.inv((s.X * (q * k)[:, None]).T @ s.X); b = C @ ((s.X * (q * k)[:, None]).T @ s.y); r = s.y - s.X @ b; z = abs(r) / np.sqrt(s.v + s.own ** 2); k = np.where(z < 3, 1, 3 / np.maximum(z, 1e-9))
        return b, C, r, q
    def read(s, n=200, seed=1):
        g = np.random.default_rng(seed); b = s.fit()[0]; return b, np.std([s.fit(g.multinomial(s.n, np.full(s.n, 1 / s.n)).astype(float))[0] for _ in range(n)], 0)
def where(ra, de): a, d = np.radians(ra), np.radians(de); N = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1) @ _T.T; return np.degrees(np.arctan2(N[:, 1], N[:, 0])), np.degrees(np.arcsin(np.clip(N[:, 2], -1, 1)))
def phi(U): return np.array([np.arctan2(*(side(l, 0., D)[1][[1, 0]])) for l, D in zip(U.l, U.distance_50)])        # angle of the l direction from the line that runs away from the Galaxy's centre
def axis(U, g, e, A, rvd, n=200, seed=3, bmax=30.):
    """without any made-up cluster's flow: which way do the stars stream out? l l slopes = kappa + s (asked stretch) + P cos 2 phi + Q sin 2 phi. -> P, Q (km/s per kpc), axis against the line to the Galaxy's centre in degrees, with errors; and the same three for the asked flow"""
    f = phi(U); k = (abs(U.b.values) < bmax) & np.isfinite(g[:, 0]); X = np.stack([np.ones(k.sum()), (A.ll - A.fll).values[k], np.cos(2 * f[k]), np.sin(2 * f[k])], 1); S = Stack(g[k], e[k], A[k], np.broadcast_to(rvd, len(g))[k], use=(0,)); S.X = X; out = lambda b: np.r_[1e3 * b[2], 1e3 * b[3], np.degrees(.5 * np.arctan2(b[3], b[2]))]; b = S.fit()[0]; r = np.random.default_rng(seed); B = np.array([out(S.fit(r.multinomial(S.n, np.full(S.n, 1 / S.n)).astype(float))[0]) for _ in range(n)]); o = out(b); B[:, 2] = (B[:, 2] - o[2] + 90) % 180 - 90; S.y = A.fll.values[k] + 0.; a = out(S.fit()[0]); return o, np.r_[B[:, :2].std(0), 1.4826 * np.median(abs(B[:, 2]))], a
