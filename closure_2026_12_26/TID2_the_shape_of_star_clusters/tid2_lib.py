"""TID2: the shape of small star clusters. The Galaxy's tide stretches a cluster along the line to the Galaxy's centre and the disc squeezes it from above and below. How much depends on how strongly the cluster holds its stars. No star's motion is used anywhere in this lane: only places on the sky.
Shape of a cluster: Q = sum(r cos 2a) / sum(r) over its listed stars inside the listed tidal radius, r the distance from the middle, a the angle from the direction along the disc (l). Q = 0 round, above 0 drawn out along the disc. T the same with sin 2a (0 if nothing is tilted)."""
import glob, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE1 = os.path.join(HERE, "..", "TID1_does_the_tide_move_small_star_clusters"); sys.path.insert(0, LANE1)
from tid1_lib import side, mass_of, table, K, GN, TX, RSUN
from tid1_flow import frame, where
from ocl3_lib import load
BIG1, BIG2 = (os.path.join(HERE, "..", "..", "_external_data", d) for d in ("tid1", "tid2")); LIM = np.array([.3, .45, .65, .9, 1.2]); R0 = RSUN / 1e3
def squeeze(l, b, D):
    """how hard the disc squeezes from above and below, in units of the stretch along the line to the Galaxy's centre, at the cluster's own place: gas and stars and dark density of the solar neighbourhood (0.041, 0.043, 0.012 suns per cubic parsec), thinner outward and upward, flat turning speed"""
    l, b, D = np.radians(l), np.radians(b), np.asarray(D) / 1e3; R = np.hypot(R0 - D * np.cos(b) * np.cos(l), D * np.cos(b) * np.sin(l)); z = abs(D * np.sin(b) + .02); rho = .041 * np.exp(-(R - R0) / 3.15 - z / .15) + .043 * np.exp(-(R - R0) / 2.6 - z / .3) + .012 * (R0 / R) ** 2; return (4 * np.pi * GN * rho * (R / R0) ** 2 - 1.85e-4) / TX, R, z
def shape(p, q, cut=1., mid=True):
    """star places p (along l) and q (along b), in tidal radii from the listed middle -> Q, T, plain mean of cos 2a, log ratio of the spreads, cos 2a in three rings (out to 0.25, 0.5, 1), <r^2>/<r>^2, number"""
    k = p * p + q * q < cut * cut; p, q = p[k], q[k]
    if mid: p, q = p - np.median(p), q - np.median(q)
    r2 = np.maximum(p * p + q * q, 1e-12); r = np.sqrt(r2); c, s = (p * p - q * q) / r2, 2 * p * q / r2; g = lambda a, b: c[(r > a) & (r <= b)].mean() if ((r > a) & (r <= b)).any() else np.nan
    return np.array([(r * c).sum() / r.sum(), (r * s).sum() / r.sum(), c.mean(), np.log(p.var() / q.var()), g(0, .25), g(.25, .5), g(.5, 9.), r2.mean() / r.mean() ** 2, len(r)])
def many(p, q):
    """Q, T, plain mean, log ratio for many clusters of the same number of stars (rows)"""
    r2 = np.maximum(p * p + q * q, 1e-12); r = np.sqrt(r2); c, s = (p * p - q * q) / r2, 2 * p * q / r2; return np.stack([(r * c).sum(1) / r.sum(1), (r * s).sum(1) / r.sum(1), c.mean(1), np.log(p.var(1) / q.var(1))], 1)
def clusters():
    """the real clusters older than 100 million years with 20 or more listed stars inside the tidal radius; seen: the 664 whose shapes were looked at before the rules were written. No star's place is measured here."""
    c, m = load(motions=False); m = m[m.rho < m.RJ]; n = m.groupby("id").size(); c["n"] = n.reindex(c.id).fillna(0).values.astype(int); z = np.load(os.path.join(BIG1, "flow_read.npz")); s = set(c.set_index("id").loc[z["id"]].query("age > 8 and distance_50 < 2000").index); c["seen664"] = c.id.isin(s); c = c[(c.age > 8) & (c.n >= 20)].sort_values("id").reset_index(drop=True); m = m[m.id.isin(c.id)]
    av = np.nan_to_num(table()["AV50"][c.o.values], nan=.5); g = m.groupby("id").phot_g_mean_mag.quantile(.95).reindex(c.id).values; c["AV"] = av; c["faint"] = np.clip(mass_of(g - 5 * np.log10(c.distance_50.values / 10) - .83 * av), .2, 1.2); c["sq"], c["Rgal"], c["zgal"] = squeeze(c.l.values, c.b.values, c.distance_50.values); c["f"] = [np.arctan2(e[1], e[0]) for e in (side(l, 0., D)[1] for l, D in zip(c.l, c.distance_50))]; return c, m        # f: angle of the l direction from the line that runs away from the Galaxy's centre
class Made:
    """made-up clusters at every age, each about its own middle, with its own tidal radius, its half-star radius for five limits of star mass (in tidal radii, mean of three views), mass, age, squeeze"""
    def __init__(s, pattern, big=BIG2, dens=None, births=None, tmin=80.):
        s.X, s.m, R = [], [], []
        for f in sorted(glob.glob(os.path.join(big, pattern))):
            z = np.load(f); d = float(z["dens"]) if "dens" in z else .1; b = z["birth"]
            if (dens is not None and abs(d / dens - 1) > .01) or (births is not None and not births(b)): continue
            m = z["m"]; o = z["o"][:, :, :3]
            for k, t in enumerate(z["t"]):
                if t < tmin: continue
                x = o[k].astype(float); c = np.zeros(3)
                for a in (25., 12., 6., 4., 3., 3.):
                    i = ((x - c) ** 2).sum(1) < a * a
                    if i.sum() < 8: break
                    c = (m[i, None] * x[i]).sum(0) / m[i].sum()
                if i.sum() < 8: continue
                x = x - c; rj, h = [], []
                for u, w in ((0, 2), (1, 2), (None, 2)):
                    p = x[:, u] if u is not None else (x[:, 0] + x[:, 1]) / 2 ** .5; r = np.hypot(p, x[:, w]); j = np.argsort(r); M = np.cumsum(m[j]); y = np.flatnonzero(r[j] ** 3 * TX < GN * M)
                    if len(y) == 0: break
                    a = (GN * M[y[-1]] / TX) ** (1 / 3); rj.append(a); h.append([np.median(r[(r < a) & (m > q)]) / a if ((r < a) & (m > q)).sum() > 14 else np.nan for q in LIM])
                if len(rj) < 3: continue
                a = np.mean(rj); i = (m > .2) & (abs(x[:, 2]) < 1.5 * a) & (np.hypot(x[:, 0], x[:, 1]) < 12 * a); s.X.append((x[i] / a).astype("f4")); s.m.append(m[i].astype("f4")); R.append(np.r_[a ** 3 * TX / GN, t, d, b, np.mean(h, 0)])
        R = np.array(R); s.M, s.t, s.d, s.b, s.h = R[:, 0], R[:, 1], R[:, 2], R[:, 3:7], R[:, 7:]; s.top = np.quantile(s.M, .97); s.low = np.quantile(s.M, .03)
    def half(s, lim): i = np.clip(np.searchsorted(LIM, lim) - 1, 0, len(LIM) - 2); w = np.clip((lim - LIM[i]) / (LIM[i + 1] - LIM[i]), 0, 1); return (1 - w) * s.h[:, i] + w * s.h[:, i + 1]
    def match(s, x, M, age, lim, need=14, most=60, g=None):
        """as full (width over tidal radius within 8 hundredths, for stars down to the same mass), as heavy (factor 2, the lightest and heaviest made-up ones stand in beyond the ends), as old (factor 1.6); widened step by step if fewer than need"""
        a, b, c = abs(np.log(s.half(lim) / x)), abs(np.log(s.M / np.clip(M, s.low, s.top))), abs(np.log(s.t / np.clip(age, 85., 560.)))
        for w in (1., 1.5, 2.2, 3.3, 5.):
            k = np.flatnonzero((a < .08 * w) & (b < .69 * w) & (c < .47 * w))
            if len(k) >= need: break
        if len(k) < 5: return k, 99.
        return (g.permutation(k)[:most] if g is not None else k[:most]), w
def alive(age): return 1.05 * 2.2 * (age / 1e3) ** -.4        # heaviest star still shining, suns, at an age in million years
def pool(L, J, S, lim, age, scale=1., deep=99.):
    """the stars of the made-up clusters J, seen from the real one's side, in the real cluster's listed tidal radii; scale: true tidal radius over the listed one"""
    P = []; top = alive(age)
    for j in J:
        k = (L.m[j] > lim) & (L.m[j] < top); y = L.X[j][k]; p, q = scale * (y @ S[1]), scale * (y @ S[2]); k = p * p + q * q < 1
        if deep < 50: k &= abs(y @ S[0]) < deep
        P.append(np.stack([p[k], q[k]]))
    return np.concatenate(P, 1)
EDGE = np.array([0, .125, .25, .375, .5, .625, .75, .875, 1.0001])
def radii(m):
    """per cluster: how far its listed stars lie from the listed middle, in tidal radii (no direction)"""
    return {i: h for i, h in ((i, (m.rho.values[j] / m.RJ.values[j])) for i, j in m.groupby("id").indices.items())}
def asked(L, r, g, rho, lam=1., size=1., deep=99., draws=60, dirt=0., how="own", edge=False):
    """what the made-up clusters of one library ask of the real cluster r, whose listed stars lie at the distances rho from the middle: matched on the half-star radius of those same stars (how="table": on the older table's); the made-up stars are weighted so that as many lie at each distance as in the real list. Then the change that comes from finding the middle with only n stars. edge: the list loses stars where the cluster is thin, not where they are far out (weights follow the flattened outline). dirt: share of strangers, spread evenly"""
    S = side(r.l, r.b, r.distance_50); sc = lam ** (1 / 3); lim = r.faint; age = 10 ** (r.age - 6); bad = np.full(9, np.nan); J, wide = L.match((np.median(rho) if how == "own" else r.R / r.RJ) * size / sc, r.M * lam, age, lim, g=g)
    if wide > 9: return bad, wide, len(J)
    p, q = pool(L, J, S, lim, age, sc, deep)
    if len(p) < 60: return bad, 99., len(J)
    q, p = np.r_[q, -q], np.r_[p, p]        # the made-up disc is the same above and below
    if dirt: k = int(dirt / (1 - dirt) * len(p)); a, b = np.sqrt(g.random(k)), 2 * np.pi * g.random(k); p, q = np.r_[p, a * np.cos(b)], np.r_[q, a * np.sin(b)]
    x = np.hypot(p, q); fr, fm = np.histogram(rho, EDGE)[0] / len(rho), np.histogram(x, EDGE)[0] / len(x); u = np.where(fm > 0, fr / np.maximum(fm, 1e-9), 0.)
    if how == "table": u = np.ones(len(u))
    if edge: h = x > .4; e = np.clip((p[h].var() / q[h].var()) ** .25, .7, 1.6); y = np.minimum(np.hypot(p / e, q * e), 1.); w = np.interp(y, .5 * (EDGE[1:] + EDGE[:-1]), u)
    else: w = u[np.clip(np.searchsorted(EDGE, x, side="right") - 1, 0, len(u) - 1)]
    r2 = np.maximum(p * p + q * q, 1e-12); c, s = (p * p - q * q) / r2, 2 * p * q / r2; wm = lambda v, k=slice(None): (w[k] * v[k]).sum() / max(w[k].sum(), 1e-12); o = np.zeros(9); o[0], o[1], o[2] = wm(x * c) / wm(x), wm(x * s) / wm(x), wm(c); o[3] = np.log((wm(p * p) - wm(p) ** 2) / (wm(q * q) - wm(q) ** 2)); o[4:7] = [wm(c, k) if w[k].sum() > 0 else np.nan for k in ((x > a) & (x <= b) for a, b in ((0, .25), (.25, .5), (.5, 9)))]; o[7] = wm(x * x) / wm(x) ** 2
    n = min(len(rho), 600); i = g.choice(len(p), (draws, n), p=w / w.sum()); P, Q = p[i], q[i]; o[:4] += (many(P - np.median(P, 1)[:, None], Q - np.median(Q, 1)[:, None]) - many(P, Q)).mean(0) * n / len(rho); o[8] = len(p); return o, wide, len(J)
def places(c, m, more=None):
    """REAL SHAPES: opens the places of the stars. -> one row of shape() per cluster of c"""
    k = np.ones(len(m), bool) if more is None else more; m = m[k]; l, b = where(m.ra.values, m.dec.values); G = dict(tuple((i, (l[j], b[j])) for i, j in m.groupby("id").indices.items())); O = np.full((len(c), 9), np.nan)
    for i, r in enumerate(c.itertuples()):
        if r.id not in G or len(G[r.id][0]) < 12: continue
        F0, F = frame(np.float64(r.l), np.float64(r.b)), frame(*G[r.id])[:, 0]; h = F @ F0[0]; O[i] = shape(r.distance_50 * (F @ F0[1]) / h / r.RJ, r.distance_50 * (F @ F0[2]) / h / r.RJ)
    return O
class Fit:
    """all clusters together: Q = k + L + F (N - L); N, L: what Newton and what the galaxies' law ask; F = 1 Newton, F = 0 the law; k: one more flattening, the same in all clusters, from any other cause. weights 1 / (noise of n stars + own scatter)"""
    def __init__(s, Q, N, L, v, k=True):
        ok = np.isfinite(Q) & np.isfinite(N) & np.isfinite(L) & np.isfinite(v); s.y, s.v, s.ok = (Q - L)[ok], v[ok], ok; s.X = np.c_[(N - L)[ok], np.ones(ok.sum())] if k else (N - L)[ok][:, None]; s.t2 = .003
        for _ in range(25): b, r = s.fit(); s.t2 = np.clip(s.t2 * np.mean(np.clip(r * r / (s.v + s.t2), 0, 9)) / .985, 1e-5, .2)
    def fit(s, w=None):
        q = (1. if w is None else w) / (s.v + s.t2); h = np.ones(len(s.y))
        for _ in range(6): a = s.X * (q * h)[:, None]; b = np.linalg.solve(a.T @ s.X, a.T @ s.y); r = s.y - s.X @ b; z = abs(r) / np.sqrt(s.v + s.t2); h = np.where(z < 3, 1, 3 / np.maximum(z, 1e-9))
        return b, r
    def read(s, n=300, seed=1): g = np.random.default_rng(seed); N = len(s.y); return s.fit()[0], np.std([s.fit(np.bincount(g.integers(0, N, N), minlength=N))[0] for _ in range(n)], 0)
def noise(A, n): return .5 * A[:, 7] / np.asarray(n, float)        # variance of Q from n stars with no shape: half of <r^2>/<r>^2 over n
def mean(y, v, X=None, n=300, seed=1, also=()):
    """robust weighted mean (or fit on X) with errors from drawing the clusters again; also: other columns (asked shapes) averaged with the very same clusters and weights"""
    k = np.isfinite(y) & np.isfinite(v) & (np.isfinite(X).all(1) if X is not None else True)
    for a in also: k &= np.isfinite(a)
    X = np.ones((k.sum(), 1)) if X is None else X[k]; f = Fit(y[k], np.ones(k.sum()), np.zeros(k.sum()), v[k], k=False); f.X = X
    for _ in range(25): b, r = f.fit(); f.t2 = np.clip(f.t2 * np.mean(np.clip(r * r / (f.v + f.t2), 0, 9)) / .985, 1e-5, .2)
    q = 1 / (f.v + f.t2); w = (X * q[:, None]); return (*f.read(n, seed), *[np.linalg.solve(w.T @ X, w.T @ a[k]) for a in also])
def smooth(A, c, H):
    """asked shapes with the noise of the made-up clusters taken out: each column as a smooth function (second order) of squeeze, half-star radius, share of stars beyond half the tidal radius, mass, age and direction, fitted over all 2,360 clusters"""
    u = lambda v: (v - np.mean(v)) / np.std(v); V = [u(np.log(np.clip(c.sq.values, .3, 5.5))), u(np.array([np.median(H[i]) for i in c.id])), u(np.array([(H[i] > .5).mean() for i in c.id])), u(np.log(c.M.values)), u(np.clip(c.age.values, 8, 8.9))]; C, S = np.cos(2 * c.f.values), np.sin(2 * c.f.values); X = np.stack([np.ones(len(c)), *V, *[V[i] * V[j] for i in range(5) for j in range(i, 5)], C, S, *[C * v for v in V], V[0] ** 3, C * np.clip(abs(c.b.values) / 30, 0, 1)], 1); B = A.copy()
    for j in range(7):
        w = np.isfinite(A[:, j]) * np.sqrt(np.clip(A[:, 8], 0, 3000)); w = np.nan_to_num(w); y = np.nan_to_num(A[:, j])
        for _ in range(4): b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]; r = y - X @ b; t = 1.4826 * np.median(abs(r[w > 0])); w = np.where(abs(r) > 5 * t, 0, w)
        B[:, j] = np.where(np.isfinite(A[:, j]), X @ b, np.nan)
    return B
def askedof(tag, c, H=None, sq=None):
    """the asked shapes of a table for the clusters of c, each at its own squeeze (between or beyond the two made-up discs, by the logarithm; below the thin one with 0.65 of that slope, as the runs for half its squeeze show); smoothed if H (distances of the listed stars) is given"""
    z = [np.load(f) for f in sorted(glob.glob(os.path.join(BIG2, "ask_%s_[0-9]*.npz" % tag)))]; i = np.concatenate([a["id"] for a in z]); T, S = np.concatenate([a["thin"] for a in z]), np.concatenate([a["sun"] for a in z]); j = np.argsort(i); j = j[np.searchsorted(i[j], c.id.values)]; assert (i[j] == c.id.values).all(); w = (np.log(np.clip(c.sq.values if sq is None else sq, .3, 5.5)) / np.log(3.14))[:, None]; w = np.where(w < 0, .65 * w, w); A = T[j] + (S[j] - T[j]) * w; A[:, 7] = .5 * (T[j][:, 7] + S[j][:, 7]); A[:, 8] = np.minimum(T[j][:, 8], S[j][:, 8]); return A if H is None else smooth(A, c, H)
