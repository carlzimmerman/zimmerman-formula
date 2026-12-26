"""TID1: small star clusters with plain Newton AND the Galaxy's tide. The real cluster is laid beside made-up ones (tid1_nbody.py) that are as wide for their tidal radius, about as heavy and about as old, seen from the same side.
Tools of OCL1 and OCL3 (stars, bulk motion, star-by-star width, the law) are used unchanged. load(motions=False) opens no motion."""
import glob, os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path[:0] = [os.path.join(ROOT, "closure_2026_12_25", d) for d in ("OCL3_star_clusters_with_gaia_dr4", "OCL1_do_star_clusters_follow_the_galaxy_law")] + [HERE]
import ocl3_lib as L3, tid1_nbody as NB
from ocl1_lib import table, spread, across, like, marg, best, Many, shape, doubles, tables, A0, K, WIN, GN, SG
from ocl3_lib import load, pick, FIT, OTHER
BIG = os.path.join(ROOT, "_external_data", "tid1"); RSUN = 8178.; TX, OM = NB.TX, NB.OM
class Library:
    """every made-up cluster at every age: places and speeds (not turning with the Galaxy) about its own middle"""
    def __init__(s, suf="", births=None, tmin=0., step=1):
        s.X, s.V, s.m, s.t, s.b, s.run = [], [], [], [], [], []
        for f in sorted(glob.glob(os.path.join(BIG, "lib%s_[0-9]*.npz" % suf))):
            z = np.load(f); b = z["birth"]
            if births is not None and not births(b): continue
            for k in range(0, len(z["t"]), step):
                if z["t"][k] < tmin: continue
                o = z["o"][k].astype(float); x, m = o[:, :3], z["m"]; c = np.zeros(3)
                for R in (25., 12., 6., 4., 3., 3.):
                    i = np.linalg.norm(x - c, axis=1) < R
                    if i.sum() < 8: break
                    c = (m[i, None] * x[i]).sum(0) / m[i].sum()
                if i.sum() < 8: continue
                v = o[:, 3:].copy(); v[:, 0] -= OM * x[:, 1]; v[:, 1] += OM * x[:, 0]; s.X.append(x - c); s.V.append(v); s.m.append(m); s.t.append(z["t"][k]); s.b.append(b); s.run.append(int(f[-7:-4]))
        s.t, s.b, s.run = np.array(s.t), np.array(s.b), np.array(s.run); q = [[seen(x, v, m, *side(a, 0., 500.)) for a in (0., 45., 90.)] for x, v, m in zip(s.X, s.V, s.m)]; s.M = np.array([np.mean([p["M"] for p in r]) for r in q]); s.x = np.array([np.mean([p["R"] / p["RJ"] for p in r]) for r in q])
def side(l, b, D):
    """line of sight and the two directions on the sky (l, b), in the frame of the made-up clusters at the real cluster's place in the Galaxy"""
    l, b = np.radians(l), np.radians(b); c, s, C, S = np.cos(l), np.sin(l), np.cos(b), np.sin(b); X, Y = D * C * c - RSUN, D * C * s; R = np.hypot(X, Y); E = np.array([[X / R, Y / R, 0], [Y / R, -X / R, 0], [0, 0, -1.]]); return E @ np.array([C * c, C * s, S]), E @ np.array([-s, c, 0]), E @ np.array([-S * c, -S * s, C])
def seen(x, v, m, n, e1, e2, mlist=.3):
    """as on the sky: tidal radius from the mass that lies inside it on the sky, half-star radius of the stars above mlist inside it"""
    p, q = x @ e1, x @ e2; r = np.hypot(p, q); o = np.argsort(r); M = np.cumsum(m[o]); w = np.flatnonzero(r[o] ** 3 * TX < GN * M); 
    if len(w) == 0: return dict(M=0., RJ=1., R=9., k=np.zeros(len(m), bool), p=p, q=q)
    M = M[w[-1]]; RJ = (GN * M / TX) ** (1 / 3); k = r < RJ; i = k & (m > mlist); return dict(M=M, RJ=RJ, R=np.median(r[i]) if i.sum() > 5 else 9 * RJ, k=k, p=p, q=q)
def mass_of(MG): return np.interp(MG, *MAIN)
MAIN = (np.arange(-1., 14.), np.array([4.11, 3.21, 2.46, 1.89, 1.51, 1.24, 1.03, .87, .735, .637, .541, .433, .328, .24, .162]))   # solar masses against Gaia's absolute brightness: the middle of the old table's own star masses (75,000 stars)
def faint(c, m, use):
    """per cluster: mass of the faintest listed star, and of the faintest star whose motion is used (95th hundredth of brightness)"""
    T = table(); av = np.nan_to_num(T["AV50"][c.o.values], nan=.5); d = 5 * np.log10(c.distance_50.values / 10) + .83 * av; g = lambda t: t.groupby("id").phot_g_mean_mag.quantile(.95).reindex(c.id).values; return mass_of(g(m[m.rho < m.RJ]) - d), mass_of(g(use) - d)
def match(L, x, M, age, tol=.12, need=12):
    """made-up clusters like the real one: width over tidal radius within 12 hundredths, mass within a factor 1.8, age within a factor 1.6 (all older than 80 million years if the real one is older than 100); limits widened step by step if fewer than need"""
    for w in (1., 1.5, 2., 3., 5., 9.):
        k = (abs(np.log(L.x / x)) < tol * w) & (abs(np.log(np.maximum(L.M, 1.) / M)) < .59 * w) & (abs(np.log(L.t / np.clip(age, 25., 560.))) < .47 * w)
        if age > 100: k &= L.t > 80
        if k.sum() >= need: return np.flatnonzero(k), w
    return np.flatnonzero(k), 99.
def stars(L, j, S, RJ, M, muse, mlist=.3, some=None, g=None):
    """star places (pc) and speeds (km/s) on the real cluster's scale: lengths in tidal radii, speeds in tidal radii times the pace of the tide"""
    q = seen(L.X[j], L.V[j], L.m[j], *S, mlist=mlist); f = RJ / q["RJ"]; h = f * np.sqrt(GN * M / RJ ** 3 / TX); k = q["k"] & (L.m[j] > muse)
    if some is not None:
        if k.sum() < some: i = np.flatnonzero(q["k"]); k = np.zeros(len(k), bool); k[i[np.argsort(-L.m[j][i])[:some]]] = True
        i = np.flatnonzero(k); i = g.choice(i, min(some, len(i)), replace=False)
    else: i = np.flatnonzero(k)
    return f * L.X[j][i], h * L.V[j][i], q
def tide(L, r, th, e, muse, mlist, kern, share, mass=1., size=1., along=False, seed=0, most=40, grow=1.1, more=0.):
    """what Newton, the tide and hidden doubles ask for: made-up clusters like the real one get the real stars' errors e and doubles (kern, share), and go through the same star-by-star fit; the middle of their widths and their scatter (log10). th: direction of the cluster's own motion on the sky (0: along l)"""
    g = np.random.default_rng(seed + int(r.id)); M = r.M * mass; RJ = r.RJ * mass ** (1 / 3); S = side(r.l, r.b, r.distance_50); J, w = match(L, r.R * size / RJ, M, 10 ** (r.age - 6)); J = g.permutation(J)[:most]; J = np.concatenate([J] * int(np.ceil(16 / len(J)))) if len(J) < 16 else J; u = S[1] * np.cos(th) + S[2] * np.sin(th) if along else -S[1] * np.sin(th) + S[2] * np.cos(th); P, sd = [], []
    for j in J:
        _, v, _ = stars(L, j, S, RJ, M, muse, mlist, len(e), g); n = len(v); y = v @ u + (g.random(n) < share) * kern[g.integers(0, len(kern), n)] + (g.normal(0, more, n) if more else 0.); sd.append(1.4826 * np.median(abs(v @ u - np.median(v @ u)))); x = grow * g.choice(e, n, replace=n > len(e)); y = y + x * g.normal(size=n); y = y - np.median(y); k = abs(y) < WIN
        if k.sum() > 11: P.append(marg(like(y[k], x[k] / grow, grow=grow)[0]))
    P = Many(P); q = P.fit(np.zeros(len(P.L)), [np.ones(len(P.L))], c0=[np.log10(np.median(sd) + .02)]); return dict(s=float(q[0]), scat=float(np.exp(q[1])), sd=float(np.median(sd)), n=len(P.L), wide=w)
def copy(L, r, q, V, g, muse, mlist, kern, share, heap=None, blow=1.15, more=0.):
    """one whole made-up cluster at the real one's place: star places and motions from a matching made-up cluster (heap=None), or a round heap of width heap (km/s); doubles by another recipe, errors as quoted times blow. q: the real cluster's used stars (their errors only). Everything in l, b."""
    n = len(q); D = r.distance_50; S = side(r.l, r.b, D); l, b = np.radians(r.l), np.radians(r.b); E = np.linalg.inv(np.stack(S))        # back from the frame of the made-up clusters to line of sight, l, b
    if heap is None:
        for _ in range(9):
            J, w = match(L, r.R / r.RJ, r.M, 10 ** (r.age - 6)); x, v, _ = stars(L, g.choice(J), S, r.RJ, r.M, muse, mlist, n, g)
            if len(x) >= min(n, 20): break
    else: s = heap; a = r.R; R = np.minimum(a / np.sqrt(g.random(n) ** (-2 / 3) - 1), 2.5 * a); d = g.normal(size=(n, 3)); x = R[:, None] * d / np.linalg.norm(d, axis=1)[:, None]; v = g.normal(0, s, (n, 3))
    if more: v = v + g.normal(0, more, v.shape)
    k = len(x); z = np.stack([x @ S[0], x @ S[1], x @ S[2]], 1); w = np.stack([v @ S[0], v @ S[1], v @ S[2]], 1); c, s, C, Z = np.cos(l), np.sin(l), np.cos(b), np.sin(b); F = np.array([[C * c, C * s, Z], [-s, c, 0], [-Z * c, -Z * s, C]]); P = D * F[0] + z @ F; W = V + w @ F; d = np.linalg.norm(P, axis=1); lo, la = np.arctan2(P[:, 1], P[:, 0]), np.arcsin(P[:, 2] / d); e1 = np.stack([-np.sin(lo), np.cos(lo), 0 * lo], 1); e2 = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], 1)
    o = g.integers(0, len(kern), k); t = (g.random(k) < share) * np.stack([kern[o], kern[g.permutation(o)]]); h = K * d / 1e3; i = g.permutation(n)[:k]; ea, ed = q.pmra_error.values[i], q.pmdec_error.values[i]; return np.degrees(lo), np.degrees(la), ((W * e1).sum(1) + t[0]) / h + blow * ea * g.normal(size=k), ((W * e2).sum(1) + t[1]) / h + blow * ed * g.normal(size=k), ea, ed, 0 * ea, D
def asked(tag):
    import pandas as pd
    R = np.concatenate([np.load(f)["R"] for f in sorted(glob.glob(os.path.join(BIG, f"ask_{tag}_[0-9]*.npz")))]); return pd.DataFrame(R, columns=["id", "s", "scat", "sd", "nmade", "wide", "sl", "th", "nuse"]).astype({"id": "int64"}).set_index("id").sort_index()
def widths(rows, grow=1.1, f0=False):
    """each cluster's whole likelihood of its width, from (speeds across, errors)"""
    return [marg(l[:, :1] if f0 else l) for l in (like(v, e, grow=grow)[0] for v, e in rows)]
class Test:
    """the comparison. P: likelihoods; U: clusters; T: log width asked by Newton and the tide"""
    def __init__(s, P, U, T, mass=1., size=1.): s.Q = Many(P); s.U = U; s.T = np.asarray(T, float); s.N = np.log10(spread(U.M * mass, U.R * size)); s.W = {f: np.log10(spread(U.M * mass, U.R * size, A0[f])) for f in A0}; s.M = U.M.values * mass; s.R = U.R.values * size
    def B(s, f="canonical", base="T", w=1.): b = s.T if base == "T" else s.N; q = s.Q.fit(b, [s.W[f] - b], w=w); return float(q[0]), float(np.exp(q[1]))
    def dB(s, f="canonical", base="T", n=40, seed=1): b = s.T if base == "T" else s.N; q = s.Q.fit(b, [s.W[f] - b]); return float(s.Q.draws(b, [s.W[f] - b], q, n, seed)[0])
    def slopes(s, n=0): Z = [0 * s.T + 1, np.log10(s.U.M.values) - 2.4, np.log10(s.U.R.values) - .5, np.log10(s.U.distance_50.values / 1000)]; q = s.Q.fit(0 * s.T, Z, c0=[-.6, .3, -.2, 0.]); return q[1:4], (s.Q.draws(0 * s.T, Z, q, n)[1:4] if n else None)
    def top(s, mu, soft=.03):
        """best log likelihood of a forecast mu with its own scatter from cluster to cluster"""
        from scipy.optimize import minimize_scalar
        f = lambda t: -s.Q.ll(np.clip(mu, np.log10(SG[0]) - .3, np.log10(SG[-1]) + .3), np.hypot(np.exp(t), soft)); r = minimize_scalar(f, bounds=(-5, 0), method="bounded", options=dict(xatol=.02)); return -r.fun, float(np.exp(r.x))
    def rivals(s):
        """log likelihoods: the tide with no free number; and rivals, the first two with none, the rest with one fitted number each"""
        from scipy.optimize import minimize_scalar
        o = {"Newton and tide (none)": (s.top(s.T)[0], np.nan), "Newton alone (none)": (s.top(s.N)[0], np.nan)}
        for f in A0: o[f"the law, {f} (none)"] = (s.top(s.W[f])[0], np.nan)
        def one(fun, lo, hi): g = np.linspace(lo, hi, 13); y = [s.top(fun(a))[0] for a in g]; i = int(np.argmax(y)); r = minimize_scalar(lambda a: -s.top(fun(a))[0], bounds=(g[max(i - 1, 0)], g[min(i + 1, 12)]), method="bounded", options=dict(xatol=.01)); return (-r.fun, float(r.x)) if -r.fun > y[i] else (y[i], float(g[i]))
        o["Newton and tide x number"] = one(lambda a: s.T + a, -.3, .3); o["Newton x number"] = one(lambda a: s.N + a, -.2, .6); o["Newton and a steady speed"] = one(lambda a: .5 * np.log10(10 ** (2 * s.N) + 10 ** (2 * a)), -1.6, -.2); o["law with smaller a0"] = one(lambda a: np.log10(spread(s.M, s.R, A0["canonical"] * 10 ** a)), -4., 0.); return o
