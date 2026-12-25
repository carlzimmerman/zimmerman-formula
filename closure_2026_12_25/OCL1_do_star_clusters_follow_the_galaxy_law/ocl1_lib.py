"""OCL1: do star clusters follow the galaxies' law? Clusters and member stars of Hunt and Reffert 2024 (Gaia DR3), on disk since September: 401 clusters nearer than 1 kpc.
Speed used: the part of each star's motion on the sky ACROSS the cluster's own motion (a wrong distance cannot touch it). km/s, pc, solar masses."""
import os, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); DAT = os.path.join(ROOT, "real_research", "data"); BIG = os.path.join(ROOT, "_external_data", "ocl1"); OUT = []
K = 4.740470446; GN = 4.30091e-3; UN = 3.24078e-11 / 1e0; A0 = dict(canonical=9.360e-11, alt=1.130e-10); PCA = 3.0857e16   # GN in pc (km/s)^2 / Msun; 1 (km/s)^2/pc = 1e6/3.0857e16 m/s^2
UN = 1e6 / PCA
def say(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
def tsv(p):
    L = [l.rstrip("\n").split("\t") for l in open(p, encoding="latin-1") if l.strip() and not l.startswith("#")]; h = [x.strip() for x in L[0]]; o = {k: [] for k in h}
    for r in L[3:]:
        for i, k in enumerate(h): o[k].append(r[i].strip() if i < len(r) else "")
    return o
def num(v): return np.array([float(x) if x else np.nan for x in v])
def table():
    t = tsv(os.path.join(DAT, "oc_hunt2024_clusters.tsv")); return {k: (np.array(v) if k in ("Name", "Type") else num(v)) for k, v in t.items()}
def members():
    """all member files in one npz: star columns + index of the cluster in the table"""
    f = os.path.join(BIG, "members.npz")
    if not os.path.exists(f):
        C = table(); ix = {n: i for i, n in enumerate(C["Name"])}; col = ("inrj", "inrt", "Prob", "RA_ICRS", "DE_ICRS", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "pmRApmDECor", "Plx", "e_Plx", "RUWE", "NSS", "Gmag", "BP-RP", "RV", "e_RV", "Mass50"); o = {k: [] for k in col}; o["c"] = []
        for p in sorted(glob.glob(os.path.join(DAT, "opencluster_hr24", "members", "*.tsv"))):
            t = tsv(p); n = len(t["Name"]); nm = os.path.basename(p)[:-4]; i = ix.get(nm, ix.get(t["Name"][0])); o["c"].append(np.full(n, i))
            for k in col: o[k].append(num(t[k]))
        np.savez(f, **{k.replace("-", ""): np.concatenate(v) for k, v in o.items()})
    z = np.load(f); return {k: z[k] for k in z.files}
# ---------- what gravity asks for: spread of one part of the speed, whole cluster, stars laid out as a Plummer ball with half its stars inside R50 on the sky
_r = np.geomspace(1e-3, 1e3, 4000); _w = _r ** 2 * (1 + _r ** 2) ** -2.5 * _r; _w /= _w.sum(); _m = (_r / np.sqrt(1 + _r ** 2)) ** 3
def spread(M, R, law=None, boost=1.):
    """sigma^2 = <g r> / 3. law None: Newton; else a0 in m/s^2 with g^2/(a0+g) = gN (no outside pull)"""
    M, R = np.atleast_1d(M).astype(float), np.atleast_1d(R).astype(float); gN = GN * M[:, None] * _m / (R[:, None] * _r) ** 2; a = 0 if law is None else law / UN
    g = gN if law is None else .5 * (gN + np.sqrt(gN ** 2 + 4 * a * gN)); return np.sqrt(boost * (g * _r * _w).sum(1) * R / 3)
# ---------- motions
def across(ra, de, pa, pd, ea, ed, rho, D, s0=.4, it=15, V0=None):
    """bulk motion of the cluster in space (three numbers, so the narrowing of the streaming on the sky is in it), then the parts of what is left across and along the bulk motion on the sky, and their errors (km/s)"""
    a, d = np.radians(ra), np.radians(de); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1); f = K * D / 1e3; ya, yd = f * pa, f * pd; k = np.ones(len(a), bool); s = s0
    for _ in range(it):
        w = 1 / (s * s + f * f * (ea ** 2 + ed ** 2) / 2) * k; X = np.r_[p, q]; W = np.r_[w, w]; V = np.linalg.lstsq((X * np.sqrt(W)[:, None]), np.r_[ya, yd] * np.sqrt(W), rcond=1e-9)[0]; ra_, rd_ = ya - p @ V, yd - q @ V
        n = np.hypot(p @ V, q @ V); ux, uy = (p @ V) / n, (q @ V) / n; vx, vl = -ra_ * uy + rd_ * ux, ra_ * ux + rd_ * uy; s = max(1.4826 * np.median(np.abs(vx[k])), .05); k = np.hypot(vx, vl) < 4 * np.sqrt(2) * np.hypot(s, f * np.hypot(ea, ed) / 1.414)
        if k.sum() < 8: break
    c = rho * ea * ed; return vx, vl, f * np.sqrt((ea * uy) ** 2 + (ed * ux) ** 2 - 2 * c * ux * uy), f * np.sqrt((ea * ux) ** 2 + (ed * uy) ** 2 + 2 * c * ux * uy), V
# ---------- double stars whose light Gaia sees as one: motion of the middle of light, one part on the sky, seen as steady over 34 months
def doubles(D, m1=.8, n=60000, seed=5, share=.45, med=5.03, wid=2.28, steep=3.5, sepmax=.6, plo=5.):
    g = np.random.default_rng(seed); P = 10 ** g.normal(med, wid, n) / 365.25; q = g.uniform(.1, 1, n); M = m1 * (1 + q); a = (M * P * P) ** (1 / 3); e = g.uniform(0, .8, n); E = g.uniform(0, 2 * np.pi, n)
    for _ in range(3): Ma = E; E = Ma + 0  # phase drawn even in eccentric anomaly, then weighted by time
    w = 1 - e * np.cos(E); x, y = -np.sin(E) / w, np.sqrt(1 - e * e) * np.cos(E) / w; v0 = 29.78 * np.sqrt(M / a); f = np.abs(q / (1 + q) - q ** steep / (1 + q ** steep)); th, ci = g.uniform(0, 2 * np.pi, n), g.uniform(-1, 1, n); one = v0 * f * (x * np.cos(th) + y * np.sin(th) * ci); ok = (P > plo) & (a / D < sepmax); keep = g.random(n) < w / 1.8   # time weight
    return one[ok & keep], share * (ok & keep).sum() / keep.sum()
# ---------- the star-by-star fit: a round heap of width sigma, blurred by each star's error, and a share f of doubles with the motion above (f free, 0 to 0.6, each cluster its own)
SG = np.geomspace(.03, 1.8, 46); FG = np.linspace(0, .6, 13); WIN = 1.5; _s = np.geomspace(.02, 2.2, 90); _v = np.linspace(0, WIN, 151); TAB = None
def tables(kern=None):
    global TAB
    b = np.abs(doubles(600.)[0] if kern is None else kern); h, ed = np.histogram(b, np.r_[np.linspace(0, .5, 51), np.geomspace(.52, 30, 60)]); c, h = (ed[1:] + ed[:-1]) / 2, h / h.sum(); G = lambda x, s: np.exp(-.5 * (x / s) ** 2) / s / 2.5066283
    T = np.stack([(h * .5 * (G(_v[:, None] - c, s) + G(_v[:, None] + c, s))).sum(1) for s in _s]); N = np.stack([G(_v, s) for s in _s]); tr = lambda y: 2 * np.trapz(y, _v, axis=1)[:, None]; TAB = (None, T / tr(T), N / tr(N)); return TAB
def like(v, e, grow=1.1):
    """log likelihood on the grid (sigma, f) for one cluster; stars beyond WIN left out, heap and doubles both cut there"""
    if TAB is None: tables()
    k = np.abs(v) < WIN; v, e = np.abs(v[k]), e[k] * grow; s = np.sqrt(SG[:, None] ** 2 + e ** 2); i = np.interp(np.log(s), np.log(_s), np.arange(len(_s))); j = np.broadcast_to(v / WIN * 150, i.shape); i0, j0 = np.minimum(i.astype(int), len(_s) - 2), np.minimum(j.astype(int), 149); di, dj = i - i0, j - j0
    g = lambda T: (1 - di) * ((1 - dj) * T[i0, j0] + dj * T[i0, j0 + 1]) + di * ((1 - dj) * T[i0 + 1, j0] + dj * T[i0 + 1, j0 + 1]); H, B = np.maximum(g(TAB[2]), 1e-12), np.maximum(g(TAB[1]), 1e-12)
    return np.stack([np.log((1 - f) * H + f * B).sum(1) for f in FG], 1), int(k.sum())
def marg(l): m = l.max(); p = np.exp(l - m).sum(1); return np.log(np.maximum(p, 1e-300)) + m
def best(l):
    p = np.exp(l - l.max()); p /= p.sum(); x = np.log10(SG); m = (p * x).sum(); return m, np.sqrt((p * (x - m) ** 2).sum())
class Many:
    """all clusters together: log10 sigma = base + sum c_k col_k + own scatter tau; each cluster enters with its whole likelihood, no point values"""
    def __init__(s, P): s.x = np.log10(SG); s.L = np.stack([p - p.max() for p in P])
    def ll(s, mu, tau, w=1.):
        d = -.5 * ((s.x - mu[:, None]) / tau) ** 2; t = d.max(1)[:, None]; d = d - t - np.log(np.exp(d - t).sum(1))[:, None]; a = s.L + d; m = a.max(1); return (w * (np.log(np.exp(a - m[:, None]).sum(1)) + m)).sum()
    def fit(s, base, cols, w=1., c0=None, tau0=.12, soft=.03):
        from scipy.optimize import minimize
        X = np.stack(cols, 1); f = lambda q: -s.ll(np.clip(base + X @ q[:-1], s.x[0] - .3, s.x[-1] + .3), np.hypot(np.exp(q[-1]), soft), w); r = minimize(f, np.r_[np.zeros(X.shape[1]) + .2 if c0 is None else c0, np.log(tau0)], method="Nelder-Mead", options=dict(xatol=2e-3, fatol=2e-2, maxiter=800)); return r.x
    def draws(s, base, cols, q, n=40, seed=1):
        g = np.random.default_rng(seed); N = len(s.L); return np.std([s.fit(base, cols, g.multinomial(N, np.full(N, 1 / N)).astype(float), q[:-1], np.exp(q[-1]))[:-1] for _ in range(n)], 0)
def pick(m, C, emax=.15, prob=0., ruwe=1.4, more=None, need=20):
    """star mask and cluster list (index in the table)"""
    e = K * C["dist50"][m["c"]] / 1e3 * np.hypot(m["e_pmRA"], m["e_pmDE"]) / 2 ** .5; k = (m["inrj"] == 1) & (m["Prob"] >= prob) & (m["RUWE"] < ruwe) & (m["NSS"] == 0) & (e < emax) & np.isfinite(m["pmRA"])
    if more is not None: k &= more
    n = np.bincount(m["c"][k], minlength=len(C["Name"])); return k, np.flatnonzero(n >= need)
def shape(v, e, s, grow=1.1, top=.9):
    """how boxy: 90th over 50th hundredth of |v| / spread (round heap 2.44; a box-like cut-off heap about 2; doubles push it up)"""
    x = np.abs(v) / np.sqrt(s ** 2 + (grow * e) ** 2); return np.percentile(x, 100 * top) / np.percentile(x, 50)
# ---------- side check that no trimming on the sky can touch: speeds along the line of sight (Gaia RVS); the member lists never used them
def doubles_los(n=60000, seed=6, share=.45, med=5.03, wid=2.28, m1=1.):
    """motion of the brighter star along the line of sight; periods under 3 years mostly average out (divided by 3)"""
    g = np.random.default_rng(seed); P = 10 ** g.normal(med, wid, n) / 365.25; q = g.uniform(.1, 1, n); a = (m1 * (1 + q) * P * P) ** (1 / 3); v = 29.78 * np.sqrt(m1 * (1 + q) / a) * q / (1 + q) * np.sin(g.uniform(0, 2 * np.pi, n)) * np.sqrt(1 - g.uniform(0, 1, n) ** 2); return np.where(P < 3, v / 3, v)
class Los:
    """small samples: each cluster's mean speed is free; share of doubles f and strength A common to all"""
    MU = np.linspace(-1.5, 1.5, 61); FF = np.linspace(.1, .7, 7); AA = np.linspace(-1, 2, 61)
    def __init__(s, groups, base, step, extra=.0):
        b = np.abs(doubles_los()); h, ed = np.histogram(b, np.r_[np.linspace(0, 1, 26), np.geomspace(1.1, 60, 40)]); c, h = (ed[1:] + ed[:-1]) / 2, h / h.sum(); v_ = np.linspace(0, 6, 301); G = lambda x, z: np.exp(-.5 * (x / z) ** 2) / z / 2.5066283; ss = np.geomspace(.05, 3, 60)
        N = np.stack([G(v_, z) for z in ss]); T = np.stack([(h * .5 * (G(v_[:, None] - c, z) + G(v_[:, None] + c, z))).sum(1) for z in ss]); tr = lambda y: 2 * np.trapz(y, v_, axis=1)[:, None]; N, T = N / tr(N), T / tr(T); s.l = []
        for (v, e), b0, st in zip(groups, base, step):
            v = v - np.median(v); k = np.abs(v) < 4.5; v, e = v[k], np.hypot(e[k], extra); o = np.empty((len(s.AA), len(s.FF)))
            for i, A in enumerate(s.AA):
                z = np.sqrt(10 ** (2 * np.clip(b0 + A * st, -2.5, .4)) + e ** 2); u = np.clip(np.interp(np.log(z), np.log(ss), np.arange(60)), 0, 58.999); i0 = u.astype(int); du = (u - i0)[None]; x = np.minimum(np.abs(v[None] - s.MU[:, None]) / 6 * 300, 299.999); j0 = x.astype(int); dx = x - j0
                g = lambda T_: (1 - du) * ((1 - dx) * T_[i0[None], j0] + dx * T_[i0[None], j0 + 1]) + du * ((1 - dx) * T_[i0[None] + 1, j0] + dx * T_[i0[None] + 1, j0 + 1]); H, D = np.maximum(g(N), 1e-12), np.maximum(g(T), 1e-12)
                for j, f in enumerate(s.FF): q = np.log((1 - f) * H + f * D).sum(1); o[i, j] = np.log(np.exp(q - q.max()).sum()) + q.max()
            s.l.append(o)
        s.l = np.stack(s.l)
    def best(s, w=None):
        t = s.l.sum(0) if w is None else (w[:, None, None] * s.l).sum(0); p = np.exp(t - t.max()).sum(1); p /= p.sum(); m = (p * s.AA).sum(); return m, np.sqrt((p * (s.AA - m) ** 2).sum())
    def draws(s, n=200, seed=2): g = np.random.default_rng(seed); N = len(s.l); return np.std([s.best(g.multinomial(N, np.full(N, 1 / N)).astype(float))[0] for _ in range(n)])
def los_stars(m, C, U, emax=.4, need=4, col=(.6, 1.7)):
    """stars with good line-of-sight speeds, of middling colour; groups by cluster, the narrowing of the bulk motion taken out with the bulk motion V of the cluster"""
    k = (m["inrj"] == 1) & np.isfinite(m["RV"]) & (m["e_RV"] < emax) & (m["NSS"] == 0) & (m["BPRP"] > col[0]) & (m["BPRP"] < col[1]) & np.isin(m["c"], U); n = np.bincount(m["c"][k], minlength=len(C["Name"])); return k, np.flatnonzero(n >= need)
def radial(ra, de, V): a, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1) @ V
def fake(C, m, kind, seed=0, cut=0.):
    """whole-program control: every real motion replaced by a made-up one (Newton or law), so the reading program can be run without reading anything"""
    g = np.random.default_rng(900 + seed); b, sh = doubles(500., seed=78, share=.5, med=4.8, wid=2.3, steep=4., m1=.7); bl = doubles_los(seed=67, share=.5, med=4.8, wid=2.3, m1=1.1); m = {k: v.copy() for k, v in m.items()}; C = dict(C); s = spread(np.nan_to_num(C["MassJ"], nan=1.), np.nan_to_num(C["r50Jpc"], nan=1.), A0["canonical"] if kind == "law" else None); n = len(m["c"]); S = s[m["c"]]
    a, d = np.radians(m["RA_ICRS"]), np.radians(m["DE_ICRS"]); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1); V = g.normal(0, 22, (len(s), 3))[m["c"]]; D = C["dist50"][m["c"]]; f = K * D / 1e3; dep = 1 + g.normal(0, 1, n) * C["r50Jpc"][m["c"]] / D
    z, o = g.random(n) < sh, g.integers(0, len(b), n); w = g.normal(0, 1, (2, n)) * S + z * np.stack([b[o], b[g.permutation(o)]]); bad = (np.hypot(*w) > cut * S) if cut else np.zeros(n, bool)
    m["pmRA"], m["pmDE"] = (((p * V).sum(1)) / dep + w[0]) / f + 1.15 * m["e_pmRA"] * g.normal(0, 1, n), (((q * V).sum(1)) / dep + w[1]) / f + 1.15 * m["e_pmDE"] * g.normal(0, 1, n); m["inrj"] = np.where(bad, 0, m["inrj"])
    m["RV"] = np.where(np.isfinite(m["RV"]), (np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1) * V).sum(1) + g.normal(0, 1, n) * np.hypot(S, .25) + (g.random(n) < .5) * bl[g.integers(0, len(bl), n)] + g.normal(0, 1, n) * np.nan_to_num(m["e_RV"]), np.nan)
    t = C["dist50"]; C["s_pmRA"] = C["s_pmDE"] = np.hypot(np.hypot(s, .5), .25 * t / 1e3) / (K * t / 1e3); return C, m
