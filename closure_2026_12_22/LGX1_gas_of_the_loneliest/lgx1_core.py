"""LGX1 core: gas, in star masses inside 250 kpc, that the light of a group of galaxies allows. Two parts are fitted to seven rings (0 to 300 kpc) in two colours (below and above 1 keV): gas, whose light goes as gas squared, and a central point (nucleus and X-ray binaries). Errors from leaving out one sky tile at a time. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgx1_lib import *
NBIN = 4; LMXB = 9.0e28                                                                    # erg/s in 0.5 to 2 keV per solar mass of old stars (the point's unit: 1 = X-ray binaries as in nearby ellipticals, from memory of Lehmer et al.)
NEAR = 105.                                                                             # arcsec: 45 (own source) + 60 (smallest mask)
class Data:
    """hosts with their empty places; photons of the hosts only if asked for"""
    def __init__(s, real=False, nomask=False):
        H = dict(np.load(os.path.join(XL, "hosts.npz"))); Q = np.load(os.path.join(XL, "empty.npz")); i = Q["idx"]; s.i = i
        for k in ("ra", "dec", "z", "lm", "cl", "comp", "big", "near5", "near7", "S"): setattr(s, k, H[k][i])
        s.tl = Q["tl"]; s.T, s.NP = Q["T"].astype(float), Q["NP"].astype(float); s.eC, s.eT, s.eS0 = Q["eC"].astype(float), Q["eT"].astype(float), Q["eS0"]; s.lone = np.isin(s.cl, (0, 1, 2)); s.comp_ = np.isin(s.cl, (3, 5)); s.C = s.S0 = None; s.NE = s.eC.shape[1]
        if real:
            R = np.load(os.path.join(XL, "hosts_counts.npz")); assert np.array_equal(R["idx"], i); s.C, s.S0 = R["C"].astype(float), R["S0"]; s.T = R["T"].astype(float)
            if nomask: s.C, s.T, s.S0 = R["Cn"].astype(float), R["Tn"].astype(float), np.zeros(len(i))
        g = s.eS0 == 0; s.bE = np.stack([(s.eC[:, :, :9, c].sum(2) * g).sum(1) for c in (0, 1)], 1) / np.maximum((s.eT[:, :, :9].sum(2) * g).sum(1), 1)[:, None]      # counts per s and pixel in two colours, empty places without a source of their own
        s.th = .5 * (RK[1:IN + 1] + RK[:IN])[None] / DA(s.z)[:, None] * 206264.8; s.kf = np.where(s.th < NEAR, s.factor(np.arange(s.NE)), 1.) if not nomask else np.ones(s.th.shape)
        s.good = (s.T[:, :IN].sum(1) / s.NP[:, :IN].sum(1) > 40) & (s.T[:, :3].sum(1) / s.NP[:, :3].sum(1) > 40)
    def factor(s, places):
        """DEPARTURES D1: places with a source of their own are taken out, so the rest have a little less spilled light near their centre than the sky at large: empty rate within NEAR arcsec over the rate used as background"""
        k = s.lone | s.comp_; g = (s.eS0[k][:, places] == 0)[:, :, None] & (s.th[k] < NEAR)[:, None, :]; return float((s.eC[k][:, places, :IN].sum(3) * g).sum() / (s.bE[k].sum(1)[:, None, None] * s.eT[k][:, places, :IN] * g).sum())
    def play(s, v):
        """the v-th empty place of every host in the host's role"""
        import copy; o = copy.copy(s); o.C, o.T, o.S0 = s.eC[:, v].copy(), s.eT[:, v], s.eS0[:, v]; g = (s.eS0 == 0) & (np.arange(s.NE) != v); o.bE = np.stack([(s.eC[:, :, :9, c].sum(2) * g).sum(1) for c in (0, 1)], 1) / np.maximum((s.eT[:, :, :9].sum(2) * g).sum(1), 1)[:, None]; o.good = (o.T[:, :IN].sum(1) / s.NP[:, :IN].sum(1) > 40) & (o.T[:, :3].sum(1) / s.NP[:, :3].sum(1) > 40); o.kf = np.where(s.th < NEAR, s.HALF[v % 2], 1.) if hasattr(s, 'HALF') else s.halves(v); return o
    def halves(s, v): s.HALF = [s.factor(np.arange(1, s.NE, 2)), s.factor(np.arange(0, s.NE, 2))]; return np.where(s.th < NEAR, s.HALF[v % 2], 1.)      # the factor for a place comes from the other half of the places
_G = {}
def model(d, law=None, gam=1.8, nh=3e20, **k):
    """counts per host, ring and colour: gas of one star mass inside 250 kpc; central point of LMXB x star mass"""
    key = (id(d.z), law, gam, nh, BKv(), tuple(sorted(k.items())))
    if key not in _G:
        if law is None: a, l = gastab(nh=nh, band=0, **k), gastab(nh=nh, band=1, **k)
        else: q = {x: v for x, v in k.items() if x not in ("kT0", "Tm")}; a, l = lawtab(law, nh=nh, **q), lawtab(law, nh=nh, band=1, **q)
        ga, gl = look(a, d.lm, d.z)[:, :IN], look(l, d.lm, d.z)[:, :IN]; PT = np.array([point(z) for z in ZN]); sh = np.array([np.interp(np.log(d.z), np.log(ZN), PT[:, r]) for r in range(IN)]).T; pw = [LMXB * 10 ** d.lm * np.exp(np.interp(np.log(d.z), np.log(ZN), np.log([lightpoint(z, gam, nh, b) for z in ZN]))) for b in (0, 1)]
        _G[key] = np.stack([gl, ga - gl], 2), np.stack([sh * pw[1][:, None], sh * (pw[0] - pw[1])[:, None]], 2)
    return _G[key]
import lgx1_lib as _L
def BKv(): return _L.BK
def stack(d, sel, w=None, zero="empty", add=None, scale=1., rings=range(IN), cols=(0, 1), **k):
    """per tile: summed excess, gas and point patterns, and variance (from the background only) by ring and colour"""
    g, p = model(d, **k); u = np.flatnonzero(sel & d.good); w = np.ones(len(d.z)) if w is None else w; u = u[w[u] > 0]; W = w[u][:, None, None]; t = d.T[u][:, :IN, None]; e = t / d.NP[u][:, :IN, None]
    b = d.bE[u] if zero == "empty" else d.C[u, -1] / np.maximum(d.T[u, -1], 1)[:, None]; B = b[:, None, :] * t * d.kf[u][:, :, None]; C = d.C[u][:, :IN] + (0 if add is None else add[u]); X, G, P, V = W * (C - B), W * g[u] * e * scale, W * p[u] * e * scale, W ** 2 * d.bE[u][:, None, :] * t; m = np.zeros((IN, 2), bool); m[np.ix_(list(rings), list(cols))] = True; tl = d.tl[u]; n = int(d.tl.max()) + 1
    f = lambda A: np.stack([np.bincount(tl, A[:, r, c], n) for r in range(IN) for c in (0, 1) if m[r, c]], 1); return dict(X=f(X), G=f(G), P=f(P), V=f(V), n=len(u), u=u, w=w[u], nt=len(np.unique(tl)))
def solve2(X, G, P, V, point_=True, prior=None):
    """gas light a (in units of one star mass squared) and point p by least squares"""
    I = 1 / V; A = np.stack([G, P], 1) if point_ else G[:, None]; F = A.T @ (A * I[:, None]); y = A.T @ (I * X)
    if prior is not None and point_: F[1, 1] += 1 / prior[1] ** 2; y[1] += prior[0] / prior[1] ** 2
    s = np.linalg.solve(F, y); return np.r_[s, np.zeros(2 - len(s))], np.linalg.inv(F)[0, 0]
def fit(L, point_=True, prior=None):
    """L: stacks of several bins that share one gas share f. Returns a, its error (tiles left out), the point per bin, chi-square"""
    n = len(L[0]["X"])
    def one(keep):
        num = den = 0; ps = []
        for s in L:
            q = [s[k][keep].sum(0) for k in ("X", "G", "P", "V")]; a, v = solve2(*q, point_, prior); num += a[0] / v; den += 1 / v; ps.append(a[1])
        return num / den, ps, den
    al = np.ones(n, bool); a, ps, den = one(al); use = np.flatnonzero(sum(s["V"].sum(1) for s in L) > 0); J = np.array([one(np.arange(n) != t)[0] for t in use]); e = float(np.sqrt((len(J) - 1) * np.mean((J - J.mean()) ** 2))); Jp = np.array([one(np.arange(n) != t)[1] for t in use]); ep = np.sqrt((len(J) - 1) * np.mean((Jp - Jp.mean(0)) ** 2, 0)); c = 0.; nd = 0
    for s, p in zip(L, ps): X, G, P, V = (s[k].sum(0) for k in ("X", "G", "P", "V")); c += float((((X - a * G - p * P) ** 2) / V).sum()); nd += len(X) - (1 if point_ else 0)
    return dict(a=float(a), e=max(e, float(den ** -.5)), ej=e, epoisson=float(den ** -.5), p=[float(x) for x in ps], ep=[float(x) for x in ep], chi2=c, dof=nd - 1, n=[s["n"] for s in L])
sq = lambda a: float(np.sign(a) * np.sqrt(abs(a)))
def fr(o, k=2.): return sq(o["a"]), sq(o["a"] - k * o["e"]), sq(o["a"] + k * o["e"])
def bins_(d, edges=EB4): return [(d.lm >= a) & (d.lm < b) for a, b in zip(edges[:-1], edges[1:])]
def matchw(d, a, b):
    """weights for group b that give it group a's mix of star mass (0.1 dex) and redshift (0.02); cells without both are dropped from a"""
    c = np.floor((d.lm - 10.6) / .1 + 1e-9).astype(int) * 20 + np.clip((d.z / .02).astype(int), 0, 19); na, nb = (np.bincount(c[x & d.good], minlength=400).astype(float) for x in (a, b)); w = np.zeros(len(d.z)); w[b] = (na / np.maximum(nb, 1) * (nb > 0))[c[b]]; w[a] = (nb > 0)[c[a]]; return w
def measure(d, group, w=None, zero="empty", point_=True, bright=True, prior=None, sel=None, **k):
    """gas of a group, all star masses together and per bin; hosts with a source of their own set apart and fitted by themselves with all their light given to gas"""
    s0 = d.S0 > 0; sel = group if sel is None else group & sel; out = {}; bb = bins_(d)
    L = [stack(d, sel & ~s0 & x, w, zero, **k) for x in bb]; out["all"] = fit([l for l in L if l["n"]], point_, prior); out["bin"] = [fit([l], point_, prior) if l["n"] else dict(a=0., e=1e3, ej=1e3, epoisson=1e3, p=[0.], ep=[0.], chi2=0., dof=0, n=[0]) for l in L]; out["L"] = L; br = [stack(d, sel & s0 & x, w, zero, **k) for x in bb]; out["bright_n"] = [x["n"] for x in br]; out["phi"] = [float(b["w"].sum() / max(b["w"].sum() + l["w"].sum(), 1e-9)) for b, l in zip(br, L)]; ab = []
    for b in br: X, G = b["X"].sum(0), b["G"].sum(0); ab.append(sq(X.sum() / G.sum()) if b["n"] else 0.)
    out["bright_f"] = ab; return out
def add_bright(o, d=None, chance=None):
    """star masses of gas with the set-apart hosts added: (1 - phi) f + phi f_bright, weights of the common fit"""
    wt = np.array([1 / b["epoisson"] ** 2 for b in o["bin"]]); wt /= wt.sum(); f, lo, hi = fr(o["all"]); ph, fb = np.array(o["phi"]), np.array(o["bright_f"]); add = float((wt * ph * fb).sum()); p = float((wt * ph).sum()); return (1 - p) * f + add, (1 - p) * lo, (1 - p) * hi + add
def plant(d, f=0., p=0., seed=1, **k):
    """Poisson photons of gas f and a point p at every host"""
    g, q = model(d, **k); e = d.T[:, :IN, None] / d.NP[:, :IN, None]; return np.random.default_rng(seed).poisson(np.maximum((g * f * f + q * p) * e, 0)).astype(float)
