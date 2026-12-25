"""LOV1, blind second program: shared parts. Leftover speeds, hosts and companions, the law's width, the likelihood, errors.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, pickle, math
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import erf
CACHE = os.environ["LOVB_CACHE"]                      # scratch folder with the cached input tables
C, G, KPC = 299792.458, 4.30091e-6, 3.0856775814913673e19
A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.36e-11), ("alt", 1.13e-10))}   # (km/s)^2 / kpc
FT = ("canonical", "alt"); HE = math.log10(1.33); ARC = 206264.806
END = "Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."
def unit(ra, de): a, d = np.radians(ra), np.radians(de); return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)
def load(name): return pickle.load(open(os.path.join(CACHE, name), "rb"))
# ------------------------------------------------------------------ the law
def g_law(M, r, a0): gn = G * M / r ** 2; return gn / 2 + np.sqrt(gn * gn / 4 + a0 * gn)
def v_law(M, r, a0): return np.sqrt(g_law(M, r, a0) * r)
_S = {}
def width(mb, R, ft, gam=2.2, rmax=1000.):
    """law's own line-of-sight speed spread of companions at projected distance R (kpc) round a point mass: isotropic orbits, number density r^-gam out to rmax"""
    key = (ft, gam, rmax)
    if key not in _S:
        gm, gR = np.linspace(8.4, 12.2, 39), np.geomspace(20, 420, 40); r = np.geomspace(18, rmax, 1200); lr = np.log(r); T = np.zeros((len(gm), len(gR)))
        for i, m in enumerate(gm):
            y = r ** -gam * g_law(10 ** m, r, A0[ft]) * r; c = np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(lr))]; p = c[-1] - c      # n sigma_r^2
            for j, Rp in enumerate(gR): t = np.linspace(0, math.acosh(rmax / Rp), 500); x = Rp * np.cosh(t); T[i, j] = np.trapz(np.interp(np.log(x), lr, p) * x, t) / np.trapz(x ** (1 - gam), t)
        _S[key] = gm, np.log(gR), np.log(T) / 2
    gm, lR, T = _S[key]; a = np.clip((mb - gm[0]) / (gm[1] - gm[0]), 0, len(gm) - 1.001); b = np.clip((np.log(R) - lR[0]) / (lR[1] - lR[0]), 0, len(lR) - 1.001); i, j = a.astype(int), b.astype(int); u, w = a - i, b - j
    return np.exp((1 - u) * (1 - w) * T[i, j] + u * (1 - w) * T[i + 1, j] + (1 - u) * w * T[i, j + 1] + u * w * T[i + 1, j + 1])
# ------------------------------------------------------------------ leftover speeds, made here from the raw tables
def smooth_out(y, cols, w): A = np.stack([np.ones(len(y))] + cols, 1); q = np.sqrt(w)[:, None]; return A @ np.linalg.lstsq(A * q, y * q[:, 0], rcond=1e-9)[0]
def like_scatter(res, feats, ok, k=200):
    """scatter of the k most similar discs (68 per cent half range), similarity by rank in each feature"""
    Z = np.stack([np.argsort(np.argsort(f + 1e-9 * np.arange(len(f)))) / len(f) for f in feats], 1); t = cKDTree(Z[ok]); k = min(k, ok.sum() // 3); _, j = t.query(Z, k); a = np.abs(res[ok][j]); return np.maximum(np.quantile(a, .6827, axis=1), .02)
def leftovers(ft, how="W20", cut=3., table="sets_canonical_W20_8.pkl", gas=True):
    o = []
    for q in load(table):
        t = q["d"]; w20, w50 = t.W20.values.astype(float), t.W50.values.astype(float); f5 = np.isfinite(w50); W = np.where(f5, np.maximum(w20, w50), w20) if how == "W20" else np.where(f5, w50, w20)
        mh = t.lmhi.values.astype(float); mb = np.log10(10 ** t.lms.values + 10 ** (mh + HE)); gs = t.x.values.astype(float); si = np.sin(np.radians(t.inc.values.astype(float))); D = t.D.values.astype(float); cz = t.cz.values.astype(float)
        v = np.log10(W / (2 * si)) - np.log10(1 + cz / C); rh = 10 ** (.506 * mh - 3.293) / 2; l = np.log10(v_law(10 ** mb, rh, A0[ft])); y = v - l
        m = mb - 10.3; ls = np.log10(si); ld = np.log10(D / 90); cols = [m, m ** 2, m ** 3, gs, gs ** 2, ls, ls ** 2, ld, ld ** 2] if gas else [m, m ** 2, m ** 3, ls, ls ** 2, ld, ld ** 2]; feats = [t.inc.values.astype(float), mb] + ([np.log10(t.snr.values.astype(float))] if q["tag"] != "cf4" else [])
        ok = np.isfinite(y) & np.isfinite(gs); y = np.where(ok, y, 0); cols = [np.where(ok, c, 0) for c in cols]; s = np.full(len(y), .06); use = ok.copy()
        for _ in range(8): r = y - smooth_out(y, cols, use / s ** 2); s = like_scatter(r, feats, ok & (np.abs(r) < 5 * s)); use = ok & (np.abs(r) < cut * s)
        o.append(dict(tag=np.full(len(t), q["tag"]), ra=t.ra.values, dec=t.dec.values, cz=cz, D=D, inc=t.inc.values.astype(float), snr=t.snr.values.astype(float), ms=t.lms.values.astype(float), mb=mb, x=gs, d=r, s=s, use=use))
    return {k: np.concatenate([p[k] for p in o]) for k in o[0]}
# ------------------------------------------------------------------ hosts and companions
_N = {}
def near():
    if not _N: H, N, _, mid = load("near.pkl"); _N.update(H=H, N=N, mid=np.poly1d(mid), tree=cKDTree(N["u"]))
    return _N
DEF = dict(iso=500., drop=.5, W=800., R=(30., 300.), beam=180., clear=False, tilt=0., smax=9., mb=(9., 11.5), D=(20., 300.), mass="table")
def sky(L, **o):
    """hosts (all lone discs with a leftover) and their companions. L: leftovers(). Host's place: atlas; speed: its own optical one where it is within 5 arcsec and 300 km/s"""
    o = {**DEF, **o}; Q = near(); N, H = Q["N"], Q["H"]; u = unit(L["ra"], L["dec"]); s, i = cKDTree(unit(np.nan_to_num(H["ra"]), np.nan_to_num(H["dec"]))).query(u); known = (s * ARC < 20) & (np.abs(H["cz"][i] - L["cz"]) < 300) & np.isfinite(H["r26"][i]) & np.isfinite(H["mb"][i])
    k = known & L["use"] & (L["D"] >= o["D"][0]) & (L["D"] <= o["D"][1]) & (L["inc"] >= o["tilt"]) & (L["s"] < o["smax"]); _, first = np.unique(np.where(k, i, -1 - np.arange(len(i))), return_index=True); one = np.zeros(len(i), bool); one[first] = True; k &= one
    T = {a: b[k] for a, b in L.items()}; i = i[k]; T["r26"] = H["r26"][i]; T["u"] = unit(H["ra"][i], H["dec"][i])
    if o["mass"] == "cgs1": T["mb"] = H["mb"][i]; T["x"] = H["x"][i]
    j = (T["mb"] >= o["mb"][0]) & (T["mb"] <= o["mb"][1]); T = {a: b[j] for a, b in T.items()}
    z0 = T["cz"] / C; Da = (T["cz"] / 70 / (1 + .775 * z0) if o["mass"] == "cgs1" else T["D"]) / (1 + z0); n = len(z0); rad = max(o["iso"], o["R"][1], 1.) / 1e3 / Da; nb = Q["tree"].query_ball_point(T["u"], 2 * np.sin(np.minimum(np.maximum(rad, 200 / ARC), .7) / 2), workers=2); c = np.array([len(a) for a in nb]); h = np.repeat(np.arange(n), c); g = np.concatenate([np.array(a, int) for a in nb])
    sep = 2 * np.arcsin(np.linalg.norm(T["u"][h] - N["u"][g], axis=1) / 2) * ARC; raw = N["cz"][g] - T["cz"][h]; me = (sep < 5) & (np.abs(raw) < 300); mine = np.full(n, -1); order = np.argsort(-sep[me], kind="stable"); mine[h[me][order]] = g[me][order]; cz = np.where(mine >= 0, N["cz"][mine], T["cz"])
    dv = (N["cz"][g] - cz[h]) / (1 + cz[h] / C); R = sep / ARC * Da[h] * 1e3; own = (g == mine[h]) | ((sep < np.maximum(1.2 * T["r26"][h], 8)) & (np.abs(dv) < 500))
    big = ~own & (R < o["iso"]) & (np.abs(dv) < 1000) & (np.nan_to_num(N["lm"][g], nan=-9) > T["mb"][h] - o["drop"]); lone = np.ones(n, bool); lone[h[big]] = False
    if o["clear"]: lone[h[~own & (sep < 180) & (np.abs(dv) < 1000)]] = False
    q = lone[h] & ~own & (np.abs(dv) < o["W"]) & (R >= o["R"][0]) & (R < o["R"][1]) & (sep > o["beam"]); new = np.cumsum(lone) - 1; T = {a: b[lone] for a, b in T.items()}; T["pos"] = T["u"] * T["D"][:, None]; P = dict(h=new[h[q]], R=R[q], dv=dv[q], lm=N["lm"][g[q]], src=N["src"][g[q]])
    return T, P, o
# ------------------------------------------------------------------ the likelihood
RING, STEP, THIRD, EV = (80., 150.), (10.2, 10.7), .02, 25.
def zscore(d, s, sharp=True): return d * (.045 / s) ** 2 if sharp else d
def design(T, P, third=THIRD, gas=True, floor="full"):
    """level in each 0.2 dex of ordinary mass, floor cell of each companion; the d-part of the cell is added in 'cellof'"""
    h = P["h"]; lev = np.clip(np.floor((T["mb"][h] - 9.) / .2 + 1e-9), 0, 12).astype(int); ring = np.digitize(P["R"], RING); mst = np.digitize(T["mb"][h], STEP) if floor != "fine" else np.clip(((T["mb"][h] - 9.6) / .3).astype(int), 0, 5)
    return dict(lev=lev, base=ring * 6 + mst, third=third, gas=gas, floor=floor, x=T["x"][h] if gas else np.zeros(len(h)))
def cellof(X, d): return X["base"] * 3 + (np.digitize(d, (-X["third"], X["third"])) if X["floor"] != "same" else 0)
def fit(dv, s0, z, X, d, W, w=None, slope=True, start=None, full=False, ev=EV):
    """companion speeds: bell curve of width s0 10^(level + c gas + b z), 25 km/s of error, cut at the window, over a flat floor whose share is free in each cell.
    Newton steps on all numbers together with the exact second derivatives; a weak pull (0.5 dex on levels, 2 on log odds of the floor) keeps empty steps finite"""
    w = np.ones(len(dv)) if w is None else w; _, lev = np.unique(X["lev"], return_inverse=True); _, cell = np.unique(cellof(X, d), return_inverse=True); nl, nc = lev.max() + 1, cell.max() + 1; n = len(dv)
    A = np.zeros((n, nl + 2)); A[np.arange(n), lev] = 1; A[:, nl] = X["x"]; A[:, nl + 1] = z if slope else 0; F = np.zeros((n, nc)); F[np.arange(n), cell] = 1; p = nl + 2; t = np.zeros(p + nc); t[p:] = -1.; pr = np.r_[np.full(nl, 4.), .05, .05 if slope else 1e9, np.full(nc, .25)]; m0 = np.r_[np.zeros(p), np.full(nc, -1.)]
    if start is not None and len(start) == len(t): t = start.copy()
    def ev_(t, deriv=True):
        e = np.clip(A @ t[:p], -1.5, 1.5); f = 1 / (1 + np.exp(-np.clip(F @ t[p:], -12, 12))); V = s0 ** 2 * 10 ** (2 * e); S = V + ev * ev; s = np.sqrt(S); q = dv * dv / S; a = W / s; er = erf(a / math.sqrt(2)); g = np.exp(-q / 2) / (s * math.sqrt(2 * math.pi) * er); u = 1 / (2 * W); L = (1 - f) * g + f * u; l = (w * np.log(L)).sum() - .5 * (pr * (t - m0) ** 2).sum()
        if not deriv: return l
        k = V / S * math.log(10); dk = 2 * math.log(10) * k * (1 - V / S); phi = np.exp(-a * a / 2) * math.sqrt(2 / math.pi) * a / er      # d ln s / d e = k; d ln erf / d ln s = -phi
        r1 = q - 1 + phi; dphi = phi * (a * a - 1 + phi); G1 = r1 * k; G2 = (-2 * q + dphi) * k * k + r1 * dk; pg = (1 - f) * g / L; L1 = pg * G1; L11 = pg * (G2 + G1 * G1) - L1 * L1; o = f * (1 - f); h1 = (u - g) * o / L; h11 = (u - g) * o * (1 - 2 * f) / L - h1 * h1; L1f = -g * G1 * o / L - L1 * h1
        gr = np.r_[A.T @ (w * L1), np.bincount(cell, w * h1, nc)] - pr * (t - m0); H = np.zeros((p + nc, p + nc)); H[:p, :p] = A.T @ (A * (w * L11)[:, None]); X_ = np.stack([np.bincount(cell, w * L1f * A[:, i], nc) for i in range(p)]); H[:p, p:] = X_; H[p:, :p] = X_.T; H[np.arange(p, p + nc), np.arange(p, p + nc)] = np.bincount(cell, w * h11, nc); H[np.diag_indices(p + nc)] -= pr; return l, gr, H
    lam = 1e-3; l, gr, H = ev_(t)
    for it in range(80):
        M = -H
        while True:
            try: st = np.linalg.solve(np.linalg.cholesky(M + lam * np.diag(np.abs(np.diag(M)) + 1.)).T, np.linalg.solve(np.linalg.cholesky(M + lam * np.diag(np.abs(np.diag(M)) + 1.)), gr))
            except np.linalg.LinAlgError: lam = max(lam * 8, 1e-3); continue
            st = np.clip(st, -.5, .5) if np.abs(st).max() > .5 else st; new = ev_(t + st, False)
            if new >= l - 1e-9: break
            lam *= 8
            if lam > 1e12: st = 0 * st; break
        t = t + st; lam = max(lam / 10, 1e-9); done = np.abs(st).max() < 1e-5; l, gr, H = ev_(t)
        if done: break
    if not full: return t[nl + 1]
    cov = np.linalg.inv(-H + 1e-12 * np.eye(len(t))); return dict(b=t[nl + 1], eb=math.sqrt(max(cov[nl + 1, nl + 1], 0)), c=t[nl], lev=t[:nl], levs=np.unique(X["lev"]), floor=1 / (1 + np.exp(-t[p:])), t=t, l=l, it=it)
def deal(mb, rng, step=.2):
    """leftovers dealt out again among hosts of like ordinary mass"""
    g = np.floor(mb / step).astype(int); o = np.arange(len(mb))
    for a in np.unique(g): i = np.flatnonzero(g == a); o[i] = rng.permutation(i)
    return o
def errors(T, P, ft, W, X, sharp=True, n=200, seed=1, S0=None, pair=None):
    """200 shuffles, 200 draws of hosts, 200 draws of 40 Mpc cubes. pair: use another dealing of leftovers for the draws (blind runs)"""
    rng = np.random.default_rng(seed); h = P["h"]; s0 = width(T["mb"][h], P["R"], ft) if S0 is None else S0; z = zscore(T["d"], T["s"], sharp); d = T["d"]; act = np.unique(h); SH = []
    for _ in range(n): o = deal(T["mb"][act], rng); q = np.arange(len(z)); q[act] = act[o]; SH.append(fit(P["dv"], s0, z[q][h], X, d[q][h], W))
    if pair is not None: z, d = z[pair], d[pair]
    HO = [fit(P["dv"], s0, z[h], X, d[h], W, w=rng.multinomial(len(T["d"]), np.full(len(T["d"]), 1 / len(T["d"]))).astype(float)[h] + 1e-9) for _ in range(n)]; CU = []
    for _ in range(n): c = np.floor(T["pos"] / 40 + rng.random(3)).astype(int); _, c = np.unique(c, axis=0, return_inverse=True); c = c.ravel(); m = c.max() + 1; CU.append(fit(P["dv"], s0, z[h], X, d[h], W, w=rng.multinomial(m, np.full(m, 1 / m)).astype(float)[c][h] + 1e-9))
    return np.array(SH), np.array(HO), np.array(CU)
