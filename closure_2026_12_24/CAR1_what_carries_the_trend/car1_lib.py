"""CAR1 library: a fair race between gas share and what travels with it, on two witnesses (line widths of discs, speeds of small companions).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, csv, math; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); D22 = os.path.join(REPO, "closure_2026_12_22"); E_ = os.path.join(REPO, "_external_data")
sys.path[:0] = [os.path.join(REPO, "closure_2026_12_24", "CGS1_companions_by_gas_share"), os.path.join(D22, "GSH1_gas_share_of_equal_discs")] + [os.path.join(D22, d) for d in ("APF1_apertif_fresh_outer_speeds", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos")]
import numpy as np, cgs1_lib as L, cgs1_models as CM
from scipy.special import erf
from scipy.spatial import cKDTree
A0, G, HE, MID, L10 = L.A0, L.G, L.HE, L.MID, np.log10; END = "CAR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
RAW = ("ms", "mg", "size", "colour", "profile", "sersic", "crowd", "dist", "tilt", "bands")            # measured quantities
NOISE = dict(ms=.12, mg=.06, size=.05, colour=.03, profile=.03, sersic=.10, crowd=.15, dist=.02, tilt=.03, bands=.04)   # dex or mag
CAND = ("gas", "size", "area", "colour", "profile", "sersic", "crowd", "dist", "tilt", "bands"); SD = {}
JW = json.load(open(os.path.join(D22, "GSH1_gas_share_of_equal_discs", "gsh1_width.json")))
def atlas():
    p = os.path.join(E_, "car1", "atlas.npz")
    if not os.path.exists(p):
        import apf1_light as LI; F = json.load(open(os.path.join(D22, "APF1_apertif_fresh_outer_speeds", "apf1_light.json"))); o = {k: [] for k in ("ra", "dec", "a50", "d26", "gr", "ba", "n", "bands")}
        for x in csv.DictReader(open(LI.SGA)):
            q = LI.light(x); n = LI.f(x["sersic"]); zz = [L10(q[b]) + F[b]["c0"] + F[b]["c1"] * (q["gr"] - .6) if q[b] > 0 else np.nan for b in ("fw", "fz")]
            for k, v in dict(ra=q["ra"], dec=q["dec"], a50=q["a50"], d26=q["d26"], gr=q["gr"], ba=q["ba"], n=n if .3 <= n <= 6 else np.nan, bands=zz[0] - zz[1]).items(): o[k].append(v)
        os.makedirs(os.path.dirname(p), exist_ok=True); np.savez(p, **{k: np.array(v, float) for k, v in o.items()})
    return dict(np.load(p))
def crowd(ra, dec, cz, mb):
    """log distance in Mpc on the sky (0.1 to 10) to the nearest galaxy at least as heavy in stars as 10^10.3, within 1000 km/s, itself left out"""
    N = L.neighbours(); k = N["lm"] > 10.3; u, c = N["u"][k], N["cz"][k]; t = cKDTree(u); D = cz / 70 / (1 + cz / 3e5); p = L.xyz(ra, dec); o = np.full(len(ra), 10.)
    nb = t.query_ball_point(p, 2 * np.sin(np.minimum(5 / D, .8) / 2))
    for i, a in enumerate(nb):
        if not a: continue
        a = np.array(a); s = 2 * np.arcsin(np.clip(np.linalg.norm(u[a] - p[i], axis=1) / 2, 0, 1)); q = (abs(c[a] - cz[i]) < 1000) & ~((s * 206265 < 20) & (abs(c[a] - cz[i]) < 400))
        if q.any(): o[i] = max(s[q].min() * D[i], .05)
    return L10(np.minimum(o, 5.))
def raw(ms, mg, g, D, ra, dec, cz):
    a = atlas(); f = lambda k: a[k][g]
    return np.stack([ms, mg, L10(f("a50") * D * 1e3 / 206265), f("gr"), L10(f("d26") * 30 / f("a50")), L10(f("n")), crowd(ra, dec, cz, ms), L10(D), L10(np.clip(f("ba"), .05, 1)), f("bands")], 1)
def shrink(U, noise=None, off=False):
    """the most likely true numbers behind the measured ones (each error independent, spread of the sample as the prior), and the spread left. Star mass leans only on gas, colour and distance: its error of 0.12 dex cannot be seen in the tight link between light, size and profile, see DEPARTURES.md"""
    if off: return U.copy(), np.zeros((len(RAW), len(RAW)))
    n2 = np.array([{**NOISE, **(noise or {})}[k] ** 2 for k in RAW]); mu = np.median(U, 0); d = U - mu; s = 1.4826 * np.median(abs(d), 0); d = np.clip(d, -4 * s, 4 * s); C = np.cov(d.T); I = np.linalg.inv(C); q = [RAW.index(k) for k in ("ms", "mg", "colour", "dist")]; I[0] = 0; I[0, q] = np.linalg.inv(C[np.ix_(q, q)])[0]; A = n2[:, None] * I; I[:, 0] = I[0]; return U - d @ A.T, np.diag(n2) - n2[:, None] * I * n2[None]
def cands(V, mb=None, sd=None):
    """each candidate at fixed ordinary mass, over its own spread. gas stays in dex as x too"""
    ms, mg = V[:, 0], V[:, 1]; m = L10(10 ** ms + 10 ** mg); r = {k: V[:, RAW.index(k)] for k in RAW[2:]}; r["area"] = ms - 2 * r["size"]; r["gas"] = mg - ms - MID(np.clip(m, 8.5, 11.5)); o = {}; s_ = {}
    for k in CAND:
        y = r[k]; q = np.ones(len(y), bool)
        for _ in range(4): p = np.polyfit(m[q] - 10.5, y[q], 2); e = y - np.polyval(p, m - 10.5); s = 1.4826 * np.median(abs(e[q])); q = abs(e) < 3 * s
        s = sd[k] if sd else s; s_[k] = s; o[k] = np.clip(e / s, -4, 4)
    return m, o, s_
# ------------------------------------------------------------ witness 1: line widths
def discs(blue=None):
    import dsc2_build as B2; T = dict(np.load(os.path.join(E_, "gsh1", "fashi.npz"))); i = B2.tilt(T["sba"]); ms = T["msS"]
    k = ~T["seen"] & np.isfinite(ms) & ~np.isin(T["n"], JW["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["snr"] >= 15) & (T["eW"] < .1 * T["W"]) & (i >= 45) & (i <= 80) & (T["ebv"] < .15) & (T["comp"] == 0)
    mb = L10(10 ** ms + 10 ** (T["mhi"] + HE)); k &= (mb >= 9) & (mb < 11.5); T = {a: b[k] for a, b in T.items()}; i = i[k]; xw = L10(T["W"] / 2 / np.sin(np.radians(i)) / 150); U = raw(T["msS"], T["mhi"] + HE, T["sga"], T["D"], T["ra"], T["dec"], T["cz"]); ok = np.isfinite(U).all(1); n0 = len(ok)
    x = U[:, 1] - U[:, 0] - MID(np.clip(mb[k], 8.5, 11.5)); v = math.log10(150) + JW["p0"] + JW["p1"] * xw + JW["lean"] * x; return dict(U=U[ok], v=v[ok], xw=xw[ok], x=x[ok], inc=i[ok], snr=T["snr"][ok], n0=n0)
def law(ms, mg, ft="canonical", s=0., sm=0., g=0., D_=0., ring=0., rl=0., gl=0., sl=0., x=None):
    """GSH1's own forecast of the law at its ring, ordinary matter alone"""
    r = 1.10 * 10 ** (.506 * (mg - HE) - 3.293) / 2; x = 0 if x is None else x; r = r * 10 ** (D_ + ring + rl * x); gn = (1.12 * 10 ** (ms + s + sm * (ms - 10.5) + 2 * D_ + sl * x) + 1.28 * 10 ** (mg + g + 2 * D_ + gl * x)) * G / r ** 2; return .5 * L10(r * (gn / 2 + np.sqrt(gn * gn / 4 + A0[ft] * gn)))
SYS = [dict(s=.1), dict(sm=.03), dict(g=.06), dict(D_=.02), dict(ring=.05), dict(rl=.03), dict(gl=.025), dict(sl=.01)]
def steps(m, lo=9., d=.25): j = np.floor((m - lo) / d).astype(int); n = np.bincount(j - j.min()); j = j - j.min(); u = np.flatnonzero(n >= 40); X = (j[:, None] == u[None]).astype(float); X = X[:, :]; rest = ~X.any(1); X[rest, np.abs(j[rest, None] - u[None]).argmin(1)] = 1; return np.c_[X, m - 10.5]
def fit_t(X, y, w=None, nu=4., p=None):
    w = np.ones(len(y)) if w is None else w; s = np.std(y) * .8 if p is None else p[1]; b = np.zeros(X.shape[1]); q = np.ones(len(y))
    for _ in range(60):
        W = w * q; n = np.linalg.solve((X.T * W) @ X + 1e-9 * np.eye(X.shape[1]), X.T @ (W * y)); r = y - X @ n; s = math.sqrt((W * r * r).sum() / w.sum()); q = (nu + 1) / (nu + (r / s) ** 2)
        if abs(n - b).max() < 1e-7: break
        b = n
    return n, s
ll_t = lambda X, y, p, nu=4.: -np.log(p[1]) - (nu + 1) / 2 * np.log1p(((y - X @ p[0]) / p[1]) ** 2 / nu)
# ------------------------------------------------------------ witness 2: companions
class Comp:
    def __init__(s, **o):
        s.H, s.Q, s.o = L.sample(**o); H, Q = s.H, s.Q; a = atlas(); t = cKDTree(L.xyz(np.nan_to_num(a["ra"]), np.nan_to_num(a["dec"]))); u = np.unique(Q["i"]); d, g = t.query(L.xyz(H["ra"][u], H["dec"][u])); U = raw(H["ms"][u], H["mg"][u], g, H["D"][u], H["ra"][u], H["dec"][u], H["cz"][u]); ok = np.isfinite(U).all(1) & (d < 1e-5); s.nh0 = len(u); new = np.full(len(H["ms"]), -1); new[u[ok]] = np.arange(ok.sum()); k = new[Q["i"]] >= 0
        s.i = new[Q["i"]][k]; s.U = U[ok]; s.R, s.dv = Q["R"][k], Q["dv"][k]; s.K = L.kernel(); s.W = s.o["W"]; s.x = H["x"][u[ok]]; s.pos = L.xyz(H["ra"], H["dec"])[u[ok]] * (H["cz"][u[ok]] / 70)[:, None]
    def s0(s, ms, mg, ft="canonical", model="law"): return L.sigma(L.v2(model, ms, mg, ft), s.i, s.R, s.K)
    def cells(s, m, x=None): return np.digitize(s.R, L.RINGS) * 100 + np.clip(((m[s.i] - 9.7) / .4).astype(int), 0, 3) * 10 + (0 if x is None else np.digitize(x[s.i], (-.15, .15)))
EV = 25.
def fit_c(dv, s0, X, ce, W, w=None, th=None, f=None, it=80):
    """speeds: a Gaussian of width s0 10^(X th) with 25 km/s of error on a flat floor, floor share free per cell. th, f, loglik each, weights"""
    w = np.ones(len(dv)) if w is None else w; th = np.zeros(X.shape[1]) if th is None else th.copy(); nce = ce.max() + 1; f = np.full(nce, .2) if f is None else f; nc = np.maximum(np.bincount(ce, w, nce), 1e-9); q2 = dv ** 2
    for n in range(it):
        P_, v, s2 = dens(dv, s0, X, W, th); p = (1 - f[ce]) * P_; p = p / (p + f[ce] / (2 * W)); f = np.clip(np.bincount(ce, w * (1 - p), nce) / nc, 1e-4, .999); k = 2.302585 * v / s2; r = w * p * k * (q2 / s2 - 1); h = 2 * w * p * k * k; d = np.clip(np.linalg.solve((X.T * h) @ X + 1e-6 * np.eye(X.shape[1]), X.T @ r), -.15, .15); th = th + d
        if n > 5 and abs(d).max() < 2e-5: break
    return th, f, r, h
def dens(dv, s0, X, W, th): v = s0 ** 2 * 10 ** (2 * np.clip(X @ th, -1.5, 1.5)); s2 = v + EV ** 2; s = np.sqrt(s2); return np.exp(-.5 * dv ** 2 / s2) / (s * math.sqrt(2 * math.pi)) / erf(W / s / math.sqrt(2)), v, s2
def ll_c(dv, s0, X, ce, W, th, f): return np.log((1 - f[ce]) * dens(dv, s0, X, W, th)[0] + f[ce] / (2 * W))
def score(X, Z, r, h):
    """rise in loglik from each column of Z by itself, from the base fit alone"""
    B = np.linalg.solve((X.T * h) @ X + 1e-9 * np.eye(X.shape[1]), (X.T * h) @ Z); Zp = Z - X @ B; g = r @ Zp; H = (h[:, None] * Zp ** 2).sum(0); return .5 * g * g / H, g / H, H ** -.5
