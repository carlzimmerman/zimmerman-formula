#!/usr/bin/env python3
"""THQ1, blind second program: level, spread and gas share of the same discs at once. Rules: ../FROZEN_CRITERIA.md, choices: CHOICES.md
  python3 -B thq1b.py skies | check | known | run | mutate | exact | row t1 [t3 ...]
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__)); LANES = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(os.path.dirname(LANES), "_external_data")
CACHE = os.path.join(HERE, "cache"); GS = os.path.join(LANES, "GSH1_gas_share_of_equal_discs"); DS = os.path.join(LANES, "DSC2_line_width_ladder")
G = 4.30091e-6; UNIT = 3.0856775814913673e19 / 1e6; A0 = dict(canonical=9.3603e-11 * UNIT, alt=1.1312e-10 * UNIT); HE = math.log10(1.33); LN = math.log(10)
RHO0 = 3 * 0.07 ** 2 / (8 * math.pi * G); COLD = 5.41 / 6.41; L10 = np.log10; P10 = lambda x: np.exp(LN * x)
nfw = lambda x: np.log1p(x) - x / (1 + x)
WJ = json.load(open(os.path.join(GS, "gsh1_width.json"))); WA = json.load(open(os.path.join(DS, "dsc2_width.json")))
np.seterr(all="ignore")          # the Accelerate library gives false warnings in matrix products; numbers are checked to be finite where they are used
usual = np.poly1d(WJ["mid"])
LINES = []


def say(*a):
    s = " ".join(str(x) for x in a); LINES.append(s); print(s, flush=True)


def save(name, R=None):
    open(os.path.join(HERE, name + ".out"), "w").write("\n".join(LINES) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
    if R is not None: json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v))


# ------------------------------------------------------------------ the two skies, from the raw catalogues
def read_skies():
    import h5py
    f = h5py.File(os.path.join(EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data"]
    ms, hi, d30 = (g["dicts/masses." + k][:].astype(float) for k in ("stellar", "HI", "dm_30kpc")); own = g["parent_halo_index"][:]; cen = g["central"][:].astype(bool)
    hd = lambda k: h["dicts/" + k][:].astype(float)[own]
    share = hd("masses.dm") / hd("masses.total"); z = 0.19202866820626086; rc = 3 * (0.068 ** 2) * (0.3 * (1 + z) ** 3 + 0.7) / (8 * math.pi * G)
    m25, m5 = hd("virial_quantities.m2500c"), hd("virial_quantities.m500c"); ok = cen & (ms > 10 ** 8.8) & (hi > 0) & (d30 > 0) & (m25 > 0) & (m5 > 0)
    r25 = (3 * m25 / (4 * math.pi * 2500 * rc)) ** (1 / 3); r5 = (3 * m5 / (4 * math.pi * 500 * rc)) ** (1 / 3); near = (r25 < 30 * 1.3) & (r25 > 30 / 1.3)
    M, R = np.where(near, m5, m25), np.where(near, r5, r25)
    with np.errstate(all="ignore"): slope = np.clip((L10(M * share) - L10(d30)) / (L10(R) - L10(30.0)), 0.4, 2.0)
    say(f"Simba: {ok.sum()} centrals; r2500 near 30 kpc {near[ok].mean():.2f}; median log dark mass inside 30 kpc {np.median(L10(d30[ok])):.2f}, slope {np.median(slope[ok]):.2f}")
    np.savez(os.path.join(CACHE, "simba.npz"), ms=L10(ms[ok]), hi=L10(hi[ok]), y=np.stack([L10(d30[ok]), slope[ok]], 1))
    dt = np.dtype([("id", "i8"), ("desc", "i8"), ("up", "i8"), ("fl", "i4"), ("ud", "f4"), ("pos", "f4", 6), ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"), ("v", "f4"), ("r", "f4"), ("o", "f4", 4), ("auv", "f4"), ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"), ("osm", "f4"), ("osfr", "f4"), ("ouv", "f4"), ("e", "f4")])
    assert dt.itemsize == 128, dt.itemsize
    u = np.memmap(os.path.join(EXT, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), dt, "r"); a = u[(u["up"] == -1) & (u["sm"] > 10 ** 8.0)]
    a = a[a["sfr"].astype(float) > 1e-11 * a["sm"].astype(float)]; sm = a["sm"].astype(float); rng = np.random.default_rng(11); keep = (sm > 10 ** 10) | (rng.random(len(a)) < 0.25); a, sm = a[keep], sm[keep]
    z = 1 / 0.842842 - 1; E2 = 0.307 * (1 + z) ** 3 + 0.693; x = 0.307 * (1 + z) ** 3 / E2 - 1; dv = 18 * math.pi ** 2 + 82 * x - 39 * x * x; rcz = 3 * 0.0678 ** 2 * E2 / (8 * math.pi * G)
    Mv = a["m"].astype(float) / 0.678; Rv = (3 * Mv / (4 * math.pi * dv * rcz)) ** (1 / 3); q = a["v"].astype(float) / np.sqrt(G * Mv / Rv)
    c = np.geomspace(2.17, 80, 5000); cv = np.interp(q, np.sqrt(0.21622 * c / nfw(c)), c); rs = Rv / cv; rho = Mv / nfw(cv)
    t = np.geomspace(1, 300, 9000); mean = nfw(t) / t ** 3; c2 = np.exp(np.interp(-np.log(200 * RHO0 * 4 * math.pi / 3 * rs ** 3 / rho), -np.log(mean), np.log(t)))
    M2 = rho * nfw(c2); o = np.argsort(sm); say(f"UniverseMachine: {len(o)} star-forming centrals kept; M200 over virial {np.median(M2 / Mv):.2f}; concentration {np.median(c2):.1f}")
    np.savez(os.path.join(CACHE, "um.npz"), ms=L10(sm)[o], y=np.stack([L10(M2), L10(c2)], 1)[o])


class Simba:
    GX, GY, H = np.arange(7.8, 12.21, 0.1), np.arange(7.2, 11.41, 0.1), 0.05

    def __init__(s):
        p = os.path.join(CACHE, "simba_grid.npz"); d = np.load(os.path.join(CACHE, "simba.npz")); X, Y = np.stack([d["ms"], d["hi"]], 1), d["y"]
        if not os.path.exists(p):
            T = cKDTree(X); mid = np.empty((len(s.GX), len(s.GY), 2))
            for i, a in enumerate(s.GX):
                for j, b in enumerate(s.GY):
                    dd, n = T.query([a, b], 400); h = max(0.12, dd[40]); w = np.exp(-0.5 * (dd / h) ** 2); q = X[n] - [a, b]; A = np.c_[np.ones(400), q]
                    mid[i, j] = np.linalg.solve((A.T * w) @ A + np.diag([0, 1e-3, 1e-3]) * w.sum(), (A.T * w) @ Y[n])[0]
            fx, fy = np.arange(7.8, 12.21, s.H), np.arange(7.2, 11.41, s.H); g = np.stack(np.meshgrid(fx, fy, indexing="ij"), -1).reshape(-1, 2)
            nn = T.query(g, 25)[1].reshape(len(fx), len(fy), 25).astype(np.int32); np.savez(p, mid=mid, nn=nn)
        q = np.load(p); s.mid, s.nn = q["mid"], q["nn"]; s.res = Y - s.middle(X[:, 0], X[:, 1])

    def middle(s, a, b):
        u, v = np.clip((a - 7.8) / 0.1, 0, len(s.GX) - 1.001), np.clip((b - 7.2) / 0.1, 0, len(s.GY) - 1.001); i, j = u.astype(int), v.astype(int); u, v = (u - i)[..., None], (v - j)[..., None]; m = s.mid
        return (1 - u) * ((1 - v) * m[i, j] + v * m[i, j + 1]) + u * ((1 - v) * m[i + 1, j] + v * m[i + 1, j + 1])

    def dark(s, lm, lh, lr, U, dm, dc):
        y = s.middle(lm, lh)
        if U is not None:
            i = np.clip(np.rint((lm - 7.8) / s.H).astype(int), 0, s.nn.shape[0] - 1); j = np.clip(np.rint((lh - 7.2) / s.H).astype(int), 0, s.nn.shape[1] - 1); y = y + s.res[s.nn[i, j, (U * 25).astype(int)]]
        return G * P10(y[..., 0] + dm + y[..., 1] * (lr - L10(30.0)) - lr)


class UM:
    def __init__(s):
        d = np.load(os.path.join(CACHE, "um.npz")); s.x, Y = d["ms"], d["y"]; s.g = np.arange(8.1, 11.76, 0.05); T = []
        for u in s.g:
            h = 0.06 if u < 11.4 else 0.1; n = slice(*np.searchsorted(s.x, [u - 3 * h, u + 3 * h])); q = s.x[n] - u; w = np.exp(-0.5 * (q / h) ** 2); A = np.c_[np.ones(len(q)), q]; T.append(np.linalg.solve((A.T * w) @ A, (A.T * w) @ Y[n])[0])
        s.T = np.array(T); s.sl = (s.T[-1] - s.T[-5]) / 0.2; s.res = Y - s.middle(s.x); s.at = np.searchsorted(s.x, np.arange(7.5, 12.5, 0.001))

    def middle(s, a):
        e = np.maximum(a - s.g[-1], 0); return np.stack([np.interp(a, s.g, s.T[:, 0]) + e * s.sl[0], np.interp(a, s.g, s.T[:, 1])], -1)

    def dark(s, lm, lh, lr, U, dm, dc):
        y = s.middle(lm)
        if U is not None: y = y + s.res[np.clip(s.at[np.clip(np.rint((lm - 7.5) * 1000).astype(int), 0, len(s.at) - 1)] + (U * 40).astype(int) - 20, 0, len(s.x) - 1)]
        M, c = P10(y[..., 0] + dm), P10(y[..., 1] + dc); R = (3 * M / (800 * math.pi * RHO0)) ** (1 / 3); r = P10(lr); return G * COLD * M * nfw(np.minimum(r / R, 1) * c) / nfw(c) / r


SKY = {}


def skies():
    if not SKY: SKY.update(simba=Simba(), um=UM())
    return SKY


# ------------------------------------------------------------------ discs
tilt = lambda ba: np.degrees(np.arccos(np.sqrt(np.clip((ba ** 2 - 0.04) / 0.96, 0, 1))))


def surface(ms, mg):
    """log density of the listed masses: exponent of a 4th order polynomial, by greatest likelihood; first and second derivatives at each disc"""
    h = 0.1; ex, ey = np.arange(6.5, 12.6, h), np.arange(7.0, 11.8, h); N = np.histogram2d(ms, mg, (ex, ey))[0]; cx, cy = np.meshgrid(ex[1:] - h / 2 - 10, ey[1:] - h / 2 - 9.8, indexing="ij")
    P = [(i, j) for i in range(5) for j in range(5 - i)]; A = np.stack([cx.ravel() ** i * cy.ravel() ** j for i, j in P], 1); n = N.ravel(); w = n + 0.1; q = np.linalg.lstsq(A * np.sqrt(w)[:, None], np.log(w) * np.sqrt(w), rcond=None)[0]
    L = lambda q: (n * (A @ q)).sum() - np.exp(np.minimum(A @ q, 30)).sum(); old = L(q)
    for _ in range(300):
        mu = np.exp(np.minimum(A @ q, 30)); st = np.linalg.solve((A.T * mu) @ A + 1e-6 * np.eye(len(P)), A.T @ (n - mu)); f = 1.0
        while L(q + f * st) < old and f > 1e-6: f /= 2
        q = q + f * st; new = L(q)
        if abs(new - old) < 1e-6: break
        old = new
    x, y = ms - 10, mg - 9.8

    def d(k, v, m):
        return float(np.prod([k - a for a in range(m)])) * v ** (k - m) if k >= m else 0 * v
    s = lambda a, b: sum(c * d(i, x, a) * d(j, y, b) for c, (i, j) in zip(q, P))
    return np.stack([s(1, 0), s(0, 1)], -1), np.stack([s(2, 0), s(1, 1), s(0, 2)], -1)


def discs(which="fashi", lo=45, hi=80, snr=15, mmin=9.5, mmax=11.5, zlight=False, blue=False, lean=True, shuffle=None, ring=1.0, wide=False):
    if which == "both":
        a, b = (discs(w, lo, hi, snr, mmin, mmax, zlight, blue, lean, shuffle, ring) for w in ("fashi", "alfalfa")); return finish({k: np.concatenate([a[k], b[k]]) for k in a if k != "steps"})
    if which == "fashi":
        T = dict(np.load(os.path.join(EXT, "gsh1", "fashi.npz"))); i = tilt(T["sba"]); ms = np.load(os.path.join(EXT, "gsh1", "zlight.npy")) + 2 * L10(T["D"]) if zlight else T["msS"]; gr = T["gr"]; W = T["W"]; J = WJ
        k = ~T["seen"] & np.isfinite(ms) & ~np.isin(T["n"], WJ["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["snr"] >= snr) & (T["eW"] < 0.1 * W) & (T["ebv"] < 0.15) & (T["comp"] == 0); eg = np.hypot(np.clip(np.nan_to_num(T["emhi"], nan=0.05), 0, 0.3), 0.05)
    else:
        T = {a: np.array(b) for a, b in json.load(open(os.path.join(EXT, "dsc2", "discs.json"))).items()}; i = tilt(T["ba"]); i2 = tilt(T["sba"]); ms = T["msS"]; gr = np.where(np.isfinite(T["gi"]), 0.70 * T["gi"] - 0.02, 0.6); W = T["W"]; used = set(json.load(open(os.path.join(DS, "used_in_width.json")))); J = WA
        k = (T["code"] == 1) & (T["snr"] * np.sqrt(W / 200) >= 12) & (T["D"] > 15) & (abs(i - i2) < 8) & (T["eW"] < 0.2 * W) & np.isfinite(ms) & (T["mhi"] > 7) & np.array([n not in used for n in T["n"]]); eg = np.full(len(ms), 0.06)
    k &= (i >= lo) & (i <= hi) & ((gr < 0.65) | (not blue))
    T = dict(ms=ms[k], mg=T["mhi"][k] + HE, eg=eg[k], gr=np.clip(gr[k], -0.3, 1.6), inc=i[k], W=W[k], sw=np.clip(T["eW"][k] / W[k], 0, 0.2) / LN, sd=np.clip(T["eD"][k] / T["D"][k], 0, 0.3) / LN); mb = L10(10 ** T["ms"] + 10 ** T["mg"])
    if shuffle is not None:
        rng = np.random.default_rng(shuffle); o = np.argsort(mb); p = np.arange(len(o))
        for a in range(0, len(o), 100): p[o[a:a + 100]] = rng.permutation(o[a:a + 100])
        q = (T["mg"] - T["ms"])[p]; T["ms"] = mb - L10(1 + 10 ** q); T["mg"] = T["ms"] + q; T["gr"] = T["gr"][p]; T["eg"] = T["eg"][p]
    if wide: T["sw"] = np.maximum(T["sw"], np.interp(mb, [9.75, 10.25, 10.75, 11.25], [.040, .034, .029, .026]))          # FASHI against ALFALFA widths of the same galaxies, signal to noise above 15
    T["gf"], T["hf"] = surface(T["ms"], T["mg"]); T["mb"] = mb; T["x"] = T["mg"] - T["ms"] - usual(np.clip(mb, 8.5, 11.5)); T["xw"] = L10(T["W"] / 2 / np.sin(np.radians(T["inc"])) / 150); T["p1"] = np.full(len(mb), J["p1"])
    T["v"] = math.log10(150) + J["p0"] + J["p1"] * T["xw"] + (WJ["lean"] * T["x"] if lean else 0); T["ring"] = np.full(len(mb), math.log10(1.10 / 2 * ring) - 3.293); q = (mb >= mmin) & (mb < mmax); return finish({a: b[q] for a, b in T.items()})


def finish(T, need=60):
    j = np.floor((T["mb"] - 8.5) / 0.25 + 1e-9).astype(int); T["steps"] = [np.flatnonzero(j == a) for a in np.unique(j) if (j == a).sum() >= need]; return T


# ------------------------------------------------------------------ one speed per disc and draw
KEYS = ["s", "sm", "col", "h2", "g", "D", "w0", "w1", "wl", "ring", "rlean", "glean", "slean", "dm", "dc", "a0"]
MID = dict(col=0.2, h2=0.10); SIG = dict(s=.10, sm=.03, col=.2, h2=.07, g=.06, D=.02, w0=.01, w1=.016, wl=.008, ring=.05, rlean=.03, glean=.025, slean=.01, dm=.10, dc=.05, a0=.10)


class Draws:
    def __init__(s, T, K, seed):
        r = np.random.default_rng(seed); n = len(T["ms"]); s.z = r.normal(size=(4, K, n)); s.U = r.random((K, n)); s.T = T; s.c = {}; s.own = None

    def masses(s, e):
        if e in s.c: return s.c[e]
        m, (a, b, c) = behind(s.T, e); l1 = np.sqrt(a); l2 = b / l1; l3 = np.sqrt(np.maximum(c - l2 * l2, 1e-6)); o = (m[0] + l1 * s.z[0], m[1] + l2 * s.z[0] + l3 * s.z[1]); s.c = {e: o}; return o


def behind(T, e):
    """middle and covariance of the true log masses behind the listed ones"""
    d2 = 4 * T["sd"] ** 2; A, B, C = e * e + d2, d2, T["eg"] ** 2 + d2
    if "as_a2" in T: return (T["ms"] + e * e * T["as_a2"], T["mg"]), (A, B, C)          # only for control 3
    g = T["gf"]; h11, h12, h22 = T["hf"].T
    m = (T["ms"] + np.clip(A * g[:, 0] + B * g[:, 1], -.5, .5), T["mg"] + np.clip(B * g[:, 0] + C * g[:, 1], -.5, .5))
    p11, p12, p21, p22 = A * h11 + B * h12, A * h12 + B * h22, B * h11 + C * h12, B * h12 + C * h22
    a = np.clip(A + p11 * A + p12 * B, .1 * A, 1.5 * A); c = np.clip(C + p21 * B + p22 * C, .1 * C, 1.5 * C); b = B + p11 * B + p12 * C; r = np.clip(b / np.sqrt(a * c), -.95, .95); return m, (a, r * np.sqrt(a * c), c)


def speed(T, model, a0, th, lm, lg, U=None):
    lr = 0.506 * (lg - HE) + T["ring"] + th["D"] + th["ring"] + th["rlean"] * T["x"]; lm = lm + th["s"] + th["sm"] * (lm - 10.5) + th["col"] * (T["gr"] - 0.6) + 2 * th["D"]; lg = lg + th["g"] + 2 * th["D"]
    b = G * (1.12 * (1 + max(th["h2"], 0)) * P10(lm + th["slean"] * T["x"] - lr) + 1.28 * P10(lg + th["glean"] * T["x"] - lr))
    if model == "law": q = a0 * P10(th["a0"] + lr); v2 = 0.5 * (b + np.sqrt(b * b + 4 * b * q))
    else: v2 = b + skies()[model].dark(lm, lg - HE, lr, U, th["dm"], th["dc"])
    return 0.5 * L10(v2)


def mock(T, dr, model, a0, th, e, tl=3.0):
    lm, lg = dr.masses(e)
    if dr.own is None: i = np.radians(T["inc"]); t = np.clip(i + math.radians(tl) * dr.z[3], 0.1, math.pi / 2); dr.own = T["p1"] * (T["sw"] * dr.z[2] + L10(np.sin(t) / np.sin(i)))
    return speed(T, model, a0, th, lm, lg, dr.U) + dr.own - th["w0"] - th["w1"] * T["xw"] - th["wl"] * T["x"]


zero = lambda **k: dict({a: 0.0 for a in KEYS}, **k)


def huber(Y, A, it=8):
    w = np.ones(len(Y))
    for _ in range(it):
        AW = A * w[:, None]; q = np.linalg.solve(AW.T @ A, AW.T @ Y); r = Y - A @ q; sc = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
    return q[1], w, q


def three(T, y):
    """median, robust spread and slope with x in each step; y may hold many draws. All medians, all spreads, all slopes"""
    y = np.atleast_2d(y); K = len(y); O = []
    for n in T["steps"]:
        Y = y[:, n].ravel(); m = np.median(Y); A = np.stack([np.ones(len(n)), T["x"][n], T["mb"][n] - T["mb"][n].mean()], 1); O.append((m, 1.4826 * np.median(abs(Y - m)), huber(Y, np.tile(A, (K, 1)), 6)[0]))
    return np.array(O).T.ravel()


def errors(T, y, rng, R=400):
    """covariance of the three numbers by redrawing discs"""
    s = len(T["steps"]); C = np.zeros((3 * s, 3 * s))
    for a, n in enumerate(T["steps"]):
        Y = y[n]; N = len(n); A = np.stack([np.ones(N), T["x"][n], T["mb"][n] - T["mb"][n].mean()], 1); w = huber(Y, A)[1]; I = rng.integers(0, N, (R, N)); Q = Y[I]; m = np.median(Q, 1); sd = 1.4826 * np.median(abs(Q - m[:, None]), 1)
        cnt = np.stack([np.bincount(i, minlength=N) for i in I]).astype(float); AA = (A[:, :, None] * A[:, None, :] * w[:, None, None]).reshape(N, 9); q = np.linalg.solve((cnt @ AA).reshape(R, 3, 3), (cnt @ (A * (w * Y)[:, None]))[..., None])[:, 1, 0]
        k = [a, s + a, 2 * s + a]; C[np.ix_(k, k)] = np.cov(np.stack([m, sd, q]))
    return C


# ------------------------------------------------------------------ the fit
ES = np.round(np.arange(0.04, 0.2001, 0.02), 3); EF = np.round(np.arange(0.04, 0.2001, 0.01), 3); EJ = (0.04, 0.12, 0.20)


class Fit:
    """one model and one set of discs: the three numbers as a function of the unknowns"""
    def __init__(s, T, model, a0, mid=MID, sig=SIG, off=(), K=40, tl=3.0, floor=(.008, .008, .010), seed=77, Kj=None, one=False):
        s.one = one
        s.T, s.model, s.a0, s.tl, s.floor = T, model, a0, tl, floor; s.mid = zero(**mid); s.off = set(off) | ({"dm", "dc"} if model == "law" else {"a0"}) | ({"dc"} if model == "simba" else set()); s.sig = sig; s.keys = [k for k in KEYS if k in sig and k not in s.off]
        m, _ = behind(T, 0.12); s.ref = speed(T, model, a0, s.mid, m[0], m[1]); dr = Draws(T, K, seed); d2 = Draws(T, Kj, seed + 1) if Kj else dr; S = lambda e, dr=dr, **k: three(T, mock(T, dr, model, a0, dict(s.mid, **k), e, tl) - s.ref); s.S0 = np.array([S(e) for e in ES]); J, H = [], []; N = s.S0.shape[1]
        for e in EJ:
            c = S(e, d2) if Kj else s.S0[list(ES).index(e)]; j, h = np.zeros((N, len(s.keys))), np.zeros((N, len(s.keys)))
            for q, k in enumerate(s.keys): up, dn = S(e, d2, **{k: s.mid[k] + sig[k]}), S(e, d2, **{k: s.mid[k] - sig[k]}); j[:, q] = (up - dn) / 2; h[:, q] = (up + dn) / 2 - c
            J.append(j); H.append(h)
        lag = lambda e: [np.prod([(e - b) / (a - b) for b in EJ if b != a]) for a in EJ]; s.S = np.array([[np.interp(e, ES, s.S0[:, i]) for i in range(N)] for e in EF]); s.J = np.array([sum(w * q for w, q in zip(lag(e), J)) for e in EF]); s.H = np.array([sum(w * q for w, q in zip(lag(e), H)) for e in EF])

    def data(s, v, rng, R=400, add=None):
        y = v - s.ref; d = three(s.T, y); return (d if add is None else d + add), errors(s.T, y, rng, R)

    def solve(s, d, C, mask=None, a0free=False, es=None, one=None):
        """least chi-square with penalties over all unknowns and the star-mass error. mask: which numbers count; one: spread charged only where the model spreads too much"""
        one = s.one if one is None else one; n = len(d) // 3; F = np.repeat(np.array(s.floor) ** 2, n); mask = np.ones(3 * n, bool) if mask is None else mask; W = np.linalg.inv((C + np.diag(F))[np.ix_(mask, mask)]); use = [i for i, k in enumerate(s.keys) if k != "a0" or a0free]; pen = np.array([0.0 if s.keys[i] == "a0" else 1.0 for i in use]); best = None
        ih = [i for i, a in enumerate(use) if s.keys[a] == "h2"]; low = -s.mid["h2"] / s.sig["h2"] if ih else None; allc = []; sp = np.zeros(3 * n, bool); sp[n:2 * n] = True; sp = sp[mask]; dd = d[mask]
        for e in (EF if es is None else es):
            q = list(EF).index(e); S, J, H = s.S[q][mask], s.J[q][mask][:, use], s.H[q][mask][:, use]; t = np.zeros(len(use)); fix = False

            def res(t):
                r = dd - S - J @ t - H @ (t * t); return np.where(sp & (r > 0), 0, r) if one else r
            for _ in range(25):
                r = res(t); Jt = J + 2 * H * t
                if one: Jt = np.where((sp & (r == 0))[:, None], 0, Jt)
                A = Jt.T @ W @ Jt + np.diag(pen); b = Jt.T @ W @ r - pen * t
                if fix: A[ih[0], :] = 0; A[:, ih[0]] = 0; A[ih[0], ih[0]] = 1; b[ih[0]] = 0
                st = np.linalg.solve(A, b); t = t + st
                if ih and not fix and t[ih[0]] < low: t[ih[0]] = low; fix = True
                if abs(st).max() < 1e-5: break
            r = res(t); c = float(r @ W @ r + pen @ (t * t)); allc.append(c)
            if best is None or c < best["C"]: best = dict(C=c, e=float(e), t=t, pen=float(pen @ (t * t)), fit=s.S[q] + s.J[q][:, use] @ t + s.H[q][:, use] @ (t * t), use=[s.keys[i] for i in use])
        best["over_e"] = allc; best["value"] = {k: float(s.mid[k] + s.sig[k] * a) for k, a in zip(best["use"], best["t"])}; best["pull"] = {k: float(a) for k, a in zip(best["use"], best["t"])}; best["d"] = d; return best

    def direct(s, b, d, C, K=40, seed=901):
        """the same numbers from fresh skies at the best values, no short cut"""
        S = three(s.T, mock(s.T, Draws(s.T, K, seed), s.model, s.a0, dict(s.mid, **b["value"]), b["e"], s.tl) - s.ref); n = len(d) // 3; r = d - S; q = slice(n, 2 * n); r[q] = np.minimum(r[q], 0) if s.one else r[q]; return float(r @ np.linalg.solve(C + np.diag(np.repeat(np.array(s.floor) ** 2, n)), r) + b["pen"]), S

    def sample(s, rng):
        """a made-up sample with this model true and every unknown drawn"""
        e = float(rng.uniform(.04, .20)); th = dict(s.mid)
        for k in s.keys:
            if k == "a0": continue
            th[k] = s.mid[k] + s.sig[k] * rng.normal()
            while k == "h2" and th[k] < 0: th[k] = s.mid[k] + s.sig[k] * rng.normal()
        n = len(s.T["steps"]); return mock(s.T, Draws(s.T, 1, int(rng.integers(1 << 31))), s.model, s.a0, th, e, s.tl)[0], rng.normal(size=3 * n) * np.repeat(s.floor, n), e, th


def limits(c):
    c = np.array(c); q = minimize_scalar(lambda k: -chi2.logpdf(c, k).sum(), bounds=(1, 300), method="bounded").x; return dict(dof=float(q), p99=float(chi2.ppf(.99, q)), p999=float(chi2.ppf(.999, q)), top=float(c.max()), mean=float(c.mean()))


def build(T, **k): return {m: Fit(T, m[0], A0.get(m[1]), **k) for m in (("law", "canonical"), ("law", "alt"), ("simba", ""), ("um", ""))}


def made_up(F, M=40, seed=5):
    """C of every model on every made-up sample"""
    O = {}
    for q, (tr, Ft) in enumerate(F.items()):
        rng = np.random.default_rng([seed, q]); O[tr] = {m: [] for m in F}
        for _ in range(M):
            v, add, e, th = Ft.sample(rng)
            for m, f in F.items():
                if tr[0] == "law" and m[0] == "law" and m != tr: continue
                O[tr][m].append(f.solve(*f.data(v, rng, 200, add))["C"])
    return O


def words(F, C, U):
    """the frozen words of section 8, per footing"""
    out = {}; L = {m: limits(U[m][m]) for m in F}
    for ft in A0:
        l = ("law", ft); o = dict(C_law=C[l], lim_law=L[l]); near = {}
        for m in ("simba", "um"):
            k = (m, ""); g = C[k] - C[l]; gl = np.percentile(np.array(U[l][k]) - U[l][l], [2.5, 97.5]); gs = np.percentile(np.array(U[k][k]) - U[k][l], [2.5, 97.5])
            near[m] = "HALO NEARER" if g < -10 and g < gl[0] else "LAW NEARER" if g > 10 and g > gs[1] else "CANNOT TELL"; o[m] = dict(C=C[k], G=g, if_law=gl.tolist(), if_sky=gs.tolist(), word=near[m], lim=L[k])
        s, u = o["simba"], o["um"]
        if near["simba"] == "HALO NEARER": w = "THE LAW BREAKS, HALOS HOLD" if C[l] > L[l]["p999"] and s["C"] < s["lim"]["p99"] else "HALOS NEARER"
        elif near["simba"] == near["um"] == "LAW NEARER" and C[l] < L[l]["p99"]: w = "THE LAW HOLDS, HALOS BREAK"
        elif C[l] > L[l]["p999"] and s["C"] > s["lim"]["p999"] and u["C"] > u["lim"]["p999"] and set(near.values()) == {"CANNOT TELL"}: w = "NEITHER FITS"
        else: w = "CANNOT TELL"
        o["word"] = w; out[ft] = o
    return out


def tell(W):
    for ft, o in W.items(): say(f"  [{ft:9s}] {o['word']} | law C {o['C_law']:.1f} (99% {o['lim_law']['p99']:.1f}, 99.9% {o['lim_law']['p999']:.1f}) | " + " | ".join(f"{m} C {o[m]['C']:.1f} (99% {o[m]['lim']['p99']:.1f}, 99.9% {o[m]['lim']['p999']:.1f}) G {o[m]['G']:+.1f} (law true {o[m]['if_law'][0]:+.0f} to {o[m]['if_law'][1]:+.0f}, sky true {o[m]['if_sky'][0]:+.0f} to {o[m]['if_sky'][1]:+.0f}) {o[m]['word']}" for m in ("simba", "um")))


name = lambda m: m[0] + (" " + m[1] if m[1] else "")
f3 = lambda a: " ".join(f"{x:+.3f}" for x in a)


def describe(F, T, full=True, seed=21):
    """the real discs"""
    n = len(T["steps"]); C, R = {}, {}; part = lambda *q: np.concatenate([np.full(n, i in q) for i in range(3)])
    say(f"  {len(T['v'])} discs; steps at log ordinary mass " + " ".join(f"{np.median(T['mb'][i]):.2f}" for i in T["steps"]) + "; discs " + " ".join(str(len(i)) for i in T["steps"]))
    for m, f in F.items():
        d, V = f.data(T["v"], np.random.default_rng(seed)); b = f.solve(d, V); C[m] = b["C"]; R[name(m)] = b
        if not full: b["direct"] = f.direct(b, d, V)[0]; continue
        dc, _ = f.direct(b, d, V); b["direct"] = dc; er = np.sqrt(np.diag(V)); al = {k: f.solve(d, V, part(*q))["C"] for k, q in (("level", (0,)), ("spread", (1,)), ("gas share", (2,)), ("level and spread", (0, 1)), ("level and gas share", (0, 2)), ("spread and gas share", (1, 2)))}; b["parts"] = al; b["one_sided"] = f.solve(d, V, one=True)["C"]
        say(f"  {name(m)}: C {b['C']:.1f} (penalties {b['pen']:.1f}; direct skies {dc:.1f}); star-mass error {b['e']:.2f}; over 0.04..0.20: " + " ".join(f"{a:.0f}" for a in b["over_e"][::2]))
        for i, k in enumerate(("level", "spread", "slope")): q = slice(i * n, (i + 1) * n); say(f"    {k:7s} measured {f3(d[q])} | forecast at the best {f3(b['fit'][q])} | error {f3(er[q])}")
        say("    unknowns (value, pull): " + "; ".join(f"{k} {a:+.3f} ({b['pull'][k]:+.1f})" for k, a in b["value"].items()))
        say("    C asked alone or in pairs: " + "; ".join(f"{k} {a:.1f}" for k, a in al.items()) + "; adds: " + "; ".join(f"{k} {b['C'] - al[q]:+.1f}" for k, q in (("level", "spread and gas share"), ("spread", "level and gas share"), ("gas share", "level and spread"))) + f"; spread charged from one side only: {b['one_sided']:.1f}")
        if m[0] == "law": w = f.solve(d, V, a0free=True); b["a0free"] = dict(C=w["C"], times=10 ** w["value"]["a0"]); say(f"    a0 free: C {w['C']:.1f} at a0 times {10 ** w['value']['a0']:.2f}")
    return C, R


ROWS = dict(t1=("lean of the width rule not applied", dict(lean=False), {}), t3=("colour slope and molecular gas left out", {}, dict(mid={}, off=("col", "h2"))), t4=("both at the top of what is published", {}, dict(mid=dict(col=.4, h2=.2), off=("col", "h2"))), t5=("tilt 60 to 80", dict(lo=60), {}), t6=("signal to noise at least 30", dict(snr=30), {}), t7=("above 10^10", dict(mmin=10.0), {}), t8=("ring at 0.7", dict(ring=.7), {}), t9=("ring at 1.4", dict(ring=1.4), {}), t10=("star masses from z light", dict(zlight=True), {}), t11=("no halo freedom", {}, dict(off=("dm", "dc"))), t12=("error for what is not modelled doubled", {}, dict(floor=(.016, .016, .020))), t13=("red ones out", dict(blue=True), {}), t14=("ALFALFA alone", dict(which="alfalfa"), {}), t15=("both samples", dict(which="both"), {}),
            t21=("NOT IN THE RULES: spread charged only where a model spreads too much", {}, dict(one=True)), t22=("NOT IN THE RULES: width error as the two telescopes differ on the same galaxies", dict(wide=True), {}), t23=("NOT IN THE RULES: both", dict(wide=True), dict(one=True)),
            t24=("NOT IN THE RULES: spread charged from one side, lean of the width rule not applied", dict(lean=False), dict(one=True)), t25=("NOT IN THE RULES: spread charged from one side, ALFALFA alone", dict(which="alfalfa"), dict(one=True)))


def check():
    t0 = time.time(); T = discs(); say(f"made-up speeds only; {len(T['v'])} discs; with listed star mass below 10^8.8: {(T['ms'] < 8.8).sum()}"); F = build(T); n = len(T["steps"]); rng = np.random.default_rng(3); f = F[("law", "canonical")]; print(f"built {time.time() - t0:.0f} s", flush=True)
    base = f.S0[4]; y = mock(T, Draws(T, 10, 8), "law", f.a0, f.mid, 0.12) - f.ref; a = three(T, y); say("planted slope -0.05 comes back as " + f3((three(T, y - .05 * T["x"]) - a)[2 * n:])); say("planted level +0.03 comes back, other draws, as " + f3((three(T, y + .03) - base)[:n])); say("planted spread 0.05 comes back as " + f3(three(T, rng.normal(size=y.shape) * .05)[n:2 * n])); say("planted slope -0.05, other draws than the forecast's: " + f3((three(T, y - .05 * T["x"]) - base)[2 * n:]))
    for m, g in F.items():
        ds = []
        for i in range(6):
            v, add, e, th = g.sample(rng); k = int(np.argmin(abs(EF - e))); e = float(EF[k]); S = three(T, mock(T, Draws(T, 40, 77), g.model, g.a0, th, e) - g.ref); p = np.array([(th[a] - g.mid[a]) / g.sig[a] for a in g.keys]); ds.append(S - (g.S[k] + g.J[k] @ p + g.H[k] @ (p * p)))
        ds = np.array(ds); say(f"  short cut less direct skies, {name(m)}, root mean square: level {np.sqrt((ds[:, :n] ** 2).mean()):.4f} spread {np.sqrt((ds[:, n:2 * n] ** 2).mean()):.4f} slope {np.sqrt((ds[:, 2 * n:] ** 2).mean()):.4f}")
    U = made_up(F); np.save(os.path.join(CACHE, "made_up_main.npy"), U, allow_pickle=True); R = {}
    for m in F:
        l = limits(U[m][m]); k = int((np.array(U[m][m]) < l["p99"]).sum()); R[name(m)] = dict(l, inside=k)
        say(f"  {name(m)} true: own C mean {l['mean']:.1f}, largest {l['top']:.1f}; chi-square of {l['dof']:.1f} degrees: 99% {l['p99']:.1f}, 99.9% {l['p999']:.1f}; inside 99%: {k} of 40; " + "; ".join(f"C({name(b)}) less own {np.percentile(np.array(U[m][b]) - U[m][m], [2.5, 50, 97.5]).round(0)}" for b in F if b != m and U[m][b]))
    print(f"{time.time() - t0:.0f} s"); save("check", R)


def known():
    T = discs(mmin=9.0); n = len(T["steps"]); say("GSH1's measure: slope of the law with star-mass error 0.12, no unknown moved, colour and molecular gas out, 10^9 to 10^11.5")
    for ft in A0:
        f = Fit(T, "law", A0[ft], mid={}, sig={}); d, V = f.data(T["v"], np.random.default_rng(1)); y = (d - f.S0[4])[2 * n:]; w = 1 / np.diag(V)[2 * n:]; say(f"  [{ft}] {len(T['v'])} discs: slope {(w * y).sum() / w.sum():+.3f} (GSH1 {dict(canonical=-.062, alt=-.065)[ft]:+.3f}); by step {f3(y)}")
    say("DSC2 A2's measure: level and spread of the ALFALFA discs, its unknowns, its one-sided charge")
    sg = dict(s=.10, sm=.03, g=.04, D=.02, w0=WA["cov"][0][0] ** .5, w1=WA["cov"][1][1] ** .5, dm=.10, dc=.05)
    for lab in ("drawn as A2 draws: gas masses exact, likely true masses from star mass alone, spread not moved by the unknowns", "this program's own draws"):
        T = discs("alfalfa", lean=False); n = len(T["steps"]); C = {}; say(f"  {lab}; {len(T['v'])} discs")
        if "exact" in lab:
            h, e = np.histogram(T["ms"], np.arange(6.5, 12.3, 0.2)); c = (e[1:] + e[:-1]) / 2; k = h > 3; q = np.polyfit(c[k] - 10, np.log(h[k]), 5, w=np.sqrt(h[k])); T["as_a2"] = np.clip(np.polyval(np.polyder(q), np.clip(T["ms"], c[k][0], c[k][-1]) - 10), -8, 8); T["eg"] = T["eg"] * 0 + 1e-3
        for m in (("law", "canonical"), ("law", "alt"), ("simba", ""), ("um", "")):
            f = Fit(T, m[0], A0.get(m[1]), mid={}, sig=sg, tl=2.0, floor=(.008, 0, .010)); d = three(T, T["v"] - f.ref); sd = d[n:2 * n]; N = np.array([len(i) for i in T["steps"]]); V = np.diag(np.r_[(1.2533 * sd) ** 2 / N, (1.17 * sd) ** 2 / N + .003 ** 2, np.ones(n)])
            if "exact" in lab: f.J[:, n:2 * n] = 0; f.H[:, n:2 * n] = 0
            b = f.solve(d, V, np.arange(3 * n) < 2 * n, es=ES, one=True); C[m] = b["C"]; say(f"    {name(m)}: C {b['C']:.1f}, star-mass error {b['e']:.2f}; over it " + " ".join(f"{a:.0f}" for a in b["over_e"]))
        for ft, a, u in (("canonical", 1.9, 32.9), ("alt", -4.6, 26.4)): say(f"    [{ft}] G Simba {C[('simba', '')] - C[('law', ft)]:+.1f} (A2 {a:+.1f}); UniverseMachine {C[('um', '')] - C[('law', ft)]:+.1f} (A2 {u:+.1f})")
    save("known")


def run(mutate=False):
    T = discs(shuffle=4 if mutate else None); F = build(T); say("REAL DISCS" + (", GAS SHARES SHUFFLED" if mutate else "")); C, R = describe(F, T)
    if not mutate:
        W = words(F, C, np.load(os.path.join(CACHE, "made_up_main.npy"), allow_pickle=True).item()); tell(W); save("run", dict(models=R, words=W)); return
    old = json.load(open(os.path.join(HERE, "run.json")))["models"]
    for ft in A0:
        for m in ("simba", "um"):
            p = lambda R: (R[m]["C"] - R[m]["parts"]["level and spread"]) - (R["law " + ft]["C"] - R["law " + ft]["parts"]["level and spread"]); a, b = p(old), p(R); say(f"  [{ft}] gas-share part of G against {m}: true {a:+.1f}, shuffled {b:+.1f}: " + ("gone" if (b > a / 4 if a < 0 else b < a / 4) else "NOT GONE"))
    say("MUTATED: exit 1"); save("mutated", dict(models=R)); sys.exit(1)


def exact():
    """after the count: the least chi-square of the real discs without the short cut, every step from made-up skies"""
    from scipy.optimize import least_squares
    old = json.load(open(os.path.join(HERE, "run.json")))["models"]; T = discs(); n = len(T["steps"]); R = {}
    for one in (False, True):
        for m in (("law", "canonical"), ("law", "alt"), ("simba", ""), ("um", "")):
            f = Fit.__new__(Fit); f.model, f.a0, f.mid = m[0], A0.get(m[1]), zero(**MID); keys = [k for k in KEYS if k != "a0" and k not in ({"dm", "dc"} if m[0] == "law" else {"dc"} if m[0] == "simba" else set())]; mm, _ = behind(T, .12); ref = speed(T, f.model, f.a0, f.mid, mm[0], mm[1]); y = T["v"] - ref; d = three(T, y); V = errors(T, y, np.random.default_rng(21)); L = np.linalg.cholesky(np.linalg.inv(V + np.diag(np.repeat(np.array((.008, .008, .010)) ** 2, n)))); dr = Draws(T, 25, 77); best = None
            for e in ((.20, .16, .12, .08, .04) if one else (.20, .17)):
                def res(t):
                    q = d - three(T, mock(T, dr, f.model, f.a0, dict(f.mid, **{k: f.mid[k] + SIG[k] * a for k, a in zip(keys, t)}), e) - ref)
                    if one: q[n:2 * n] = np.minimum(q[n:2 * n], 0)
                    return np.r_[L.T @ q, t]
                lo = np.full(len(keys), -12.0); lo[keys.index("h2")] = -MID["h2"] / SIG["h2"]; t0 = np.array([old[name(m)]["pull"][k] for k in keys]) * (0.3 if one else 1); o = least_squares(res, np.clip(t0, lo + 1e-3, 12), bounds=(lo, 12.0), diff_step=0.05, x_scale=1.0, ftol=1e-3, xtol=1e-3, max_nfev=12); c = 2 * o.cost
                if best is None or c < best[0]: best = (c, e, o.x)
            R[name(m) + (" one-sided" if one else "")] = dict(C=best[0], e=best[1], pull=dict(zip(keys, best[2]))); say(f"  {'spread charged from one side' if one else 'as in the rules'}: {name(m)} C {best[0]:.1f} (short cut {old[name(m)]['one_sided' if one else 'C']:.1f}), star-mass error {best[1]:.2f}; pulls " + "; ".join(f"{k} {a:+.1f}" for k, a in zip(keys, best[2])))
    save("exact", R)


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "skies":
        read_skies(); skies(); [say(f"  {m}: scatter about the middle {np.std(k.res, axis=0).round(3)}, median offset {np.median(k.res, axis=0).round(3)}") for m, k in SKY.items()]; save("skies")
    elif c == "check": check()
    elif c == "known": known()
    elif c == "run": run()
    elif c == "mutate": run(True)
    elif c == "exact": exact()
    elif c == "row":
        for r in sys.argv[2:]:
            t0 = time.time(); LINES.clear(); lab, kt, kf = ROWS[r]; T = discs(**kt); F = build(T, Kj=15, **kf); say(f"{r} {lab}"); C, R = describe(F, T, full=False); W = words(F, C, made_up(F, seed=100 + int(r[1:]))); tell(W); say("  star-mass error: " + "; ".join(f"{k} {b['e']:.2f}" for k, b in R.items()) + " | C from direct skies: " + "; ".join(f"{k} {b['direct']:.1f}" for k, b in R.items())); print(f"{time.time() - t0:.0f} s", flush=True); save("row_" + r, dict(models=R, words=W))
