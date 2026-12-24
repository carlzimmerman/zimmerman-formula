"""LWT1, second program (written apart from the first): matter layouts, rotation, line builder, slope reader.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, math, warnings
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import ellipk, gammainc

np.seterr(all="ignore")
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EXT = os.path.join(REPO, "_external_data")
SPARC = os.path.join(REPO, "real_research", "data")
G = 4.30091e-6                                       # kpc (km/s)^2 / Msun
UNIT = 3.0856775814913673e19 / 1e6                   # m/s^2 to (km/s)^2/kpc
A0 = dict(canonical=9.36e-11 * UNIT, alt=1.13e-10 * UNIT)
L10 = np.log10
RULE = json.load(open(os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs", "gsh1_width.json")))
MID = np.poly1d(RULE["mid"])
SIZE_K = json.load(open(os.path.join(REPO, "closure_2026_12_22", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["size"]["k"]
RE_K = SIZE_K * 1.67835        # half-mass radius over atlas half-light axis; an n = 1 disc then has SPARC's disc length


def law(b, r, a0): return np.sqrt(0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b)))
def tot(a, b): return L10(10 ** a + 10 ** b)
def share(ms, mg): return mg - ms - MID(np.clip(tot(ms, mg), 8.5, 11.5))
def tilt(q, q0=0.2): return np.degrees(np.arccos(np.sqrt(np.clip((q * q - q0 * q0) / (1 - q0 * q0), 0, 1))))


# ---------------------------------------------------------------- matter layouts (unit mass, unit radius)
def thin_v2(x, sigma, soft, amax, n=1500):
    """V^2 / G in the plane of a flat disc of surface density sigma(a): ring potentials with elliptic integrals, softened"""
    a = (np.arange(n) + 0.5) * amax / n
    m = sigma(a) * a
    m = m / m.sum()
    h = 1e-3
    def phi(R):
        s2 = (R[:, None] + a) ** 2 + soft ** 2
        return -(2 / math.pi) * (m * ellipk(4 * R[:, None] * a / s2) / np.sqrt(s2)).sum(1)
    return x * (phi(x + h) - phi(x - h)) / (2 * h)


NS = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0, 6.0])
LX = np.linspace(-2.2, 2.2, 177)


def _stars():
    """circular speed squared of a light profile of index n: a flat disc up to n = 1.4, turning into a round body at n = 4"""
    x = 10 ** LX
    T = np.zeros((len(NS), len(x)))
    for j, n in enumerate(NS):
        b = 2 * n - 1 / 3 + 0.009876 / n
        disc = thin_v2(x, lambda a: np.exp(-b * a ** (1 / n)), 0.06, 14.0 if n <= 1 else 40.0, 3000)
        p = 1 - 0.6097 / n + 0.05463 / n ** 2
        ball = gammainc(n * (3 - p), b * x ** (1 / n)) / x        # Prugniel and Simien
        w = np.clip((L10(n) - 0.15) / (L10(4) - 0.15), 0, 1)
        T[j] = (1 - w) * disc + w * ball
    return T


GX = np.linspace(0.005, 2.5, 500)
LAYOUT = dict(apert=(0.357, 0.295, 0.38), poor=(0.0, 0.336, 0.608), rich=(0.0, 0.383, 0.398))


def gas_sigma(kind):
    """surface density of hydrogen against radius over the hydrogen radius.
    half: equal parts by mass of apert and ring; its gas curve runs through the middle of SPARC's 163 gas curves; used throughout
    apert: my fit to 34 Apertif galaxies wider than 6 beams, beam undone
    ring: a Gaussian ring at 0.39 of width 0.35 (Martinsson et al.)
    poor, rich: my fits to the gas-poor and gas-rich halves of 92 Apertif galaxies"""
    if kind == "ring":
        return lambda x: np.exp(-(x - 0.39) ** 2 / (2 * 0.35 ** 2))
    if kind == "half":
        p, q = gas_sigma("apert"), gas_sigma("ring")
        a, b = (p(GX) * GX).sum(), (q(GX) * GX).sum()
        return lambda x: p(x) / a + q(x) / b
    x0, w, d = LAYOUT[kind]
    return lambda x: (1 - d * np.exp(-(x / 0.25) ** 2)) / (1 + np.exp((x - x0) / w)) * (x < 2.5)


class Tables:
    NR = 64

    def __init__(self):
        self.stars = _stars()
        self.gas = {}
        self.kern = {}
        q = (np.arange(self.NR) + 0.5) / self.NR
        for k in ("half", "apert", "ring", "poor", "rich"):
            s = gas_sigma(k)
            c = np.cumsum(s(GX) * GX)
            self.gas[k] = (thin_v2(GX, s, 0.03, 2.5), np.interp(q, c / c[-1], GX + 0.5 * (GX[1] - GX[0])))

    def star_v2(self, n, x):
        """stars' V^2 / (G M / Re) at x = r / Re, by straight steps in log n and log x"""
        t = np.interp(L10(n), L10(NS), np.arange(len(NS)))
        j = np.minimum(t.astype(int), len(NS) - 2)
        f = (t - j)[:, None]
        u = np.clip((L10(x) - LX[0]) / (LX[1] - LX[0]), 0, len(LX) - 1.001)
        i = u.astype(int)
        g = u - i
        T = self.stars
        j = j[:, None]
        return (1 - f) * ((1 - g) * T[j, i] + g * T[j, i + 1]) + f * ((1 - g) * T[j + 1, i] + g * T[j + 1, i + 1])

    def kernel(self, own):
        """line of one ring against the ring's speed along the sight line: rows speed, columns velocity, steps of 2 km/s"""
        if own not in self.kern:
            s = math.hypot(own, 6.4 / 2.355)
            V, v = np.arange(0, 602, 2.0), np.arange(0, 662, 2.0)
            c = np.cos((np.arange(720) + 0.5) * math.pi / 720)
            self.kern[own] = np.stack([np.exp(-(v[:, None] - a * c) ** 2 / (2 * s * s)).mean(1) / s for a in V])
        return self.kern[own]


TB = None


def tables():
    global TB
    if TB is None:
        TB = Tables()
    return TB


# ---------------------------------------------------------------- halos
_LM = np.linspace(9.0, 15.0, 601)


def moster_star(lM):
    u = lM - 11.59
    return lM + L10(2 * 0.0351 / (10 ** (-1.376 * u) + 10 ** (0.608 * u)))


def _moster_table():
    """mean log halo mass at a star mass: Moster et al. 2013 today, scatter 0.15 dex in star mass, halo numbers falling as M^-0.9 with a cut near 10^14"""
    X = np.linspace(6, 12.3, 253)
    w = -0.9 * (_LM - 12) * math.log(10) - 10 ** (_LM - 14.0)
    P = np.exp(w - 0.5 * ((X[:, None] - moster_star(_LM)) / 0.15) ** 2)
    return X, (P * _LM).sum(1) / P.sum(1)


MOST = _moster_table()
_B = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json")))
COUNT = (np.array(_B["lgMb"]), np.array(_B["lgM200"]["a"]))
RHOC = 3 * 0.07 ** 2 / (8 * math.pi * G)
COLD = 5.41 / 6.41


def halo_v2(r, lM, dc=0.0):
    """NFW, concentration of Dutton and Maccio, cold share 5.41 / 6.41"""
    M = 10 ** lM
    c = 10 ** (0.905 - 0.101 * (lM + L10(0.7) - 12) + dc)
    R = (3 * M / (800 * math.pi * RHOC)) ** (1 / 3)
    f = lambda x: np.log1p(x) - x / (1 + x)
    return G * COLD * M * f(np.minimum(r, R) * c / R) / f(c) / r


# ---------------------------------------------------------------- one line for each disc
def speeds(ms, mg, lre, n, model="law", a0=None, layout="half", rh=0.0, rhlean=0.0, dm=0.0, dc=0.0, nmax=1.0):
    """rotation at 64 radii that split the gas into equal parts.  ms, mg: log masses; lre: log half-mass radius of the stars in kpc.
    nmax: light profiles steeper than this are laid out with this index.  1 (an exponential disc) is what SPARC's own star curves ask for, see lwt1b_curves.out; 6 keeps round bulges"""
    T = tables()
    x0 = share(ms, mg)
    RH = 10 ** (0.506 * (mg - L10(1.33)) - 3.293 + rh + rhlean * x0) / 2
    if layout == "lean":          # gas-poor and gas-rich discs laid out as the two halves of Apertif
        w = np.clip(0.5 + x0 / 0.5, 0, 1)[:, None]
        (g1, x1), (g2, x2) = T.gas["poor"], T.gas["rich"]
        xx = (1 - w) * x1 + w * x2
        gv = (1 - w) * np.interp(xx, GX, g1) + w * np.interp(xx, GX, g2)
    else:
        g1, x1 = T.gas[layout]
        xx = np.broadcast_to(x1, (len(ms), len(x1)))
        gv = np.broadcast_to(np.interp(x1, GX, g1), xx.shape)
    r = xx * RH[:, None]
    Re = 10 ** lre
    b = (G * 10 ** ms / Re)[:, None] * T.star_v2(np.clip(n, 0.5, nmax), r / Re[:, None]) + (G * 10 ** mg / RH)[:, None] * gv
    b = np.maximum(b, 1.0)
    if model == "law":
        return law(b, r, a0), r
    lM = np.interp(ms if model == "moster" else tot(ms, mg), *(MOST if model == "moster" else COUNT)) + dm
    return np.sqrt(b + halo_v2(r, lM[:, None], dc)), r


def width(V, sini, own=9.0, side=1.0, weight=None, level=0.5):
    """full width at half the peak of the line of rings with speeds V (discs, radii) holding equal gas (or weight)"""
    K = tables().kernel(own)
    u = np.clip(V * sini[:, None] / 2.0, 0, len(K) - 1.001)
    j = u.astype(int)
    f = u - j
    N, R = V.shape
    w = np.full(V.shape, 1.0 / R) if weight is None else weight
    ix = (np.arange(N)[:, None] * len(K) + j).ravel()
    H = np.bincount(ix, ((1 - f) * w).ravel(), N * len(K)) + np.bincount(ix + 1, (f * w).ravel(), N * len(K))
    P = H.reshape(N, len(K)) @ K
    pk = P.max(1)
    i = np.arange(N)

    def cross(lev):
        above = P >= (lev * pk)[:, None]
        k = P.shape[1] - 1 - np.argmax(above[:, ::-1], 1)
        a, b = P[i, k], P[i, np.minimum(k + 1, P.shape[1] - 1)]
        return 2.0 * (k + np.clip((a - lev * pk) / np.maximum(a - b, 1e-12), 0, 1))
    return 2 * cross(level) if side == 1 else cross(level) + cross(level * side)


def built(t, model="law", a0=None, own=9.0, side=1.0, s=0.0, sm=0.0, g=0.0, sz=0.0, szlean=0.0, **kw):
    """log10 built width; s, sm, g: star scale, its drift with star mass, gas scale; sz: star sizes; all in dex"""
    ms = t["ms"] + s + sm * (t["ms"] - 10.5)
    V, _ = speeds(ms, t["mg"] + g, t["lre"] + sz + szlean * share(t["ms"], t["mg"]), t["n"], model, a0, **kw)
    return L10(width(V, t["sini"], own, side))


# ---------------------------------------------------------------- slope reader
KNOT = np.arange(9.0, 11.51, 0.25)


def hats(mb):
    u = np.clip((mb - KNOT[0]) / 0.25, 0, len(KNOT) - 1.0001)
    j = u.astype(int)
    B = np.zeros((len(mb), len(KNOT)))
    i = np.arange(len(mb))
    B[i, j] = 1 - (u - j)
    B[i, j + 1] = u - j
    return B


def slope(y, x, mb, w0=None, more=False):
    """biweight slope of y on x, with a free level in ordinary mass (straight between knots 0.25 dex apart)"""
    k = np.isfinite(y) & np.isfinite(x) & (mb >= 9) & (mb < 11.5)
    if w0 is not None:
        k &= w0 > 0
    y, x, B = y[k], x[k], hats(mb[k])
    w0 = np.ones(len(y)) if w0 is None else w0[k]
    X = np.concatenate([x[:, None], B], 1)
    I = 1e-6 * np.eye(X.shape[1])
    w = w0.copy()
    p = np.zeros(X.shape[1])
    for it in range(40):
        q = np.linalg.solve((X.T * w) @ X + I, (X.T * w) @ y)
        r = y - X @ q
        sc = 1.4826 * np.median(abs(r)) + 1e-9
        w = w0 / np.maximum(abs(r), 0.3 * sc) if it < 5 else w0 * np.clip(1 - (r / (4.685 * sc)) ** 2, 0, 1) ** 2
        if it > 6 and abs(q[0] - p[0]) < 1e-6:
            break
        p = q
    return (float(q[0]), sc, q) if more else float(q[0])


DS = np.array([-0.45, -0.225, 0.0, 0.225, 0.45])
DG = np.array([-0.25, 0.0, 0.25])


def lagr(g, z): return np.stack([np.prod([(z - g[m]) / (g[j] - g[m]) for m in range(len(g)) if m != j], 0) for j in range(len(g))])


def grid(t, **kw):
    """built widths on a small net of shifted star and gas masses, so that extra errors can be laid on without building again"""
    return np.stack([np.stack([built(dict(t, ms=t["ms"] + a, mg=t["mg"] + b), **kw) for b in DG]) for a in DS])


LAM = (0.0, 0.5, 1.0, 1.5, 2.0)


def undone(t, y0, F, es=0.12, eg=None, reps=8, seed=11, w0=None, curve=False):
    """slope of (log width seen - log width built) on gas share with the bias of mass errors undone:
    lay on more and more extra error, read the slope each time, carry it back to no error"""
    rng = np.random.default_rng(seed)
    N = len(y0)
    eg = t["eg"] if eg is None else eg
    Z = [(rng.normal(size=N), rng.normal(size=N)) for _ in range(reps)]
    Z += [(-a, -b) for a, b in Z]
    o = []
    for lam in LAM:
        v = []
        for a, b in (Z if lam else Z[:1]):
            ds, dg = math.sqrt(lam) * es * a, math.sqrt(lam) * eg * b
            wb = F[2, 1] if lam == 0 else np.einsum("in,jn,ijn->n", lagr(DS, np.clip(ds, -.5, .5)), lagr(DG, np.clip(dg, -.3, .3)), F)
            ms, mg = t["ms"] + ds, t["mg"] + dg
            v.append(slope(y0 - wb, share(ms, mg), tot(ms, mg), w0))
        o.append(float(np.mean(v)))
    r = float(np.polyval(np.polyfit(LAM, o, 2), -1.0))
    return (r, o) if curve else r


# ---------------------------------------------------------------- the record's way (GSH1), written again from its text
def _dens(ms, mg):
    from scipy.ndimage import gaussian_filter
    from scipy.interpolate import RegularGridInterpolator as RG
    h = 0.05
    ex, ey = np.arange(5.5, 13, h), np.arange(6.5, 12.5, h)
    H = gaussian_filter(np.histogram2d(ms, mg, (ex, ey))[0], 3)
    a, b = np.gradient(np.log(H + 1e-3), h)
    c = (ex[1:] - h / 2, ey[1:] - h / 2)
    q = np.stack([ms, mg], 1)
    return [np.clip(RG(c, z, bounds_error=False, fill_value=0)(q), -10, 10) for z in (a, b)]


def huber(y, x, mb, w0=None):
    j = np.floor((mb - 9) / 0.25).astype(int)
    n = np.bincount(j, minlength=12)
    k = n[j] >= 20
    y, x, j, m = y[k], x[k], j[k], mb[k]
    w0 = np.ones(len(y)) if w0 is None else w0[k]
    w = w0.copy()
    p = np.zeros(2)
    for _ in range(25):
        c = np.maximum(np.bincount(j, w), 1e-12)
        q = lambda a: a - (np.bincount(j, w * a) / c)[j]
        A = np.stack([q(x), q(m)], 1)
        yy = q(y)
        new = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy)
        r = yy - A @ new
        sc = 1.4826 * np.median(abs(r))
        w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
        if abs(new - p).max() < 1e-6:
            break
        p = new
    return float(new[0])


def record(t, a0, lean=True, model="law", e=0.12, w0=None):
    """GSH1's slope: width to edge speed with one rule, law at one ring"""
    mb = tot(t["ms"], t["mg"])
    k = (mb >= 9) & (mb < 11.5)
    t = {a: t[a][k] for a in ("ms", "mg", "eg", "lw", "sini")}
    mb = mb[k]
    x = share(t["ms"], t["mg"])
    v = math.log10(150) + RULE["p0"] + RULE["p1"] * L10(10 ** t["lw"] / 2 / t["sini"] / 150) + (RULE["lean"] * x if lean else 0)
    a, b = _dens(t["ms"], t["mg"])
    r = 1.10 * 10 ** (0.506 * (t["mg"] - L10(1.33)) - 3.293) / 2
    mg = 10 ** (t["mg"] + t["eg"] ** 2 * b)
    f = 0
    h, w = np.polynomial.hermite_e.hermegauss(5)
    for z, q in zip(h, w):
        ms = t["ms"] + e * e * a + e * z
        B = 1.12 * G * 10 ** ms / r + 1.28 * G * mg / r
        if model == "law":
            u = L10(law(B, r, a0))
        else:
            u = 0.5 * L10(B + halo_v2(r, np.interp(ms if model == "moster" else L10(10 ** ms + mg), *(MOST if model == "moster" else COUNT))))
        f = f + q / w.sum() * u
    return huber(v - f, x, mb, None if w0 is None else w0[k])


# ---------------------------------------------------------------- the real table
def table():
    """FASHI and the atlas, with GSH1's cuts that do not touch the width (the two that do, signal to noise and width error, stay as columns)"""
    F = np.load(os.path.join(EXT, "gsh1", "fashi.npz"), allow_pickle=True)
    T = {k: F[k] for k in F.files if k != "morph"}
    A = np.load(os.path.join(EXT, "car1", "atlas.npz"))
    j = T["sga"]
    T["n_"] = np.where(np.isfinite(A["n"][j]), A["n"][j], 1.1)
    T["bands"] = A["bands"][j]
    T["z"] = np.load(os.path.join(EXT, "gsh1", "zlight.npy")) + 2 * L10(T["D"])
    k = np.isfinite(T["msS"]) & ~np.isin(T["n"], RULE["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["ebv"] < 0.15) & (T["comp"] == 0) & (T["a50"] > 0) & (T["W"] > 0)
    T = {a: b[k] for a, b in T.items()}
    T["i"] = tilt(T["sba"])
    T["mg"] = T["mhi"] + L10(1.33)
    T["eg"] = np.hypot(np.clip(np.nan_to_num(T["emhi"], nan=0.05), 0, 0.3), 0.05)
    T["lre"] = L10(T["a50"] / 206265 * T["D"] * 1e3 * RE_K)
    T["ln"] = L10(np.clip(T["n_"], 0.5, 6))
    T["w1"] = T["z"] + T["bands"]
    return T


SHAPE = np.array([0.06, 0.13, 0.17, 0.21, 0.27, 0.35, 0.44, 0.53, 0.61, 0.69, 0.77, 0.85, 0.93, 1.0])


def _axis(q, mhi):
    m = np.clip(mhi - 9.8, -1, 0.8)
    u = np.clip(np.interp(q, SHAPE, np.arange(len(SHAPE))), 0, len(SHAPE) - 1.0001)
    j = u.astype(int)
    B = np.zeros((len(q), len(SHAPE)))
    i = np.arange(len(q))
    B[i, j] = 1 - (u - j)
    B[i, j + 1] = u - j
    return B, m


def drift(T, y, law_of=False):
    """how a listed property drifts with the picture's axis ratio at fixed hydrogen mass and distance, against the 45 to 60 degree discs, with its own slope in hydrogen mass.
    Read on discs so bright in hydrogen that the signal cut would pass them at any width, so no width can come in by the back door"""
    B, m = _axis(T["sba"], T["mhi"])
    d, m0 = L10(T["D"]) - 2, T["mhi"] - 9.8
    k = np.isfinite(y) & (T["snr"] * np.sqrt(T["W"]) > 320)
    X = np.concatenate([B, B * m[:, None], np.stack([m0 * m0, m0 ** 3, d, d * d, m0 * d], 1)], 1)
    w = k.astype(float)
    R = np.eye(X.shape[1]) * 1e-3
    yy = np.where(k, y, 0)
    for it in range(30):
        p = np.linalg.solve((X.T * w) @ X + R, (X.T * w) @ yy)
        r = np.where(k, yy - X @ p, 0)
        sc = 1.4826 * np.median(abs(r[k]))
        w = k / np.maximum(abs(r), 0.1 * sc) * sc
    n = len(SHAPE)
    raw = lambda B, m: B @ p[:n] + m * (B @ p[n:2 * n])
    g = raw(B, m)
    mid = k & (T["i"] >= 45) & (T["i"] <= 60)
    a = np.polyfit(m[mid], g[mid], 1)
    if law_of:
        def f(q, mhi):
            b, c = _axis(q, mhi)
            return raw(b, c) - np.polyval(a, c)
        return f
    return g - np.polyval(a, m)


def put(T, ms="msS", level=("ms", "lre", "ln")):
    """star masses, sizes and shapes put on the level of the 45 to 60 degree discs"""
    out = dict(T)
    out["ms"] = np.array(T[ms], float)
    D = {}
    for k in ("ms", "lre", "ln"):
        D[k] = drift(T, out[k]) if k in level else np.zeros(len(out[k]))
        out[k] = out[k] - D[k]
    out["n"] = 10 ** np.clip(out["ln"], L10(0.5), L10(6))
    out["sini"] = np.sin(np.radians(out["i"]))
    out["lw"] = L10(T["W"])
    out["drift"] = D
    return out


GROUP = dict(E=(80, 90.1, None), L=(30, 45, None), O=(45, 80, False), S=(45, 80, True))


def pick(T, g, snr=15, wide=0.4):
    lo, hi, seen = GROUP[g]
    mb = tot(T["ms"], T["mg"])
    k = (T["i"] >= lo) & (T["i"] <= hi) & (T["snr"] >= snr) & (T["eW"] < 0.1 * T["W"]) & np.isfinite(T["ms"]) & (mb > 9 - wide) & (mb < 11.5 + wide)
    if seen is not None:
        k &= T["seen"] == seen
    return {a: b[k] for a, b in T.items() if isinstance(b, np.ndarray) and len(b) == len(k)}


class Out:
    def __init__(s): s.L = []

    def __call__(s, a=""):
        print(a, flush=True)
        s.L.append(str(a))
