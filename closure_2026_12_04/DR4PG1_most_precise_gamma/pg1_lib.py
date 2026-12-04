#!/usr/bin/env python3
"""DR4PG1 library (criteria FROZEN_CRITERIA.md, committed alone first as 1c16127d98).

The most precise gamma estimator on the Gaia DR4 pairs on disk: a jitter-matched kernel likelihood on per-pair Newton
densities built from this lane's mock skies, with a ladder of nuisance rungs L0-L3, and the Cramer-Rao bound per rung.
Record libraries imported read-only: td1_lib (DR4TD1; it imports fa2_lib (DR4FA2), tr1_core (DR4TR1), pz1_scan (DR4PZ1),
sx1_run, cs1_mocks and the registered pipeline with their hash checks).  Nothing here reads a data velocity: the data's
vtilde is read only by `data_x`, which only pg1_data.py calls.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model"))
import td1_lib as D  # noqa: E402  (read-only)
sys.path.pop(0)
L, T, PZ, CM, wbp = D.L, D.T, D.PZ, D.CM, D.wbp
G, MSUN, KAU = L.G, L.MSUN, L.KAU
HDR = ("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. "
       "POST HOC, information only.")
TAGS = ("U", "V")

# ------------------------------------------------------------------ frozen constants (criteria sections 3-7)
SEED0 = 40_000_000_000
FAMS = {"D": 1, "N": 2, "TP6c": 3, "TP6a": 4, "BLc": 5, "BLa": 6, "C": 7}
NSKY = {"D": 2048, "N": 400, "TP6c": 400, "TP6a": 400, "BLc": 200, "BLa": 200, "C": 60}
NPAIRED = 256
TEMPL = {"TP6c": ("TP6", "canonical"), "TP6a": ("TP6", "alt"), "BLc": ("BL", "canonical"), "BLa": ("BL", "alt")}
FOOT = {"TP6c": "canonical", "TP6a": "alt", "BLc": "canonical", "BLa": "alt"}
GREF = {"TP6c": 1.0725, "TP6a": 1.0900, "BLc": 1.1614, "BLa": 1.1917}   # template gamma at its reference point
FLOOR = {"canonical": 1.1614, "alt": 1.1917}
TP6G = {"canonical": 1.0725, "alt": 1.0900}
X0, DX, NG = -7.0, 0.02, 461
HK = 0.12
EPS = 1e-3
J = 16
LN6 = math.log(6.0)
VC_NODES = np.array([0.15, 0.25, 0.4, 0.6, 0.9, 1.35, 2.0])
LNVC = np.log(VC_NODES)
SLICES9 = L.SLICES9
NCELL = 5
FID_F = (0.019, 0.039, 0.128)
FID_VC = 0.57
CHUNK = 64
SEED_J = 40_990_000_001
SEED_K = 40_990_000_002
SEED_B = 40_990_000_003
XGRID = X0 + DX * np.arange(NG)


def sky_seed(t, fam, k):
    return SEED0 + FAMS[fam] * 10_000_000 + TAGS.index(t) * 1_000_000 + k


# ------------------------------------------------------------------ configuration (no velocity)
def setup():
    """samples, sky inputs and the configuration of every pair; the data's vtilde is dropped here."""
    smp = L.load()
    T.model(); CM.a5()
    cfg = {}
    for t in TAGS:
        o, GLs = L.transformed2(smp[t])
        q = L.quantities(smp[t], o)
        c = GLs["c"]
        M = c["M1_msun"] + c["M2_msun"]
        conf = dict(lg=np.asarray(q["lg"]), Mabs=np.asarray(q["Mabs"]), d=np.asarray(q["d"]), s=np.asarray(q["s"]),
                    ruwe=np.asarray(smp[t]["ruwe_max"]),
                    vscale=np.sqrt(G * M * MSUN / (c["sep_kAU"] * KAU)) / 1e3)
        sel = (conf["s"] >= 0.3) & (conf["s"] < 30.0)
        cfg[t] = dict(GLs=GLs, conf=conf, sel=sel, idx=np.flatnonzero(sel), n=GLs["n"])
        for k in ("vt", "vperp", "dE", "dN"):
            o.pop(k, None)
        del o
    allM = np.concatenate([cfg[t]["conf"]["Mabs"][cfg[t]["sel"]] for t in TAGS])
    edges = np.quantile(allM, np.linspace(0, 1, NCELL + 1)); edges[0], edges[-1] = -np.inf, np.inf
    for t in TAGS:
        cf = cfg[t]["conf"]; ix = cfg[t]["idx"]
        cfg[t]["cell"] = np.clip(np.searchsorted(edges, cf["Mabs"][ix], "right") - 1, 0, NCELL - 1)
        d = cf["d"][ix]
        slc = np.full(len(ix), -1)
        for j, (a, b) in enumerate(SLICES9):
            slc[(d >= a) & (d < b)] = j
        assert np.all(slc >= 0)
        cfg[t]["slice"] = slc
    return smp, cfg, edges


def data_x(smp, t, idx):
    """THE DATA'S ln vtilde (selected pairs; NaN where vtilde >= 6).  Called only by pg1_data.py."""
    o, _ = L.transformed2(smp[t])
    vt = np.asarray(o["vt"], float)[idx]
    return np.where(vt < L.VTCAP, np.log(np.maximum(vt, 1e-30)), np.nan)


def make_sky(GLs, t, fam, k, tmpl=None, seed_fam=None):
    """one mock sky's vtilde for every pair of sample t (td1_lib.sky_cx; no data velocity)."""
    seed = sky_seed(t, seed_fam or fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 500 + FAMS[fam]])
    pop = T.pop_of("C") if fam == "C" else None
    if tmpl is None:
        tmpl = TEMPL.get(fam)
    o, st, first, u = D.sky_cx(GLs, base, srng, *PZ.WIN[t], pop=pop, crng=crng, tmpl=tmpl)
    return np.asarray(o["vt"], np.float32), int(u)


def sky_path(t, fam, ch):
    return os.path.join(WORK, "skies", f"{t}_{fam}_{ch:03d}.npy")


def load_skies(t, fam, nsky=None):
    nsky = NSKY.get(fam, NPAIRED) if nsky is None else nsky
    out = [np.load(sky_path(t, fam, ch)) for ch in range((nsky + CHUNK - 1) // CHUNK)]
    return np.concatenate(out)[:nsky]


# ------------------------------------------------------------------ tables
def tab_path(t, name):
    return os.path.join(WORK, "tables", f"{t}_{name}.npy")


def smooth_tables(counts, K, sig_bins):
    """counts (n, NG) -> density, d/dx, d2/dx2 normalised to unit mass below ln 6 (Gaussian kernel)."""
    from scipy.ndimage import gaussian_filter1d
    c = counts.astype(np.float64)
    d0 = gaussian_filter1d(c, sig_bins, axis=1, order=0, mode="constant", truncate=6.0) / (K * DX)
    d1 = gaussian_filter1d(c, sig_bins, axis=1, order=1, mode="constant", truncate=6.0) / (K * DX * DX)
    d2 = gaussian_filter1d(c, sig_bins, axis=1, order=2, mode="constant", truncate=6.0) / (K * DX ** 3)
    below = XGRID < LN6
    m = d0[:, below].sum(1) * DX
    m = np.where(m > 0, m, 1.0)[:, None]
    d0 = np.maximum(d0, 0.0)
    return d0 / m, d1 / m, d2 / m


def fisher_info(d0, d1):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(d0 > 1e-10, d1 ** 2 / d0, 0.0)
    return r.sum(1) * DX


def cum_table(counts, K):
    cz = np.zeros((counts.shape[0], NG + 1), np.float32)
    cz[:, 1:] = np.cumsum(counts, axis=1) / K
    return cz


# ------------------------------------------------------------------ rows
class Row:
    """the pairs of one row (tags), with their tables, groups and template responses."""

    def __init__(self, tags, cfg, l3=False):
        self.tags = tuple(tags)
        parts = {k: [] for k in ("TN", "CZ", "I", "Ih", "cell", "slice", "ruwe", "lg", "s", "E", "vscale")}
        self.b = {k: [] for k in TEMPL}
        self.TC, self.CZC = [], []
        for t in self.tags:
            cf = cfg[t]; ix = cf["idx"]
            parts["TN"].append(np.load(tab_path(t, "TN"), mmap_mode="r"))
            parts["CZ"].append(np.load(tab_path(t, "CZN"), mmap_mode="r"))
            parts["I"].append(np.load(tab_path(t, "I")))
            parts["Ih"].append(np.load(tab_path(t, "Ihalf")))
            parts["cell"].append(cf["cell"]); parts["slice"].append(cf["slice"])
            for k in ("ruwe", "lg", "s", "vscale"):
                parts[k].append(cf["conf"][k][ix])
            parts["E"].append(HK * np.random.default_rng([SEED_J, TAGS.index(t)]).standard_normal((len(ix), J)))
            for k in TEMPL:
                self.b[k].append(np.load(tab_path(t, "b_" + k)))
            if l3:
                self.TC.append(np.load(tab_path(t, "TC"), mmap_mode="r"))
                self.CZC.append(np.load(tab_path(t, "CZC"), mmap_mode="r"))
        self.TN = np.ascontiguousarray(np.concatenate(parts["TN"]))
        self.CZ = np.ascontiguousarray(np.concatenate(parts["CZ"]))
        for k in ("I", "Ih", "cell", "slice", "ruwe", "lg", "s", "E", "vscale"):
            setattr(self, k, np.concatenate(parts[k]))
        self.b = {k: np.concatenate(v) for k, v in self.b.items()}
        if l3:
            self.TC = np.ascontiguousarray(np.concatenate(self.TC, axis=1))     # (7, n, NG, 2)
            self.CZC = np.ascontiguousarray(np.concatenate(self.CZC, axis=1))   # (7, n, NG + 1)
        self.n = len(self.I)
        tq = np.quantile(self.ruwe, [1 / 3, 2 / 3])
        self.terc = np.searchsorted(tq, self.ruwe, "right")
        gq = np.quantile(self.lg, [1 / 3, 2 / 3])
        self.gof_group = (self.s >= 2.0).astype(int) * 3 + np.searchsorted(gq, self.lg, "right")
        self.slices = sorted(set(self.slice.tolist()))
        self.cells = sorted(set(self.cell.tolist()))

    def x_of(self, vt_by_tag, cfg):
        """ln vtilde of the row's pairs from per-sample full vtilde arrays (NaN where vtilde >= 6)."""
        xs = []
        for t in self.tags:
            vt = np.asarray(vt_by_tag[t], float)[cfg[t]["idx"]]
            xs.append(np.where(vt < L.VTCAP, np.log(np.maximum(vt, 1e-30)), np.nan))
        return np.concatenate(xs)


# ------------------------------------------------------------------ interpolation
def _gather(Tab, rows, y):
    """linear interpolation of per-pair tables Tab (n, NG, k) at y (m, J) for pairs rows (m,); zero off the grid."""
    u = (y - X0) / DX
    off = (u < 0) | (u > NG - 1)
    i0 = np.clip(np.floor(u).astype(np.int64), 0, NG - 2)
    w = np.clip(u - i0, 0.0, 1.0)
    r = rows[:, None]
    a = Tab[r, i0].astype(np.float64)
    b = Tab[r, i0 + 1].astype(np.float64)
    out = a * (1 - w)[..., None] + b * w[..., None]
    out[off] = 0.0
    return out


def floor_d(y):
    """uniform-in-vtilde density on [0, 6] in x = ln vtilde, and its derivatives (all equal)."""
    with np.errstate(over="ignore"):
        u = np.where(y < LN6, np.exp(np.minimum(y, LN6)) / 6.0, 0.0)
    return u


def cdf_at(CZ, rows, y):
    """histogram CDF (cumulative table CZ (n, NG + 1) at bin edges) at y, conditioned on x < ln 6."""
    u = (y - (X0 - DX / 2)) / DX
    i0 = np.clip(np.floor(u).astype(np.int64), 0, NG - 1)
    w = np.clip(u - i0, 0.0, 1.0)
    a = CZ[rows, i0].astype(np.float64); b = CZ[rows, i0 + 1].astype(np.float64)
    c = a * (1 - w) + b * w
    c = np.where(u < 0, 0.0, np.where(u > NG, CZ[rows, NG], c))
    k6 = int(np.clip(np.floor((LN6 - (X0 - DX / 2)) / DX), 0, NG - 1))
    w6 = (LN6 - (X0 - DX / 2)) / DX - k6
    top = CZ[rows, k6] * (1 - w6) + CZ[rows, k6 + 1] * w6
    return np.clip(c / np.maximum(top, 1e-12), 0.0, 1.0)


# ------------------------------------------------------------------ design
def design(row, rung, tmpl, A):
    """columns: A, ln lambda per cell (L >= 1), slice terms except the first slice (L >= 2).
    returns X (m, P) at A, the A column's derivative (for d2 mu / dA2) and names."""
    b = row.b[tmpl]
    den = 1.0 + A * (b - 1.0)
    cols = [(b - 1.0) / den]
    names = ["A"]
    if rung >= 1:
        for c in row.cells:
            cols.append((row.cell == c).astype(float)); names.append(f"cell{c}")
    if rung >= 2:
        for s in row.slices[1:]:
            cols.append((row.slice == s).astype(float)); names.append(f"slice{s}")
    X = np.stack(cols, 1)
    dA = -((b - 1.0) / den) ** 2
    return X, dA, names


def mu_of(row, rung, tmpl, th):
    b = row.b[tmpl]
    A = th[0]
    mu = np.log(np.maximum(1.0 + A * (b - 1.0), 1e-6))
    k = 1
    if rung >= 1:
        lam = dict(zip(row.cells, th[k:k + len(row.cells)])); k += len(row.cells)
        mu = mu + np.array([lam[c] for c in row.cells])[np.searchsorted(row.cells, row.cell)]
    if rung >= 2:
        sl = dict(zip(row.slices[1:], th[k:k + len(row.slices) - 1])); k += len(row.slices) - 1
        mu = mu + np.array([0.0] + [sl[s] for s in row.slices[1:]])[np.searchsorted(row.slices, row.slice)]
    return mu


# ------------------------------------------------------------------ the L0-L2 fit
def _parts012(row, rows, x, mu):
    y = x[:, None] + row.E[rows] - mu[:, None]
    tv = _gather(row.TN, rows, y)
    fl = floor_d(y)
    p = (1 - EPS) * tv[..., 0] + EPS * fl
    p1 = (1 - EPS) * tv[..., 1] + EPS * fl
    p2 = (1 - EPS) * tv[..., 2] + EPS * fl
    p = np.maximum(p, 1e-300)
    lp = np.log(p).mean(1)
    l1 = (-p1 / p).mean(1)                       # d ln p / d mu
    l2 = (p2 / p - (p1 / p) ** 2).mean(1)        # d2 ln p / d mu2
    return lp, l1, l2


def fit(row, x, tmpl, rung, maxit=40):
    """jitter-matched kernel likelihood at rung 0, 1 or 2 (rung 3: fit_l3)."""
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok)
    xx = x[ok]
    X, _, names = design(row, rung, tmpl, 0.0)
    th = np.zeros(X.shape[1])
    sub = _Sub(row, rows)

    def evaluate(th):
        mu = mu_of(sub, rung, tmpl, th)
        return _parts012(row, rows, xx, mu)

    lp, l1, l2 = evaluate(th)
    O = lp.sum()
    conv = False
    for it in range(maxit):
        Xs, dA, _ = design(sub, rung, tmpl, th[0])
        g = Xs.T @ l1
        H = Xs.T @ (Xs * l2[:, None])
        H[0, 0] += np.sum(l1 * dA)
        try:
            step = -np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            step = g * 1e-3
        if np.any(np.linalg.eigvalsh(H) >= 0):
            step = -np.linalg.solve(H - (np.max(np.linalg.eigvalsh(H)) + 1.0) * np.eye(len(g)), g)
        lam = 1.0
        while True:
            thn = th + lam * step
            lpn, l1n, l2n = evaluate(thn)
            On = lpn.sum()
            if On >= O - 1e-9 or lam < 1e-4:
                break
            lam *= 0.5
        th, lp, l1, l2, Oold, O = thn, lpn, l1n, l2n, O, On
        if np.max(np.abs(lam * step)) < 1e-7:
            conv = True
            break
    Xs, dA, names = design(sub, rung, tmpl, th[0])
    H = Xs.T @ (Xs * l2[:, None]); H[0, 0] += np.sum(l1 * dA)
    Sc = Xs * l1[:, None]
    S = Sc.T @ Sc
    Hi = np.linalg.inv(H)
    cov = Hi @ S @ Hi
    mu = mu_of(sub, rung, tmpl, th)
    return dict(A=float(th[0]), sA=float(math.sqrt(max(cov[0, 0], 0.0))), th=th, cov=cov, names=names, O=float(O),
                conv=conv, rows=rows, mu=mu, n=len(rows), rung=rung, tmpl=tmpl, F=None)


class _Sub:
    """a view of a row restricted to some pairs (for design / mu)."""

    def __init__(self, row, rows):
        self.b = {k: v[rows] for k, v in row.b.items()}
        self.cell, self.slice = row.cell[rows], row.slice[rows]
        self.cells, self.slices = row.cells, row.slices
        self.terc = row.terc[rows]


# ------------------------------------------------------------------ L3 (companions per RUWE tercile, one kick v_c)
def _vc_w(lnv):
    lnv = float(np.clip(lnv, LNVC[0], LNVC[-1]))
    k = int(np.clip(np.searchsorted(LNVC, lnv, "right") - 1, 0, len(LNVC) - 2))
    return k, (lnv - LNVC[k]) / (LNVC[k + 1] - LNVC[k])


def _parts3(row, rows, x, mu, F, lnv, need2=True):
    y = x[:, None] + row.E[rows] - mu[:, None]
    tv = _gather(row.TN, rows, y)
    k, w = _vc_w(lnv)
    ca = _gather(row.TC[k], rows, y); cb = _gather(row.TC[k + 1], rows, y)
    C = (1 - w) * ca[..., 0] + w * cb[..., 0]
    C1 = (1 - w) * ca[..., 1] + w * cb[..., 1]
    fl = floor_d(y)
    Fm = F[:, None]
    N, N1, N2 = tv[..., 0], tv[..., 1], tv[..., 2]
    p = np.maximum((1 - EPS - Fm) * N + Fm * C + EPS * fl, 1e-300)
    p1 = (1 - EPS - Fm) * N1 + Fm * C1 + EPS * fl
    lp = np.log(p).mean(1)
    l1 = (-p1 / p).mean(1)
    Dd = C - N
    lf = (Dd / p).mean(1)
    if not need2:
        return lp, l1, lf, None, None, None
    # C'' by a central difference of C' on the grid
    cap = _gather(row.TC[k], rows, y + DX); cam = _gather(row.TC[k], rows, y - DX)
    cbp = _gather(row.TC[k + 1], rows, y + DX); cbm = _gather(row.TC[k + 1], rows, y - DX)
    C2 = ((1 - w) * (cap[..., 1] - cam[..., 1]) + w * (cbp[..., 1] - cbm[..., 1])) / (2 * DX)
    p2 = (1 - EPS - Fm) * N2 + Fm * C2 + EPS * fl
    l2 = (p2 / p - (p1 / p) ** 2).mean(1)
    lff = (-(Dd / p) ** 2).mean(1)
    D1 = C1 - N1
    lfm = (-D1 / p + Dd * p1 / p ** 2).mean(1)
    return lp, l1, lf, l2, lff, lfm


def _fit_l3_at(row, rows, xx, tmpl, lnv, th0, maxit=40):
    sub = _Sub(row, rows)
    nt = 3
    P0 = len(th0) - nt

    def unpack(th):
        return th[:P0], np.clip(th[P0:], 1e-4, 0.8)

    def ev(th, need2=True):
        tm, f = unpack(th)
        mu = mu_of(sub, 2, tmpl, tm)
        return _parts3(row, rows, xx, mu, f[sub.terc], lnv, need2)

    th = th0.copy()
    lp, l1, lf, l2, lff, lfm = ev(th)
    O = lp.sum()
    for it in range(maxit):
        tm, f = unpack(th)
        Xs, dA, _ = design(sub, 2, tmpl, tm[0])
        T3 = np.stack([(sub.terc == t).astype(float) for t in range(nt)], 1)
        g = np.concatenate([Xs.T @ l1, T3.T @ lf])
        H = np.zeros((P0 + nt, P0 + nt))
        H[:P0, :P0] = Xs.T @ (Xs * l2[:, None]); H[0, 0] += np.sum(l1 * dA)
        H[P0:, P0:] = np.diag(T3.T @ lff)
        H[:P0, P0:] = Xs.T @ (T3 * lfm[:, None]); H[P0:, :P0] = H[:P0, P0:].T
        ev_ = np.linalg.eigvalsh(H)
        Hs = H if np.all(ev_ < 0) else H - (ev_.max() + 1.0) * np.eye(len(g))
        step = -np.linalg.solve(Hs, g)
        lam = 1.0
        while True:
            thn = th + lam * step
            thn[P0:] = np.clip(thn[P0:], 1e-4, 0.8)
            r = ev(thn)
            if r[0].sum() >= O - 1e-9 or lam < 1e-4:
                break
            lam *= 0.5
        dth = thn - th
        On = r[0].sum()
        gain = On - O
        th = thn; lp, l1, lf, l2, lff, lfm = r; O = On
        if np.max(np.abs(dth)) < 1e-6 or (it >= 2 and abs(gain) < 1e-4):
            break
    return th, O, (lp, l1, lf, l2, lff, lfm), sub


def fit_l3(row, x, tmpl, maxit=40):
    """L2 parameters plus f per RUWE tercile (Newton) and ln v_c profiled by golden section on [ln 0.15, ln 2.0]."""
    ok = np.isfinite(x)
    rows = np.flatnonzero(ok); xx = x[ok]
    X, _, names = design(row, 2, tmpl, 0.0)
    th0 = np.concatenate([np.zeros(X.shape[1]), np.array(FID_F)])
    cache = {}

    def prof(lnv):
        key = round(float(lnv), 6)
        if key not in cache:
            start = th0 if not cache else min(cache.values(), key=lambda r: -r[1])[0]
            th, O, parts, sub = _fit_l3_at(row, rows, xx, tmpl, lnv, start, maxit)
            cache[key] = (th, O)
        return cache[key][1]

    a, b = LNVC[0], LNVC[-1]
    gr = (math.sqrt(5) - 1) / 2
    c = b - gr * (b - a); d = a + gr * (b - a)
    fc, fd = prof(c), prof(d)
    for _ in range(10):
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a); fc = prof(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a); fd = prof(d)
    for e in (LNVC[0], LNVC[-1]):
        prof(e)
    lnv = max(cache, key=lambda k: cache[k][1])
    th = cache[lnv][0]
    th, O, parts, sub = _fit_l3_at(row, rows, xx, tmpl, lnv, th, maxit)
    cov, Pn = _l3_cov(row, rows, xx, tmpl, th, lnv, sub)
    P0 = len(th) - 3
    mu = mu_of(sub, 2, tmpl, th[:P0])
    return dict(A=float(th[0]), sA=float(math.sqrt(max(cov[0, 0], 0.0))), th=th, cov=cov,
                names=names + ["f0", "f1", "f2", "lnvc"], O=float(O), conv=True, rows=rows, mu=mu, n=len(rows), rung=3,
                tmpl=tmpl, F=np.clip(th[P0:], 1e-4, 0.8), lnvc=float(lnv), vc=float(math.exp(lnv)),
                vc_edge=bool(abs(lnv - LNVC[0]) < 1e-3 or abs(lnv - LNVC[-1]) < 1e-3))


def _l3_scores(row, rows, xx, tmpl, th, lnv, sub):
    P0 = len(th) - 3
    tm, f = th[:P0], np.clip(th[P0:], 1e-4, 0.8)
    mu = mu_of(sub, 2, tmpl, tm)
    lp, l1, lf, l2, lff, lfm = _parts3(row, rows, xx, mu, f[sub.terc], lnv)
    Xs, dA, _ = design(sub, 2, tmpl, tm[0])
    T3 = np.stack([(sub.terc == t).astype(float) for t in range(3)], 1)
    Sc = np.concatenate([Xs * l1[:, None], T3 * lf[:, None]], 1)
    H = np.zeros((P0 + 3, P0 + 3))
    H[:P0, :P0] = Xs.T @ (Xs * l2[:, None]); H[0, 0] += np.sum(l1 * dA)
    H[P0:, P0:] = np.diag(T3.T @ lff)
    H[:P0, P0:] = Xs.T @ (T3 * lfm[:, None]); H[P0:, :P0] = H[:P0, P0:].T
    return lp, Sc, H


def _l3_cov(row, rows, xx, tmpl, th, lnv, sub, dl=0.05):
    lp0, S0, H0 = _l3_scores(row, rows, xx, tmpl, th, lnv, sub)
    lpp, Sp, _ = _l3_scores(row, rows, xx, tmpl, th, lnv + dl, sub)
    lpm, Sm, _ = _l3_scores(row, rows, xx, tmpl, th, lnv - dl, sub)
    sv = (lpp - lpm) / (2 * dl)
    P = H0.shape[0]
    H = np.zeros((P + 1, P + 1)); H[:P, :P] = H0
    hv = (Sp.sum(0) - Sm.sum(0)) / (2 * dl)
    H[:P, P] = H[P, :P] = hv
    H[P, P] = (lpp.sum() - 2 * lp0.sum() + lpm.sum()) / dl ** 2
    Sc = np.concatenate([S0, sv[:, None]], 1)
    S = Sc.T @ Sc
    try:
        Hi = np.linalg.inv(H)
        cov = Hi @ S @ Hi
        if not np.isfinite(cov[0, 0]) or cov[0, 0] <= 0:
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        Hi = np.linalg.inv(H0); cov = Hi @ (S0.T @ S0) @ Hi
    return cov, P + 1


# ------------------------------------------------------------------ the bound
def bound012(row, tmpl, rung, half=False):
    X, _, _ = design(row, rung, tmpl, 0.0)
    I = row.Ih if half else row.I
    F = X.T @ (X * I[:, None])
    return float(math.sqrt(np.linalg.inv(F)[0, 0]))


def bound3(row, tmpl, ndraw=64, seed=SEED_B):
    """expected Fisher matrix of the L3 model at A = 0 and the record's fiducial companions (DR4JM1), by draws."""
    rng = np.random.default_rng([seed, crc(row.tags), crc(tmpl)])
    f = np.array(FID_F)[row.terc]
    lnv = math.log(FID_VC)
    k, w = _vc_w(lnv)
    n = row.n
    # draws from the mixture via the smoothed tables' cumulative sums
    comp = rng.random((n, ndraw))
    isC = comp < f[:, None]
    isF = (comp >= f[:, None]) & (comp < f[:, None] + EPS)
    y = np.empty((n, ndraw))
    below = XGRID < LN6
    for i0 in range(0, n, 2000):
        sl = slice(i0, min(n, i0 + 2000))
        dN = np.asarray(row.TN[sl, :, 0], float)
        dC = (1 - w) * np.asarray(row.TC[k][sl, :, 0], float) + w * np.asarray(row.TC[k + 1][sl, :, 0], float)
        for src, msk in ((dN, ~isC[sl]), (dC, isC[sl])):
            cdf = np.cumsum(src * below, 1); cdf /= np.maximum(cdf[:, -1:], 1e-300)
            u = rng.random((cdf.shape[0], ndraw))
            idx = (cdf[:, :, None] < u[:, None, :]).sum(1)
            yy = XGRID[np.clip(idx, 0, NG - 1)] + (rng.random(idx.shape) - 0.5) * DX
            y[sl] = np.where(msk, yy, y[sl])
    yf = np.log(6.0 * rng.random((n, ndraw)))
    y = np.where(isF, yf, y)
    X, _, names = design(row, 2, tmpl, 0.0)
    P0 = X.shape[1]
    rows = np.arange(n)
    Fi = np.zeros((P0 + 4, P0 + 4))
    E0 = row.E
    row.E = np.zeros((n, 1))
    sub = _Sub(row, rows)
    T3 = np.stack([(row.terc == t).astype(float) for t in range(3)], 1)
    for j in range(ndraw):
        yy = y[:, j]
        lp0, l1, lf, *_ = _parts3(row, rows, yy, np.zeros(n), f, lnv, need2=False)
        lpp = _parts3(row, rows, yy, np.zeros(n), f, lnv + 0.05, need2=False)[0]
        lpm = _parts3(row, rows, yy, np.zeros(n), f, lnv - 0.05, need2=False)[0]
        Sc = np.concatenate([X * l1[:, None], T3 * lf[:, None], ((lpp - lpm) / 0.1)[:, None]], 1)
        Fi += Sc.T @ Sc
    row.E = E0
    Fi /= ndraw
    return float(math.sqrt(np.linalg.inv(Fi)[0, 0]))


def crc(x):
    import zlib
    return zlib.crc32(str(x).encode())


# ------------------------------------------------------------------ goodness of fit
def gof(row, x, res, lnv=None):
    """PIT in 10 bins x 6 groups (pool x g_N tercile); chi2 with 54 dof."""
    from scipy.stats import chi2
    rows = res["rows"]
    y = x[rows] - res["mu"]
    cN = cdf_at(row.CZ, rows, y)
    fl = np.clip(np.exp(np.minimum(y, LN6)) / 6.0, 0, 1)
    if res["rung"] == 3:
        k, w = _vc_w(res["lnvc"])
        cC = (1 - w) * cdf_at(row.CZC[k], rows, y) + w * cdf_at(row.CZC[k + 1], rows, y)
        F = res["F"][row.terc[rows]]
        u = (1 - EPS - F) * cN + F * cC + EPS * fl
    else:
        u = (1 - EPS) * cN + EPS * fl
    grp = row.gof_group[rows]
    ub = np.clip((u * 10).astype(int), 0, 9)
    c2 = 0.0
    hist = np.zeros((6, 10), int)
    for g_ in range(6):
        h = np.bincount(ub[grp == g_], minlength=10)
        hist[g_] = h
        e = h.sum() / 10.0
        if e > 0:
            c2 += float(((h - e) ** 2 / e).sum())
    return dict(chi2=c2, dof=54, p=float(chi2.sf(c2, 54)), hist=hist)


def jdump(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    raise TypeError(type(o))
