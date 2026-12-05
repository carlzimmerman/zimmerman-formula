#!/usr/bin/env python3
"""DR4TS2 library (criteria FROZEN_CRITERIA.md, committed alone first as b49e8c18df).

Forward model: td1_lib.sky_cx (DR4TD1, read-only import) with this lane's seeds. New templates (K10, the position-dependent
external field TPX / BLX) enter through a hook installed on td1_lib.template_factor at run time; the registered TP6 / BL and
the no-template case fall through to the original function unchanged (check K1). The source files of other lanes are never
written.
Statistics: the matched split T (S1, S3, S5), the edge E and shape K (S2), the angle statistic A4 (S4), as section 4 fixes them.
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, shutil, signal, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
PARTS = os.path.join(WORK, "parts")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model"))
import td1_lib as D  # noqa: E402  (read-only)
sys.path.pop(0)
L, T, PZ, CM, wbp = D.L, D.T, D.PZ, D.CM, D.wbp
G, MSUN, KAU, VTCAP = D.G, D.MSUN, D.KAU, D.VTCAP
TAGS = ("U", "V")
HDR = ("POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings. kappa = 1/2 and 5.41 "
       "FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
SEED = {"U": 20261205100, "V": 20261205300}
GSUN = wbp.GEXT_PHYS          # 1.778e-10 m/s^2 (1.9 x 9.36e-11)
GSUN_ALT = 2.078e-10
R0_PC, ZSUN_PC, PC = 8122.0, 20.8, 3.0857e16
KG_SIG0, KG_D, KG_F = 48.0, 180.0, 0.01
FOOTS = ("canonical", "alt")

# family -> (index, population name or None, template or None, skies per sample)
FAMS = {
    "REF": (0, None, None, 32), "N": (1, None, None, 24), "C": (2, "C", None, 24), "HI": (3, "HI", None, 12),
    "LO": (4, "LO", None, 12), "K10": (5, None, ("K", 1.10), 12),
    "TP6c": (6, None, ("TP6", "canonical"), 12), "TP6a": (7, None, ("TP6", "alt"), 12),
    "BLc": (8, None, ("BL", "canonical"), 12), "BLa": (9, None, ("BL", "alt"), 12),
    "TPxc": (10, None, ("TPX", "canonical", GSUN), 12), "TPxa": (11, None, ("TPX", "alt", GSUN), 12),
    "BLxc": (12, None, ("BLX", "canonical", GSUN), 12), "BLxa": (13, None, ("BLX", "alt", GSUN), 12),
    "TPyc": (14, None, ("TPX", "canonical", GSUN_ALT), 8), "TPya": (15, None, ("TPX", "alt", GSUN_ALT), 8),
    "BLyc": (16, None, ("BLX", "canonical", GSUN_ALT), 8), "BLya": (17, None, ("BLX", "alt", GSUN_ALT), 8),
}
ORDER = ["REF", "N", "C", "K10", "TP6c", "TP6a", "BLc", "BLa", "TPxc", "TPxa", "BLxc", "BLxa", "HI", "LO",
         "TPyc", "TPya", "BLyc", "BLya"]


# ------------------------------------------------------------------ machine guards
def free_gb():
    st = os.statvfs(HERE)
    return st.f_bavail * st.f_frsize / 1e9


def mem_free_pct():
    try:
        out = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=60).stdout.strip().splitlines()[-1]
        return int(out.split(":")[-1].strip().rstrip("%"))
    except Exception:
        return 100


def guard(stage, wait_mem=True):
    g = free_gb()
    if g < 154.0:
        raise SystemExit(f"[{stage}] free disk {g:.1f} GB < 154 GB: paused; tell the coordinator")
    if wait_mem:
        while mem_free_pct() < 30:
            print(f"[{stage}] memory free below 30 %; waiting", flush=True)
            time.sleep(120)
    wk = sum(os.path.getsize(os.path.join(dp, f)) for dp, _, fs in os.walk(WORK) for f in fs) / 1e9 if os.path.isdir(WORK) else 0
    if wk > 2.0:
        raise SystemExit(f"[{stage}] work/ holds {wk:.2f} GB > 2 GB")
    return g


def on_sigterm(*_):
    raise SystemExit("SIGTERM: exiting cleanly (finished parts are kept; a rerun resumes)")


# ------------------------------------------------------------------ positions and the external field
def gal_RZ(l_deg, b_deg, d_pc):
    lr, br = np.radians(l_deg), np.radians(b_deg)
    x = R0_PC - d_pc * np.cos(br) * np.cos(lr)
    y = d_pc * np.cos(br) * np.sin(lr)
    return np.hypot(x, y), d_pc * np.sin(br) + ZSUN_PC


def kz(z_pc):
    z = np.abs(z_pc)
    s = KG_SIG0 * z / np.sqrt(z * z + KG_D ** 2) + 2 * KG_F * z      # Msun / pc^2
    return 2 * math.pi * G * s * MSUN / PC ** 2


def gext_at(l_deg, b_deg, d_pc, gsun):
    R, Z = gal_RZ(l_deg, b_deg, d_pc)
    v = (R0_PC / R) ** 2 + (kz(Z) ** 2 - kz(ZSUN_PC) ** 2) / gsun ** 2
    return gsun * np.sqrt(np.maximum(v, 0.0))


NODES = GSUN * np.round(0.86 + 0.02 * np.arange(28), 10)      # 0.86 ... 1.40 x g_sun; node 7 is exactly g_sun
_SOLV, _YE = {}, {}


def _solvers(foot):
    if foot not in _SOLV:
        ns = CM.a5()
        a0 = ns["A0"][foot]
        _SOLV[foot] = [ns["Solver"](ns["eta_newton"](float(g), a0, ns["nu_exp"]), ns["nu_exp"]) for g in NODES]
    return _SOLV[foot]


def _ye(foot):
    if foot not in _YE:
        a0 = L.A0[foot]
        _YE[foot] = np.array([wbp.y_newt_from_obs(float(g) / a0) for g in NODES])
    return _YE[foot]


def _bracket(g):
    i = np.clip(np.searchsorted(NODES, g, "right") - 1, 0, len(NODES) - 2)
    a = (g - NODES[i]) / (NODES[i + 1] - NODES[i])
    return i, a


def bl_force_boost(foot, r3, Mt_kg, g):
    """ARA5's mu-averaged Arm A force boost at external field g (linear in g between solver nodes)."""
    ns = CM.a5()
    x = r3 / np.sqrt(ns["G4"] * Mt_kg / ns["A0"][foot])
    sv = _solvers(foot)
    i, a = _bracket(g)
    B = np.empty(len(x))
    for j in np.unique(i):
        m = i == j
        b0 = sv[j].gamma_avg(x[m])
        b1 = sv[j + 1].gamma_avg(x[m])
        B[m] = b0 + a[m] * (b1 - b0)
    return B


def tp6_ye(foot, g):
    i, a = _bracket(g)
    y = _ye(foot)
    return y[i] + a * (y[i + 1] - y[i])


ORIG_TF = D.template_factor


def template_hook(tmpl, c, pool, oi):
    if tmpl is None or tmpl[0] in ("TP6", "BL"):
        return ORIG_TF(tmpl, c, pool, oi)
    if tmpl[0] == "K":
        return np.full(len(c["sep_kAU"]), float(tmpl[1]))
    name, foot, gsun = tmpl
    r3 = CM.r3d_of(c, pool, oi)
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    g = gext_at(c["l_gal"], c["b_gal"], c["d_pc"], gsun)
    if name == "TPX":
        a0 = L.A0[foot]
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, L.TP6_GINF[foot], tp6_ye(foot, g))
    if name == "BLX":
        return np.sqrt(np.maximum(bl_force_boost(foot, r3, Mt, g), 0.0))
    raise ValueError(tmpl)


def install_hook():
    D.template_factor = template_hook


# ------------------------------------------------------------------ samples and skies
def load_samples():
    """fa2_lib samples at a = 1, b = 0; returns GL (sky inputs) and Q (non-velocity per-pair quantities) by sample.
    The loader computes the data's vtilde inside transformed2; it is dropped here unread (the data stage reads it)."""
    smp = L.load()
    GL, Q = {}, {}
    for t in TAGS:
        o, GL[t] = L.transformed2(smp[t])
        qq = L.quantities(smp[t], o)
        c = smp[t]["c"]
        R, Z = gal_RZ(c["l_gal"], c["b_gal"], o["dist"])
        s0 = c["sep_kAU"]
        Q[t] = dict(lg=qq["lg"], q=np.minimum(o["M1"], o["M2"]) / np.maximum(o["M1"], o["M2"]), absZ=np.abs(Z), R=R,
                    wide=(s0 >= 2.0) & (s0 < 30.0), close=(s0 >= 0.3) & (s0 < 2.0), pa=np.asarray(c["pa_deg"], float),
                    n=len(s0), l=np.asarray(c["l_gal"], float), b=np.asarray(c["b_gal"], float), d=o["dist"])
        for k in ("vt", "vperp", "dE", "dN"):
            o.pop(k, None)
        del o
    return smp, GL, Q


def sky_seed(t, fam, k):
    return SEED[t] + 1000 * FAMS[fam][0] + k


def make_sky(GLs, t, fam, k):
    seed = sky_seed(t, fam, k)
    base = PZ.base_draws(GLs, seed)
    srng = np.random.default_rng([seed, 77, 0])
    idx, popn, tmpl, _ = FAMS[fam]
    crng = np.random.default_rng([seed, 500 + idx])
    pop = None if popn is None else T.pop_of(popn)
    o, st, first, u = D.sky_cx(GLs, base, srng, *PZ.WIN[t], pop=pop, crng=crng, sw={}, tmpl=tmpl)
    return o, u


def load_family(t, fam):
    Z = np.load(os.path.join(WORK, f"sky_{t}_{fam}.npz"))
    return Z["VT"].astype(float), Z["DE"].astype(float), Z["DN"].astype(float)


def cos_psi(dE, dN, pa_deg):
    p = np.radians(pa_deg)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (dE * np.sin(p) + dN * np.cos(p)) / np.hypot(dE, dN)


# ------------------------------------------------------------------ cells and labels (non-velocity)
def qedges(x, nb):
    e = np.quantile(x, np.linspace(0, 1, nb + 1))
    e[0], e[-1] = -np.inf, np.inf
    return e


def cells_of(Qt, pool):
    m = Qt[pool]
    e = qedges(Qt["lg"][m], 5)
    c = np.clip(np.searchsorted(e, Qt["lg"], "right") - 1, 0, 4)
    return np.where(m, c, -1)


def labels(Qt, test, pool="wide"):
    """0 = group A, 1 = group B, -1 = neither / outside the pool."""
    m = Qt[pool]
    lab = np.full(Qt["n"], -1)
    if test == "S1":
        e = np.quantile(Qt["q"][m], [1 / 3, 2 / 3])
        lab[m & (Qt["q"] < e[0])] = 0
        lab[m & (Qt["q"] >= e[1])] = 1
    elif test == "S1mid":
        e = np.quantile(Qt["q"][m], [1 / 3, 2 / 3])
        lab[m & (Qt["q"] < e[0])] = 0
        lab[m & (Qt["q"] >= e[0]) & (Qt["q"] < e[1])] = 1
    elif test == "S3":
        med = np.median(Qt["absZ"][m])
        lab[m & (Qt["absZ"] < med)] = 0
        lab[m & (Qt["absZ"] >= med)] = 1
    elif test == "S5":
        med = np.median(Qt["R"][m])
        lab[m & (Qt["R"] >= med)] = 0      # A = outer
        lab[m & (Qt["R"] < med)] = 1       # B = inner: T5 = Delta(inner) - Delta(outer)
    else:
        raise ValueError(test)
    return lab


class Split:
    """the matched split T of section 2 for fixed cells / labels, with the REF medians per (group, cell) precomputed."""

    def __init__(self, cell, lab, VTREF, minn=20):
        self.cell, self.lab = cell, lab
        self.idx = {}
        n_ab = np.zeros(5)
        ok = np.ones(5, bool)
        for c in range(5):
            for g in (0, 1):
                self.idx[(g, c)] = np.flatnonzero((cell == c) & (lab == g))
                if len(self.idx[(g, c)]) < minn:
                    ok[c] = False
            n_ab[c] = len(self.idx[(0, c)]) + len(self.idx[(1, c)])
        w = np.where(ok, n_ab, 0.0)
        self.w = w / w.sum()
        self.ok = ok
        self.set_ref(VTREF)

    def set_ref(self, VTREF):
        self.ref = {}
        for key, ix in self.idx.items():
            Y = VTREF[:, ix].ravel()
            Y = Y[Y < VTCAP]
            self.ref[key] = np.median(Y) if len(Y) else np.nan

    def value(self, vt, take=None):
        """T for one realisation; take: optional bootstrap index map per (g, c) -> indices into idx[(g, c)]."""
        T_ = 0.0
        for c in range(5):
            if not self.ok[c]:
                continue
            dd = []
            for g in (0, 1):
                ix = self.idx[(g, c)] if take is None else self.idx[(g, c)][take[(g, c)]]
                x = vt[ix]
                x = x[x < VTCAP]
                dd.append(np.median(x) / self.ref[(g, c)] - 1)
            T_ += self.w[c] * (dd[1] - dd[0])
        return float(T_)

    def group_excess(self, vt, g):
        """matched excess of one group alone (information)."""
        v = 0.0
        for c in range(5):
            if not self.ok[c]:
                continue
            x = vt[self.idx[(g, c)]]
            x = x[x < VTCAP]
            v += self.w[c] * (np.median(x) / self.ref[(g, c)] - 1)
        return float(v)


# ------------------------------------------------------------------ S2 edge
EGRID = np.arange(0.0, 4.0 + 1e-9, 0.005)
_KS = 0.06 / 0.005
_KER = np.exp(-0.5 * (np.arange(-60, 61) / _KS) ** 2)


def hist_of(v):
    v = v[(v < VTCAP) & (v >= 0)]
    h, _ = np.histogram(v, bins=EGRID)
    return h.astype(float)


def edge_of_hist(h):
    dens = np.convolve(h, _KER, mode="same")
    xc = 0.5 * (EGRID[1:] + EGRID[:-1])
    win = (xc >= 0.1) & (xc <= 3.0)
    j0 = np.flatnonzero(win)[np.argmax(dens[win])]
    pk = dens[j0]
    thr = 0.25 * pk
    below = np.flatnonzero(dens[j0:] < thr)
    if len(below) == 0:
        return np.nan
    j = j0 + below[0]
    return float(xc[j - 1] + (dens[j - 1] - thr) / (dens[j - 1] - dens[j]) * (xc[j] - xc[j - 1]))


class Edge:
    def __init__(self, mask, VTREF):
        self.ix = np.flatnonzero(mask)
        self.set_ref(VTREF)

    def set_ref(self, VTREF):
        Y = VTREF[:, self.ix]
        h = np.zeros(len(EGRID) - 1)
        for k in range(Y.shape[0]):
            h += hist_of(Y[k])
        self.ve_ref = edge_of_hist(h)
        Yf = Y.ravel()
        self.med_ref = float(np.median(Yf[Yf < VTCAP]))

    def value(self, vt, take=None):
        x = vt[self.ix] if take is None else vt[self.ix[take]]
        ve = edge_of_hist(hist_of(x))
        med = float(np.median(x[x < VTCAP]))
        E = math.sqrt(2) * ve / self.ve_ref
        K = (ve / self.ve_ref) / (med / self.med_ref) - 1
        return E, K, med / self.med_ref - 1


# ------------------------------------------------------------------ S4 angle
BAND_SCALED = (1.3, 3.0)
BAND_FIXED = (1.0, 2.5)
BAND_LOW = (0.0, 0.7)


def a_value(vt, cp, ix, band, scaled=True):
    x, a = vt[ix], np.abs(cp[ix])
    ok = (x < VTCAP) & np.isfinite(a)
    x, a = x[ok], a[ok]
    m = np.median(x) if scaled else 1.0
    s = (x / m >= band[0]) & (x / m < band[1])
    return float(np.mean(a[s])) if s.any() else np.nan, int(s.sum())


class Angle:
    def __init__(self, mask, VTREF, CPREF):
        self.ix = np.flatnonzero(mask)
        self.set_ref(VTREF, CPREF)

    def set_ref(self, VTREF, CPREF):
        self.ref = {}
        for nm, band, sc in (("A4", BAND_SCALED, True), ("fixed", BAND_FIXED, False), ("low", BAND_LOW, True)):
            self.ref[nm] = float(np.mean([a_value(VTREF[k], CPREF[k], self.ix, band, sc)[0] for k in range(VTREF.shape[0])]))

    def value(self, vt, cp, take=None):
        ix = self.ix if take is None else self.ix[take]
        out = {}
        for nm, band, sc in (("A4", BAND_SCALED, True), ("fixed", BAND_FIXED, False), ("low", BAND_LOW, True)):
            a, n = a_value(vt, cp, ix, band, sc)
            out[nm] = a - self.ref[nm]
            out["n_" + nm] = n
        return out


# ------------------------------------------------------------------ all statistics of one realisation
GRADED = ("T1", "E", "K", "T3", "A4", "T5")
INFO = ("T1mid", "T1close", "T3close", "T5close", "dmed", "A4fixed", "A4low")
NULL = {"T1": 0.0, "E": math.sqrt(2), "K": 0.0, "T3": 0.0, "A4": 0.0, "T5": 0.0}
READ_CONST = ("TP6c", "TP6a", "BLc", "BLa")
READ_POS = ("TPxc", "TPxa", "BLxc", "BLxa")
READ_POS_ALT = ("TPyc", "TPya", "BLyc", "BLya")
READINGS = {"T1": READ_CONST, "E": READ_CONST, "K": READ_CONST, "A4": READ_CONST, "T3": READ_POS, "T5": READ_POS}


def build_objs(Qt, VTREF, CPREF):
    cw, cc = cells_of(Qt, "wide"), cells_of(Qt, "close")
    o = {"T1": Split(cw, labels(Qt, "S1"), VTREF), "T1mid": Split(cw, labels(Qt, "S1mid"), VTREF),
         "T3": Split(cw, labels(Qt, "S3"), VTREF), "T5": Split(cw, labels(Qt, "S5"), VTREF),
         "T1close": Split(cc, labels(Qt, "S1", "close"), VTREF), "T3close": Split(cc, labels(Qt, "S3", "close"), VTREF),
         "T5close": Split(cc, labels(Qt, "S5", "close"), VTREF),
         "edge": Edge(Qt["wide"], VTREF), "angle": Angle(Qt["wide"], VTREF, CPREF)}
    return o


def set_refs(o, VTREF, CPREF):
    for k, v in o.items():
        if k == "angle":
            v.set_ref(VTREF, CPREF)
        else:
            v.set_ref(VTREF)


def stats_all(o, vt, cp, rng=None):
    """every statistic of one realisation; rng given: one stratified bootstrap draw (pairs resampled within each split
    group x cell, and within the wide pool for the edge and the angle)."""
    out = {}
    for k in ("T1", "T1mid", "T3", "T5", "T1close", "T3close", "T5close"):
        sp = o[k]
        take = None
        if rng is not None:
            take = {key: rng.integers(0, len(ix), len(ix)) for key, ix in sp.idx.items()}
        out[k] = sp.value(vt, take)
    take = None if rng is None else rng.integers(0, len(o["edge"].ix), len(o["edge"].ix))
    out["E"], out["K"], out["dmed"] = o["edge"].value(vt, take)
    a = o["angle"].value(vt, cp, take)
    out["A4"], out["A4fixed"], out["A4low"] = a["A4"], a["fixed"], a["low"]
    out["n_A4"] = a["n_A4"]
    return out


def ref_noise(Qt, VTREF, CPREF, vt, cp):
    """SD over four disjoint REF subsets of eight skies of every statistic of one realisation, divided by 2."""
    vals = []
    for j in range(4):
        sub = slice(8 * j, 8 * j + 8)
        o = build_objs(Qt, VTREF[sub], CPREF[sub])
        vals.append(stats_all(o, vt, cp))
    return {k: float(np.std([v[k] for v in vals], ddof=1) / 2) for k in GRADED + INFO}


def jdump(o):
    return L.jdump(o)
