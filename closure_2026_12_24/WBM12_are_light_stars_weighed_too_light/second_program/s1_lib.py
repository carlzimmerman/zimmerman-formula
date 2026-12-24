"""WBM12, second program: tools. Written from the frozen rules only, without the first program.
Line = middle BP-RP at a given M_G, both stars of all six pair lists. Excess = colour minus line, held at +-0.3 mag.
Colour of two stars on the line seen as one: light added in BP and in RP, with G-RP taken from BP-RP by a table made from the EDR3 pair catalogue (s0_gather.py)."""
import sys; sys.dont_write_bytecode = True
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, *[".."] * 3)); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm12_second")
BMS = os.path.join(ROOT, "closure_2026_12_02/BMS1_binary_mass_scale_and_veto"); sys.path.insert(0, BMS)
import bms1_mass_scale as B1
mass_of_MG, MG_of_mass = B1.mass_of_MG, B1.MG_of_mass
LISTS = ("U", "R", "cU", "cR", "N", "cN"); FIVE = {"old wide near": ("U",), "old wide far": ("R",), "old close": ("cU", "cR"), "new wide": ("N",), "new close": ("cN",)}
A0C, GM, AU = 9.3603e-11, 6.6743e-11 * 1.98847e30, 1.495978707e11; K = 4.74047; CUT = 0.3


def running_middle(x, y, edges, nmin=30):
    i = np.digitize(x, edges); c, m = [], []
    for k in range(1, len(edges)):
        q = i == k
        if q.sum() >= nmin: c.append(np.median(x[q])); m.append(np.median(y[q]))
    return np.array(c), np.array(m)


def load_pairs():
    """all six lists: raw columns only"""
    S = np.load(os.path.join(EXT, "wbm11/stars.npz")); Z0, Z7 = np.load(os.path.join(EXT, "wbm_shared/pairs.npz")), np.load(os.path.join(EXT, "wbm7/pairs7.npz")); P = {}
    for l in LISTS:
        Z = Z7 if l[-1] == "N" else Z0; g = lambda k: Z["%s_main|%s" % (l, k)]; p = dict(M1=g("M1_msun"), M2=g("M2_msun"), sep=g("sep_kAU") * 1e3, d=g("d_pc"), v=g("v_perp_kms"))
        for n in "12":
            for a, b in (("G", "phot_g_mean_mag"), ("c", "bp_rp"), ("ruwe", "ruwe"), ("ea", "pmra_error"), ("ed", "pmdec_error"), ("ipd", "ipd_frac_multi_peak")): p[a + n] = S["%s|%s%s" % (l, b, n)]
            p["MG" + n] = p["G" + n] - 5 * np.log10(p["d"] / 10)
        p["evrms"] = K * p["d"] / 1e3 * np.sqrt((p["ea1"] ** 2 + p["ea2"] ** 2 + p["ed1"] ** 2 + p["ed2"] ** 2) / 2)      # km/s, one direction
        derive(p); P[l] = p
    return P


def derive(p, M1=None, M2=None):
    if M1 is not None: p["M1"], p["M2"] = M1, M2
    p["M"] = p["M1"] + p["M2"]; p["vc"] = 29.7847 * np.sqrt(p["M"] / p["sep"]); p["g"] = GM * p["M"] / (p["sep"] * AU) ** 2; p["strong"] = p["g"] > 4 * A0C; p["ratio"] = p["evrms"] / p["vc"]; return p


class Colours:
    def __init__(self, P, step=0.2):
        x = np.concatenate([P[l]["MG" + n] for l in LISTS for n in "12"]); y = np.concatenate([P[l]["c" + n] for l in LISTS for n in "12"]); q = np.isfinite(x + y); self.x, self.y = running_middle(x[q], y[q], np.arange(-1, 15, step))
        Z = np.load(os.path.join(OUT, "gbr.npz")); q = (Z["parallax"] > 4) & (Z["G"] < 17.5) & np.isfinite(Z["G"] + Z["B"] + Z["R"]); c, h = (Z["B"] - Z["R"])[q], (Z["G"] - Z["R"])[q]; self.hx, self.hy = running_middle(c, h, np.arange(-.5, 5, .05))

    def line(self, MG): return np.interp(MG, self.x, self.y)

    def grp(self, c): return np.interp(c, self.hx, self.hy)

    def together(self, MG1, MG2, e1=0., e2=0.):
        """BP-RP of two stars, each e redder than the line, seen as one"""
        R, Bl = 0, 0
        for m, e in ((MG1, e1), (MG2, e2)): c = self.line(m) + e; r = m - self.grp(c); R = R + 10 ** (-.4 * r); Bl = Bl + 10 ** (-.4 * (r + c))
        return -2.5 * np.log10(Bl) + 2.5 * np.log10(R)

    def excess(self, MG, c, cut=CUT): return np.clip(c - self.line(MG), -cut, cut)


def load_systems():
    """BMS1's selection without its colour window, light ratio given and in its range (0, 1.5]"""
    from astropy.table import Table
    t = Table.read(os.path.join(BMS, "data/bms1_dr4_masses.fits")); t2 = t.copy(); c = np.array(t["bp_rp"].filled(np.nan) if hasattr(t["bp_rp"], "filled") else t["bp_rp"], float); t2["bp_rp"] = np.full(len(t), 1.0); d, flow, _ = B1.select(t2)
    key = lambda a, m: [(int(i), round(float(x), 5)) for i, x in zip(a, m)]; kt = key(np.array(t["source_id"]), np.array(t["m1"], float)); col = dict(zip(np.array(t["source_id"]).astype(np.int64), c)); how = dict(zip(kt, [B1.s(v) for v in t["combination_method"]])); d["c"] = np.array([col[i] for i in d["sid"]]); d["how"] = np.array([how[i] for i in key(d["sid"], d["m1"])])
    all_ = {k: v.copy() for k, v in d.items()}; k = np.isfinite(d["fr"]) & (d["fr"] > 0) & (d["fr"] <= 1.5); d = {a: v[k] for a, v in d.items()}; light(d); return d, flow, all_


def light(d):
    d["DM"] = 5 * np.log10(d["plx"] / 100); d["MGs"] = d["G"] + d["DM"]; d["MG1"] = d["MGs"] + 2.5 * np.log10(1 + d["fr"]); d["MG2"] = d["MG1"] - 2.5 * np.log10(d["fr"]); d["F1"], d["F2"] = mass_of_MG(d["MG1"]), mass_of_MG(d["MG2"]); return d


def middle_reg(y, X, w=None, it=60):
    """least absolute deviations by reweighting"""
    w = np.ones(len(y)) if w is None else w; b = np.linalg.lstsq(X * w[:, None] ** .5, y * w ** .5, rcond=None)[0]
    for _ in range(it):
        u = w / np.maximum(np.abs(y - X @ b), 1e-3); XW = X * u[:, None]; b2 = np.linalg.solve(XW.T @ X, XW.T @ y)
        if np.max(np.abs(b2 - b)) < 1e-6: b = b2; break
        b = b2
    return b


def shape_reg(y, X, it=12, start=None):
    """slopes by maximum likelihood with the shape of the residuals taken from the residuals themselves (their score function)"""
    b = middle_reg(y, X) if start is None else start; grid = np.linspace(-5, 3, 801); dx = grid[1] - grid[0]
    for _ in range(it):
        r = y - X @ b; r0 = np.median(r); z = np.clip(r - r0, -4.9, 2.9); h = np.histogram(z, np.append(grid - dx / 2, grid[-1] + dx / 2))[0].astype(float); s = max(.05, 1.0 * np.std(np.clip(z, -1.5, 1.5)) * len(z) ** -.2)
        k = np.exp(-.5 * (np.arange(-4 * s, 4 * s + dx, dx) / s) ** 2); f = np.convolve(h, k / k.sum(), "same") + .02 * h.sum() / len(grid); psi = -np.gradient(np.log(f), dx); u = np.interp(z, grid, psi); H = np.mean(u ** 2)
        step = np.linalg.solve(X.T @ X * H, X.T @ (u - 0 * u.mean())); b = b + step
        if np.max(np.abs(step)) < 1e-5: break
    return b


def orbit_fit(e, MG, lnr, sig, full=False):
    """level, slope in excess, slope in brightness; scatter beyond the stated errors by maximum likelihood, weights 1/(sig^2+sc^2)"""
    X = np.stack([np.ones(len(e)), e, MG - 6.5], 1); best = None
    for sc in np.concatenate([[0.], np.geomspace(.01, .6, 30)]):
        w = 1 / (sig ** 2 + sc ** 2 + 1e-6); XW = X * w[:, None]; b = np.linalg.solve(XW.T @ X, XW.T @ lnr); ll = -.5 * (w * (lnr - X @ b) ** 2).sum() + .5 * np.log(w).sum()
        if best is None or ll > best[0]: best = (ll, b, sc)
    return (best[1], best[2]) if full else best[1]


def boot(f, n, B, seed=5):
    g = np.random.default_rng(seed); return np.array([f(g.integers(0, n, n)) for _ in range(B)])
