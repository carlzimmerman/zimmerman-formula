"""WBM11 tools. Pairs of all six lists with their error ellipses, and the test of directions:
Gaia's errors of motion have a long axis on the sky, set by the scanning, which orbits and hidden stars know nothing of. Too small stated errors must lay the extra motion along it.
For one list:  phi = angle between the relative motion and the long axis of the ellipse of its error;  T = sum of w cos 2 phi over the pairs, w = delta g(s): delta = (long^2 - short^2) / circular speed^2, s = scaled speed.
T as a function of the factor k on the stated errors comes from made-up pairs with the same ellipses, speeds of Newton's orbits, and the pair finder's cut (which itself looks along the motion)."""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(ROOT, "_external_data"); OUT = os.path.join(EXT, "wbm11")
K_, A0C = 4.74047, 9.3603e-11; LISTS = ("U", "R", "cU", "cR", "N", "cN"); KS = np.array([0., 1., 1.25, 1.5, 1.75, 2., 2.5, 3.]); GRID = np.linspace(0, 2.4, 25)
NAME = dict(U="old wide, near", R="old wide, far", cU="old close, near", cR="old close, far", N="new wide", cN="new close")


def frame(ra, de):
    ra, de = np.radians(ra), np.radians(de); c, s, cd, sd = np.cos(ra), np.sin(ra), np.cos(de), np.sin(de); return np.stack([cd * c, cd * s, sd], 1), np.stack([-s, c, 0 * ra], 1), np.stack([-sd * c, -sd * s, cd], 1)


def load(l, S=None):
    """what the test needs without the direction of any motion"""
    S = S or np.load(os.path.join(OUT, "stars.npz")); Z = np.load(os.path.join(EXT, "wbm7/pairs7.npz" if l[-1] == "N" else "wbm_shared/pairs.npz")); g = lambda k: Z["%s_main|%s" % (l, k)]; st = {f + n: S["%s|%s%s" % (l, f, n)] for f in ("ra", "dec", "parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak") for n in "12"}
    p = dict(l=l, st=st, M=g("M1_msun") + g("M2_msun"), sep=g("sep_kAU"), d=g("d_pc"), v=g("v_perp_kms"), pa=np.radians(g("pa_deg"))); p["vc"] = 29.7847 * np.sqrt(p["M"] / (p["sep"] * 1e3)); u = K_ * p["d"] / 1e3 / p["vc"]                       # mas/yr -> scaled speed
    a, b, c = (sum(q for q in x) for x in zip(*[(st["pmra_error" + n] ** 2, st["pmdec_error" + n] ** 2, st["pmra_pmdec_corr" + n] * st["pmra_error" + n] * st["pmdec_error" + n]) for n in "12"])); h = np.hypot((a - b) / 2, c)
    p["long"], p["short"] = np.sqrt((a + b) / 2 + h) * u, np.sqrt((a + b) / 2 - h) * u; p["axis"] = np.arctan2(c, (a - b) / 2) / 2                                                    # angle of the long axis from east towards north
    p["ratio"] = np.sqrt((p["long"] ** 2 + p["short"] ** 2) / 2); p["delta"] = p["long"] ** 2 - p["short"] ** 2; p["gN"] = 6.6743e-11 * p["M"] * 1.98847e30 / (p["sep"] * 1.495978707e14) ** 2; th = p["sep"] * 1e3 / p["d"]
    p["lim"] = .44428 * ((st["parallax1"] + st["parallax2"]) / 2) ** 1.5 * th ** -.5 * u; p["u"] = u; p["strong"] = p["gN"] > 4 * A0C; return p


def speeds():
    """scaled speeds of pairs on Newton's orbits, hardly any noise: the old close near pairs with errors below 1 per cent of the orbital speed, WBM5's skies"""
    S = np.load(os.path.join(EXT, "wbm5/sky_main.npz")); k = [x for x in S.files if "cU" in x and "N" in x]; return S, k


def make(p, k, pool, g, extra=0.):
    """one made-up version of every pair in p: scaled speed s and phi. k: factor on the stated errors; extra: isotropic extra motion, per direction, in scaled speed (hidden stars), a number or one per pair"""
    n = len(p["M"]); s, f = np.empty(n), np.empty(n); todo = np.arange(n)
    for _ in range(60):
        m = len(todo); v = g.choice(pool, m); t = g.random(m) * 2 * np.pi; e = np.broadcast_to(extra, n)[todo]; x = v * np.cos(t) + g.normal(size=m) * k * p["long"][todo] + g.normal(size=m) * e; y = v * np.sin(t) + g.normal(size=m) * k * p["short"][todo] + g.normal(size=m) * e; r = np.hypot(x, y)
        q = np.sqrt((x * p["long"][todo]) ** 2 + (y * p["short"][todo]) ** 2) / np.maximum(r, 1e-9); ok = r < p["lim"][todo] + 2 * q; i = todo[ok]; s[i], f[i] = r[ok], np.arctan2(y, x)[ok]; todo = todo[~ok]
        if not len(todo): break
    return s, f


def cutout(p, m): return {a: ({c: d[m] for c, d in b.items()} if isinstance(b, dict) else b[m] if isinstance(b, np.ndarray) else b) for a, b in p.items()}


def real_pool():
    """scaled speeds as they are, hidden stars and all: the real old close near pairs with an error below 1 per cent of the orbital speed (their speeds were read long ago; no direction is used)"""
    P = load("cU"); q = P["ratio"] < .01; return (P["v"] / P["vc"])[q]


class Test:
    """weights and the curve T(k) for one set of pairs: w = delta g(s), g from made-up pairs with k = 1.5; T = sum w cos 2 phi / sum delta^2 (in units of 1)"""
    def __init__(self, p, pool, seed=1, n=80, nk=40):
        g = np.random.default_rng(seed); self.p = p; L = len(GRID) + 1; num, den = np.zeros(L), np.zeros(L); self.dl = np.minimum(p["delta"], np.quantile(p["delta"], .99))
        for _ in range(n): s, f = make(p, 1.5, pool, g); i = np.digitize(s, GRID); num += np.bincount(i, np.cos(2 * f) * self.dl, L); den += np.bincount(i, self.dl ** 2, L)
        t = np.maximum(num, 0) / np.maximum(den, 1e-12); t[den < 1e-3 * den.max()] = 0; self.g = np.convolve(np.pad(t, 1, mode="edge"), [.25, .5, .25], "valid"); self.nrm = float((self.w(make(p, 1.5, pool, g)[0]) ** 2).sum())
        self.m = np.array([np.mean([self.T(*make(p, k, pool, g)) for _ in range(nk)]) for k in KS]); self.co = np.polyfit(KS ** 2, self.m, 3)

    def w(self, s): return self.dl * self.g[np.digitize(s, GRID)]

    def T(self, s, f, w=None): q = self.w(s) if w is None else w * self.w(s); return float((q * np.cos(2 * f)).sum() / self.nrm)

    def k2(self, T):
        """k^2 from T; straight on below 0 and above 9"""
        x = np.linspace(-3, 12, 3001); P, d = (lambda z: np.polyval(self.co, z)), (lambda z: np.polyval(np.polyder(self.co), z)); y = np.where(x < 0, P(0) + d(0) * x, np.where(x > 9, P(9) + max(d(9), 1e-9) * (x - 9), P(np.clip(x, 0, 9)))); return float(np.interp(T, np.maximum.accumulate(y), x))
