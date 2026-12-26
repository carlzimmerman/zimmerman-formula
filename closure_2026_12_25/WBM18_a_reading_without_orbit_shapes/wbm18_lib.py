"""WBM18: a sum over the motions of wide pairs that does not know how round their orbits are.
For bound pairs in steady state, seen from everywhere, any central pull g(r) and any orbit shapes:
   mean[ ut^2 + k(s) ur^2 | s ] = mean[ s^2 g(r)/r | s ],   k(s) = - dlnN/dlns - dln(mean ur^2)/dlns,
s separation on the sky, ur and ut motion along and across the line between the stars, N(s) number of pairs per unit of s. (Time average of d/dt[G(s) s.u] = 0 for every G.)
Here k(s) is FIXED to Newton's, k = 1 - dlnN/dlns, and N(s) comes from the counts alone (WBM3's and WBM8's law of orbit sizes). The right side needs only N(s) too.
Orbits in the law's own force are drawn exactly from energy and angular momentum (no small steps).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
np.seterr(all="ignore")
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild"))
import wbm8 as W
P = W.P; OUT = REPO / "_external_data" / "wbm18"
SIZE = (1.48, 1.83, 1.99); SIZE_ERR = (.05, .07, .15)                    # orbit sizes a^-x under 5, 5 to 15, over 15 kAU: WBM8's own counts; WBM3 has 1.50, 1.78, 2.13
SHAPES = {"measured": lambda a: np.interp(np.log(a), W.CORN, (1.502, 1.601, 1.014, .836)), "published": lambda a: np.where(a < 3.2, 1.29, np.where(a < 10, 1.31, 1.17)), "round": lambda a: 0 * a, "long": lambda a: 0 * a + 2.}
FEET = ("can", "alt")
UC, UL, UT = 1.7, 1.9, 2.6                                              # faster than UC times circular no bound pair is, under either law (errors blur this a little); hidden stars are counted from UL to UT


class Law:
    """pull nu(y)/r^2 in units GM = 1, r_M = sqrt(GM/a0) = 1; speed boost gamma = 1 + (ginf-1) yE/(yE+y), y = 1/r^2 (the registered form), pull boost gamma^2"""
    def __init__(self, foot=None): self.G, self.yE = (0., 1.) if foot is None else (W.TARGET[foot] - 1, P.y_extN(W.A0[foot]))
    def nu(self, r): x = self.yE * r * r; return (1 + self.G * x / (1 + x)) ** 2
    def phi(self, r):
        q = np.sqrt(self.yE); x = self.yE * r * r
        return -1 / r + 2 * self.G * q * np.arctan(q * r) + self.G ** 2 * (-.5 * self.yE * r / (1 + x) + .5 * q * np.arctan(q * r))


def orbits(law, n, rng, amin=.02, amax=30., nodes=48):
    """n stars at a random moment, sizes even in ln a (a in r_M), e even from 0 to 0.99: a, e, s, ur^2 s, ut^2 s, and the weight of the moment"""
    a = np.exp(rng.uniform(np.log(amin), np.log(amax), n)); e = np.minimum(rng.random(n), .99); E = rng.uniform(0, 2 * np.pi, n); w = 1 - e * np.cos(E); b = np.sqrt(1 - e * e); r0 = a * w
    v = np.sqrt(law.nu(r0) / a); vr, vt = e * np.sin(E) / w * v, b / w * v; L = r0 * vt; H = .5 * (vr ** 2 + vt ** 2) + law.phi(r0)
    f = lambda r: 2 * (H - law.phi(r)) - (L / r) ** 2                    # vr^2
    lo, hi = r0 * 1e-6, r0.copy()
    for _ in range(50): m = np.sqrt(lo * hi); g = f(m) > 0; hi = np.where(g, m, hi); lo = np.where(g, lo, m)
    rp = hi; lo, hi = r0.copy(), r0 * 1e3
    for _ in range(50): m = np.sqrt(lo * hi); g = f(m) > 0; lo = np.where(g, m, lo); hi = np.where(g, hi, m)
    c, h = .5 * (lo + rp), .5 * (lo - rp); dt = lambda x: h * np.sin(x) / np.sqrt(np.maximum(f(c - h * np.cos(x)), 1e-300))
    T = sum(dt(np.full(n, (k + .5) * np.pi / nodes)) for k in range(nodes)) * np.pi / nodes; x = rng.uniform(0, np.pi, n); r = c - h * np.cos(x); wt = dt(x) * np.pi / T
    bad = ~np.isfinite(wt) | (h < 1e-6 * c); wt = np.where(bad, 1., wt); r = np.where(bad, r0, r)
    vt = L / r; vr = np.sqrt(np.maximum(f(r), 0)) * rng.choice((-1, 1), n)
    ct = rng.uniform(-1, 1, n); st = np.sqrt(1 - ct ** 2); ps = rng.uniform(0, 2 * np.pi, n)      # r at an angle to the line of sight; vt turned by ps around r
    s = r * st; ur = vr * st + vt * np.cos(ps) * ct; ut = vt * np.sin(ps); r2, t2 = ur ** 2 * s, ut ** 2 * s
    wt = np.where((r2 + t2 < 2.02 * law.nu(1e9)) & (wt < 4), wt, 0.)     # rounding can give one orbit in millions an impossible speed or weight; nothing bound is faster than this, and no moment weighs more than about 2.5
    return a, e, s, r2, t2, wt


class Counts:
    """N(s) and the spread of r at a given s, from the law of orbit sizes; the shapes enter only through the depth of an orbit, and hardly"""
    def __init__(self, size=SIZE, shape="measured", n=1_500_000, seed=11):
        rng = np.random.default_rng(seed); Z = W.Size(size, amax=200., amin=.05); a = np.exp(rng.uniform(np.log(.1), np.log(200), n)); al = SHAPES[shape](a); e = np.minimum(rng.random(n) ** (1 / (1 + al)), .99); E = rng.uniform(0, 2 * np.pi, n); w = 1 - e * np.cos(E)
        r = a * w; s = r * np.sqrt(1 - rng.uniform(-1, 1, n) ** 2); wt = np.exp(np.interp(np.log(a), Z.g, Z.h)) * w; self.l = np.linspace(np.log(.25), np.log(45), 40); d = self.l[1] - self.l[0]
        k = np.floor((np.log(s) - self.l[0]) / d + .5).astype(int); q = (k >= 0) & (k < 40); H = np.bincount(k[q], wt[q], 40); c3 = np.bincount(k[q], (wt * (s / r) ** 3)[q], 40) / H
        t = (self.l - self.l.mean()) / 2.6; p = np.polyfit(t, np.log(H), 6, w=np.sqrt(np.bincount(k[q], minlength=40)))
        self.k_ = 2 - np.polyval(np.polyder(p), t) / 2.6                # H = s N(s), so 1 - dlnN/dlns = 2 - dlnH/dlns
        self.C_ = np.polyval(np.polyfit(t, c3, 5), t); self.k = lambda s: np.interp(np.log(s), self.l, self.k_); self.C = lambda s: np.interp(np.log(s), self.l, self.C_)


_N = None
def counts():
    """the one k(s) and C(s) that every program of this lane uses, made once from 24 million orbits"""
    global _N
    if _N is None:
        f = OUT / "counts.npz"; _N = Counts(n=200_000)
        if not f.exists(): Q = [Counts(n=6_000_000, seed=70 + i) for i in range(4)]; np.savez(f, k=np.mean([q.k_ for q in Q], 0), C=np.mean([q.C_ for q in Q], 0), ks=np.std([q.k_ for q in Q], 0), Cs=np.std([q.C_ for q in Q], 0))
        z = np.load(f); _N.k_, _N.C_ = z["k"], z["C"]
    return _N


def y_of(D, v, N, k2=1.17):
    """the sum of one pair over Newton's value, Gaia's errors taken off; and the speed over the circular one"""
    r = np.sum(v * D["u"], 1); t = np.sum(v * D["uo"], 1); k = N.k(D["s"])
    er = D["kd"] ** 2 * (D["ca"] * D["u"][:, 0] ** 2 + D["cd"] * D["u"][:, 1] ** 2 + 2 * D["cx"] * D["u"][:, 0] * D["u"][:, 1]); et = D["kd"] ** 2 * (D["ca"] + D["cd"]) - er
    return (t * t + k * r * r - k2 * (et + k * er)) / D["vc"] ** 2 / N.C(D["s"]), np.hypot(r, t) / D["vc"]


def load(name):
    if name in ("U", "R", "cU", "cR"): D = W.load(name)
    else:
        sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM17_pairs_with_a_solved_star")); import wbm17_lib as L
        D = L.pairs(.3, .10) if name == "17" else L.dress(unused(L, name))
    D["err"] = D["kd"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / D["vc"]; return D


def unused(L, name):
    """WBM7's pairs that no other lane reads (N: 2 to 30 kAU; cN: 0.3 to 2, at least 2 arcsec apart), columns made anew from the star table; expected error under 0.10 of the circular speed"""
    f = OUT / ("pairs_%s.npz" % name)
    if not f.exists():
        B = L.B; z = np.load(REPO / "_external_data" / "wbm7" / "pairs7.npz"); i1, i2 = z[name + "_main|source_id1"], z[name + "_main|source_id2"]; A = np.load(B.SIDE / "stage_A.npz"); ids = A["source_id"]; use = np.unique(np.r_[i1, i2]); o = np.argsort(ids); at = o[np.searchsorted(ids, use, sorter=o)]; assert np.array_equal(ids[at], use)
        T = {k: A[k][at] for k in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error", "b")}; T["source_id"] = use; T["bias"] = L.bias(T); a, b = np.searchsorted(use, i1), np.searchsorted(use, i2); sw = T["phot_g_mean_mag"][a] > T["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b)
        D = B.build(T, a, b, np.full(len(a), np.nan)); np.savez(f, **D)
    D = dict(np.load(f)); e = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / D["vc0"]; q = e < .10; return {k: v[q] for k, v in D.items()}
