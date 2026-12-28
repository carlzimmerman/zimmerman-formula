"""WBM32: WBM21 A1's sum, hidden stars and fit for the two groups of unused pairs (0 = W, a white dwarf; 1 = L, a very light star), each with its own law of orbit sizes.
One process serves one group (environment WBM32_G = 0 or 1); what the joint fit needs is written to disk and put together by `both`.
argv: counts | part SEED | sum | lib | static | tables VARIANT FOOT [LIB] | skies FOOT TRUTH SEED N VARIANT LIB
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; from pathlib import Path; HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; C25 = REPO / "closure_2026_12_25"
sys.path[:0] = [str(C25 / "WBM20_companion_census"), str(C25 / "WBM18_a_reading_without_orbit_shapes"), str(C25 / "WBM17_pairs_with_a_solved_star")]
import wbm20_pop as W20, wbm18_lib as V, wbm18_fit as F, wbm18_tables as T8, wbm17_lib as L17
from wbm20_pop import np, W, P, HD, cut, mix, y_of, boost, UC, UCS, UL, UT, VAR
G_ = int(os.environ.get("WBM32_G", 0)); BASE = REPO / "_external_data" / "wbm32"; OUT = BASE / ("g%d" % G_); OUT.mkdir(parents=True, exist_ok=True); FEET = ("can", "alt"); LIB = REPO / "_external_data" / "wbm18"
_q = np.load(BASE / ("sizes_%d.npz" % G_)); X0, EX = _q["x"], np.sqrt(np.diag(_q["V"])); SIZES = {"main": tuple(X0), "steep": tuple(X0 + EX), "flat": tuple(X0 - EX), "ordinary": (1.48, 1.83, 1.99)}
V._N = None; V.OUT = T8.OUT = F.OUT = W20.O20 = OUT; F.SIZES = T8.SIZES = SIZES; F.TAB = None; _N = None


def counts():
    global _N
    if _N is None:
        f = OUT / "counts.npz"; _N = V.Counts(size=SIZES["main"], n=200_000)
        if not f.exists(): Q = [V.Counts(size=SIZES["main"], n=6_000_000, seed=70 + i) for i in range(4)]; np.savez(f, k=np.mean([q.k_ for q in Q], 0), C=np.mean([q.C_ for q in Q], 0))
        z = np.load(f); _N.k_, _N.C_ = z["k"], z["C"]
    return _N


V.counts = F.counts = T8.counts = W20.counts = counts


class Lib32(F.Lib):
    def __init__(self, foot): z = np.load(LIB / ("lib_%s.npz" % foot)); self.d = {k: z[k] for k in z.files}; self.ls = np.log(self.d["s"])
F.Lib = Lib32; W20.sky20.__defaults__ = (1., "measured", SIZES["main"], 1.17, 1., 0., .05)


def sample(g=G_, errmax=.15):
    """places, masses, errors; no motion"""
    D = dict(np.load(BASE / "table.npz")); q = (D["grp"] == g) & (D["err"] < errmax); D = L17.dress({k: v[q] for k, v in D.items()}); D["idx"] = np.arange(q.sum()); lt = (D["MG"] > 11.1) & ~D["wd"]; D["kind"] = np.stack([D["wd"].all(1), D["wd"].any(1) & lt.any(1), lt.all(1)], 1) * 1.
    r, G = np.where(D["wd"], 0, D["ru"]), np.where(D["wd"], 0, D["G"]); D["r"] = np.where(D["wd"].all(1), 1., r.max(1)); D["Gh"] = np.where(D["wd"].all(1), 15., G.max(1)); return D                      # signs of a hidden star are read off the stars that can hide one


def motion(g=G_, errmax=.15): D = np.load(BASE / "table.npz"); return np.load(BASE / "locked_motion.npz")["dv"][(D["grp"] == g) & (D["err"] < errmax)]


def make_lib(seed, R=96):
    """companions of every star; seed 1: a white dwarf hides none; seed 2: a white dwarf hides as many as an ordinary star of its weight"""
    D = sample(); n = len(D["s"]); g = np.random.default_rng([32, 9, G_]); M = np.stack([D["M1"], D["M2"]], 1); d = np.repeat(D["d"][:, None], 2, 1); MG = np.where(D["wd"], HD.RC1.MG_of_mass(M), D["MG"]); G = MG + 5 * np.log10(d / 10); t = lambda x: np.repeat(np.asarray(x, float).reshape(n, 2), R, 1).ravel()
    L = HD.library(t(d), t(np.repeat(D["s"][:, None], 2, 1)), t(MG), t(G), g); K = L["mu"] * 4.74047e-3 * t(d)[:, None]; m = t(M) / np.repeat(D["M"], 2 * R)
    if seed == 1: L["a"] = np.where(t(D["wd"]) > 0, 1e9, L["a"])
    o = dict(kx=K[:, 0], ky=K[:, 1], upm=1 + (L["up"] - 1) * m, **{k: L[k] for k in ("lP", "q", "a", "rho", "dG", "G2", "w2", "m")}); np.savez(OUT / ("lib_x_%d.npz" % seed), **{k: v.reshape(n, 2 * R).astype(np.float32) for k, v in o.items()}); print("group", G_, "companions", seed, n, "pairs")


_sm = W20.smooth
def smooth(D, E): a, b = _sm(D, E); u = E["kind"].mean(0); k = (u > 0) & (u < 1); return np.c_[a, E["kind"][:, k]], np.c_[b, D["kind"][:, k]]
W20.smooth = smooth


def tables(var, foot, seed=1):
    Z = []; D = pop = None
    for tr in (0, 1):
        f = OUT / ("kick_%s_%s%d_%d.npz" % (var, foot, tr, seed))
        if not f.exists():
            if D is None: D = sample(); pop = W20.Pop(D, "x", var, seed)
            np.savez(f, **W20.kick20(D, counts(), foot, tr, pop, reps=48))
        Z.append(np.load(f))
    return {k: np.array([z[k] for z in Z]) for k in ("h", "st", "t", "F")}


Z1, E1 = np.array([.4646, 1.4275, .7953, .0999, -.021, .3642]), np.array([.1246, .1435, .2506, .2709, .2771, .0846]); A_ALL, A_ERR = -.95, .6     # what WBM21 A1 found on the ordinary pairs: signs, distance, both, brightness; and its middle odds over the census's (sets -0.68 to -1.20)
def kindsZ(D):
    s = np.digitize(D["r"], (0, 1.02, 1.05, 1.10)) - 1; one = np.eye(4)[np.clip(s, 0, 3)][:, 1:3]; ld = np.log(D["d"] / 250); return np.c_[one, ld, one * ld[:, None], D["Gh"] / 2 - 7.5]


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "counts": N = counts(); x = np.array([.5, 2, 5, 15, 30]); print("group", G_, "k at 0.5, 2, 5, 15, 30 kAU", np.round(N.k(x), 2), "C", np.round(N.C(x), 3))
    if a[0] == "part": T8.part(int(a[1]))
    if a[0] == "sum":
        Z = [np.load(f) for f in sorted(OUT.glob("part_*.npz"))]; S = lambda q: T8.finish(sum(z["H"] for z in q), sum(z["Y"] for z in q)); A = S(Z); x, y = S(Z[::2]), S(Z[1::2]); np.savez(OUT / "tables.npz", T=A, LX=T8.LX, RM=T8.RM); m = (T8.LX > np.log(.1)) & (T8.LX < np.log(4)); f = lambda g: np.sqrt(np.mean((g(x) - g(y))[:, m] ** 2)); print("group", G_, "parts", len(Z), "halves differ (rms): Newton's level %.4f, boost can %.4f, alt %.4f" % (f(lambda t: t[0, 0, 0]), f(lambda t: t[1, 0, 0] / t[0, 0, 0]), f(lambda t: t[2, 0, 0] / t[0, 0, 0])))
        [q.unlink() for q in OUT.glob("part_*.npz")]
    if a[0] == "lib": make_lib(1); make_lib(2) if G_ == 0 else None
    if a[0] == "tables":
        sd = int(a[3]) if len(a) > 3 else 1; t = tables(a[1], a[2], sd); D = sample(); w = D["gN"] / W.A0[a[2]] < 1; k = D["kind"]; print("group %d %-7s %-3s lib %d | share with a hidden star (census x KEEP): weak %.3f rest %.3f" % (G_, a[1], a[2], sd, t["F"][0][w].mean(), t["F"][0][~w].mean()), "| by kind", [round(float(t["F"][0][q].mean()), 3) for q in (k[:, 0] > 0, k[:, 1] > 0, k[:, 2] > 0, k.sum(1) == 0) if q.any()], "| adds (Newton, law) weak", t["h"][:, 1][:, w].mean(1).round(2), "rest", t["h"][:, 1][:, ~w].mean(1).round(2), "| stays", t["st"][:, 1][:, w].mean(1).round(3), "| fast", t["t"][:, w].mean(1).round(4), t["t"][:, ~w].mean(1).round(4), flush=True)
    if a[0] == "static":
        D = sample(); N = counts(); o = dict(ks=N.k(D["s"]), Cs=N.C(D["s"]))
        for f in FEET:
            for sh in V.SHAPES: o["B|%s|%s|main" % (f, sh)], o["L|%s|%s|main" % (f, sh)] = boost(D, f, shape=sh)
            for sz in SIZES: o["B|%s|measured|%s" % (f, sz)], o["L|%s|measured|%s" % (f, sz)] = boost(D, f, size=sz)
        np.savez(OUT / "static.npz", **o); w = D["gN"] / W.A0["can"] < 1; print("group", G_, "mean boost of the sum under a0: can %.3f alt %.3f" % (o["B|can|measured|main"][w].mean(), o["B|alt|measured|main"][w].mean()))
    if a[0] == "skies":
        foot, tr, s0, n, var, sd = a[1], float(a[2]), int(a[3]), int(a[4]), a[5], int(a[6]); D = sample(); pop = W20.Pop(D, "x", var, sd); ph = np.exp(A_ALL + kindsZ(D) @ Z1); pop.F = ph * pop.F / (1 - pop.F + ph * pop.F)
        np.savez(OUT / ("skies_%s_%g_%s_%d_%d.npz" % (foot, tr, var, sd, s0)), v=np.array([W20.sky20(D, foot, tr, np.random.default_rng([32, 31, s0 + i, int(tr), G_, sd]), pop)[0] for i in range(n)], np.float32))
