"""WBM33: what the motions of the widest pairs should look like: bound pairs (Newton or the law), pairs with a hidden star, strangers. Made-up motions only; the locked file is opened by wbm33_read.py alone.
argv: lib | k | parts VARIANT FOOT SHAPE SIZE
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; from pathlib import Path
os.environ["WBM32_G"] = "1"; HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; sys.path.insert(0, str(HERE.parent / "WBM32_white_dwarfs_and_the_lightest_stars"))
import wbm32_lib as M
from wbm32_lib import np, V, F, W, P, HD, W20, L17, Z1, E1, A_ALL, A_ERR, kindsZ
HERE = Path(__file__).resolve().parent; OUT = REPO / "_external_data" / "wbm33"; M.OUT = W20.O20 = OUT; M.G_ = 3
SIZE = {"main": (1.48, 1.83, 1.99, 300.), "steep": (1.48, 1.83, 2.29, 300.), "flat": (1.48, 1.83, 1.69, 300.), "short": (1.48, 1.83, 1.99, 120.), "far": (1.48, 1.83, 1.99, 1000.)}      # law of orbit sizes over 15 kAU and where it ends (kAU)
ALPHA = (.4, 1., 1.6); SHAPES = {"a%d" % round(10 * x): (lambda a, x=x: 0 * a + x) for x in ALPHA}; EDGE = np.array([0, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.7, 1.9, 2.2, 3.5]); NA = 3; K2 = 1.17; UC = 1.7; FEET = ("can", "alt"); LIBS = {}


def sample():
    D = L17.dress(dict(np.load(OUT / "table.npz"))); D["idx"] = np.arange(len(D["s"])); D["r"] = D["ru"].max(1); D["Gh"] = D["G"].max(1); D["er2"] = D["kd"] ** 2 * (D["ca"] * D["u"][:, 0] ** 2 + D["cd"] * D["u"][:, 1] ** 2 + 2 * D["cx"] * D["u"][:, 0] * D["u"][:, 1]); D["et2"] = D["kd"] ** 2 * (D["ca"] + D["cd"]) - D["er2"]; return D
M.sample = sample


def orb(foot):
    if foot not in LIBS: z = np.load(REPO / "_external_data" / "wbm18" / ("lib_%s.npz" % foot)); LIBS[foot] = {k: z[k] for k in z.files}; LIBS[foot]["ls"] = np.log(LIBS[foot]["s"])
    return LIBS[foot]


def draw(foot, s, rM, rng, shape, size, K=128):
    """ur^2 and ut^2 over GM/s of one orbit for each pair, from WBM18's exact orbits, with the weights of the law of sizes and of the shapes"""
    L = orb(foot); lx = np.log(s / rM); i = np.searchsorted(L["ls"], lx - .04); j = np.maximum(np.searchsorted(L["ls"], lx + .04), i + 2); x = SIZE[size]; Z = W.Size(x[:3], amax=x[3], amin=.05); r2, t2 = np.empty(len(s)), np.empty(len(s))
    for c in range(0, len(s), 5000):
        q = slice(c, c + 5000); m = len(s[q]); k = np.minimum((i[q, None] + rng.random((m, K)) * (j[q] - i[q])[:, None]).astype(np.int64), len(L["ls"]) - 1); A = L["a"][k] * rM[q, None]; al = SHAPES[shape](A); g = np.cumsum(L["w"][k] * np.exp(np.interp(np.log(A), Z.g, Z.h)) * (A < x[3]) * (1 + al) * np.maximum(L["e"][k], 1e-9) ** al, 1)
        h = np.minimum((g < (rng.random(m) * g[:, -1])[:, None]).sum(1), K - 1); k = k[np.arange(m), h]; r2[q], t2[q] = L["r2"][k], L["t2"][k]
    return r2, t2


KC = {}
def kC(size="main"):
    """k(s) = 1 - dlnN/dlns and C(s) = mean (s/r)^3 between 30 and 60 kAU, from the law of sizes alone (WBM18's theorem; a straight line in ln s)"""
    if size not in KC:
        rng = np.random.default_rng(33); x = SIZE[size]; n = 12_000_000; Z = W.Size(x[:3], amax=x[3], amin=.05); a = np.exp(rng.uniform(np.log(12), np.log(x[3]), n)); al = SHAPES["a10"](a); e = np.minimum(rng.random(n) ** (1 / (1 + al)), .99); E = rng.uniform(0, 2 * np.pi, n); w = 1 - e * np.cos(E); r = a * w; s = r * np.sqrt(1 - rng.uniform(-1, 1, n) ** 2); wt = np.exp(np.interp(np.log(a), Z.g, Z.h)) * w
        b = np.linspace(np.log(24), np.log(75), 13); c = .5 * (b[1:] + b[:-1]); h = np.digitize(np.log(s), b) - 1; q = (h >= 0) & (h < 12); H = np.bincount(h[q], wt[q], 12); c3 = np.bincount(h[q], (wt * (s / r) ** 3)[q], 12) / H; l0 = np.log(42); p = np.polyfit(c - l0, np.log(H), 2); pc = np.polyfit(c - l0, c3, 1); KC[size] = (p, pc, l0)
    p, pc, l0 = KC[size]; return lambda s: 2 - (2 * p[0] * (np.log(s) - l0) + p[1]), lambda s: np.polyval(pc, np.log(s) - l0)


def y_of(D, v, kc, i=slice(None), k2=K2):
    r = np.sum(v * D["u"][i], 1); t = np.sum(v * D["uo"][i], 1); k = kc[0](D["s"][i]); return (t * t + k * r * r - k2 * (D["et2"][i] + k * D["er2"][i])) / D["vc"][i] ** 2 / kc[1](D["s"][i]), np.hypot(r, t) / D["vc"][i], np.minimum((np.degrees(np.arctan2(abs(t), abs(r))) / 90 * NA).astype(int), NA - 1)


def moved(D, i, foot, comp, rng, pop=None, shape="a10", size="main", k2=K2, scat=.05):
    """made-up motions of pairs i: comp newton | can | alt (bound), or a pair (law, 'h') with a hidden star, or 'c' strangers (even over the finder's circle). And whether the finder would have kept them"""
    m = len(i); lim = D["fin"][i] * D["kd"][i]
    if comp == "c": rr, ph = 1.6 * lim * np.sqrt(rng.random(m)), rng.uniform(0, 2 * np.pi, m); v = np.stack([rr * np.cos(ph), rr * np.sin(ph)], 1)
    else:
        law, hid = (comp, False) if isinstance(comp, str) else (comp[0], True); Mt = D["M"][i] * (1 + scat * rng.standard_normal(m))
        if hid: kv, up = pop.pick(i, rng); Mt = Mt * up
        st = D["s"][i] * (1 + D["eps"][i] * rng.standard_normal(m)); rM = np.sqrt(P.G * Mt * P.MSUN / W.A0[foot]) / P.KAU; r2, t2 = draw(law, st, rM, rng, shape, size); vc = np.sqrt(P.G * Mt * P.MSUN / (st * P.KAU)) / 1e3; v = (np.sqrt(r2) * vc * rng.choice((-1, 1), m))[:, None] * D["u"][i] + (np.sqrt(t2) * vc * rng.choice((-1, 1), m))[:, None] * D["uo"][i]
        if hid: v = v + kv
    z1, z2 = rng.standard_normal(m), rng.standard_normal(m); L = D["L"]; kd = D["kd"][i]; v = v + np.sqrt(k2) * kd[:, None] * np.stack([L[0][i] * z1, L[1][i] * z1 + L[2][i] * z2], 1); raw = v + D["pers"][i]; mu = raw / kd[:, None]; dm = np.hypot(*mu.T); sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm; return v, dm < D["fin"][i] + 2 * sg


def parts(var, foot, shape="a10", size="main", R=160):
    """for each pair and each of five components (Newton, law, Newton + hidden, law + hidden, strangers): chance to be kept, to fall in each cell of speed and direction (3 steps of 30 degrees from the line between the stars), and mean sum of those under UC"""
    f = OUT / ("parts_%s_%s_%s_%s.npz" % (var, foot, shape, size))
    if not f.exists():
        k2 = {"k100": 1., "k134": 1.34}.get(var, K2); D = sample(); n = len(D["s"]); pop = W20.Pop(D, "x", "main" if var[0] == "k" else var, 1); kc = kC(size); i = np.repeat(np.arange(n), R); nu = len(EDGE) - 1; nb = nu * NA; H, Y = np.zeros((5, n, nb)), np.zeros((5, n, 3))
        for c, comp in enumerate(("newton", foot, ("newton", "h"), (foot, "h"), "c")):
            v, ok = moved(D, i, foot, comp, np.random.default_rng([33, 5, c]), pop, shape, size, k2); y, u, w = y_of(D, v, kc, i, k2); b = np.digitize(u, EDGE) - 1; g = ok & (b < nu); b = b * NA + w; H[c] = np.bincount(i[g] * nb + b[g], minlength=n * nb).reshape(n, nb) / R
            for j, uc in enumerate((1.5, 1.7, 1.9)): Y[c, :, j] = np.bincount(i[ok & (u < uc)], y[ok & (u < uc)], n) / R
        np.savez(f, H=H, Y=Y, F=pop.F)
    return even(dict(np.load(f)))


def even(T):
    """each pair's 160 draws are too few to compare it with itself (made-up skies came back squeezed to 0.17 and 0.76): every table is replaced by a smooth curve (second order) in error, finder's limit, separation, mass and distance over all pairs"""
    D = sample(); x = np.stack([D["err"], D["fin"] * D["kd"] / D["vc"], np.log(D["s"]), np.log(D["M"]), np.log(D["d"])], 1); x = (x - x.mean(0)) / x.std(0); X = np.c_[np.ones(len(x)), x, np.stack([x[:, i] * x[:, j] for i in range(5) for j in range(i, 5)], 1)]; S = lambda Y: X @ np.linalg.lstsq(X, Y.reshape(len(x), -1), rcond=None)[0].reshape(X.shape[1], *Y.shape[1:]) if Y.ndim < 3 else None
    H = np.stack([np.maximum(S(h), 2e-6) for h in T["H"]]); Y = np.stack([S(y) for y in T["Y"]]); return dict(T, H=H, Y=Y)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "lib": M.make_lib(1)
    if a[0] == "k":
        for z in SIZE: k, C = kC(z); print("%-6s k at 30, 40, 60: %s  C: %s" % (z, np.round(k(np.array([30, 40, 60.])), 3), np.round(C(np.array([30, 40, 60.])), 3)))
    if a[0] == "parts":
        T = parts(*a[1:]); H, Y = T["H"], T["Y"]; kp = H.sum(2).mean(1); lo = H[:, :, :8 * NA].sum(2).mean(1); print("%-28s" % " ".join(a[1:]), "kept", np.round(kp, 3), "| mean sum under 1.7", np.round(Y[:, :, 1].mean(1) / lo, 3), "| over 1.7, of those kept", np.round(1 - lo / kp, 3), "| hidden share before cuts %.3f" % T["F"].mean())
