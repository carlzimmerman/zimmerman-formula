"""step 3: planted tests of part A, before any real mass or speed is compared.
Orbits: real light and real stated errors of the 114 systems, masses made up: formula mass x exp(level + slope in brightness + b x excess + scatter 0.10 + stated error).
  'plain': the light is exact. 'light errors': the light seen is the true light plus the stated errors of light ratio and parallax and 0.01 mag in colour, so formula mass, brightness and excess all carry them.
Pairs: real light, real errors, made-up Newton speeds without hidden stars (WBM5's for the old lists, WBM7's close_sky7 and WBM11's wide_sky7 for the new ones), masses times exp(b x excess of each star + 0.05 (M_G - 6.5))."""
from s1_lib import *
import partA as A
P = load_pairs(); C = Colours(P); d, _, _ = load_systems(); d = A.pick(d); g = np.random.default_rng(11); n = len(d["G"]); print("systems", n)
for b in (0., .7, 1.5):
    for mode in ("plain", "light errors"):
        r = []
        for _ in range(200):
            o = {k: v.copy() for k, v in d.items()}; e = C.excess_sys(o); m = np.exp(-.08 + .02 * (o["MGs"] - 6.5) + b * e + .10 * g.normal(size=n)); stated = g.normal(size=n)
            o["m1"], o["m2"] = o["F1"] * m * np.exp(stated * o["sl1"]), o["F2"] * m * np.exp(stated * o["sl2"])
            if mode != "plain":
                o["fr"] = np.clip(o["fr"] * np.exp(g.normal(size=n) * (o["fru"] - o["frl"]) / 2 / o["fr"]), .02, 1.5); o["plx"] = o["plx"] + g.normal(size=n) * o["eplx"]; o["c"] = o["c"] + .01 * g.normal(size=n); light(o)
            r.append(A.b_orbit(o, C)[1])
        print("orbits, planted %.1f, %-12s: mean %.3f, scatter of one %.3f, error of the mean %.3f" % (b, mode, np.mean(r), np.std(r), np.std(r) / 200 ** .5))
S = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz")); W = np.concatenate([np.load(os.path.join(EXT, "wbm11/wide_sky7_%02d.npy" % i)) for i in (0, 3, 6, 9)]); cN = np.load(os.path.join(EXT, "wbm7/close_sky7.npy"), mmap_mode="r"); print("skies", {l: S[l + "|N"].shape for l in ("U", "R", "cU", "cR")}, W.shape, cN.shape)
sky = {l: S[l + "|N"][:12].astype(float) for l in ("U", "R", "cU", "cR")}; sky["N"] = W.astype(float); sky["cN"] = np.array(cN[:12], float)
for b in (0., .7, 1.5):
    for est in ("middle", "shape"):
        r = []
        for k in range(12):
            Q = {}
            for l in LISTS:
                p = dict(P[l]); m = [p["M" + s] * np.exp(b * np.nan_to_num(C.excess(p["MG" + s], p["c" + s])) + .05 * (p["MG" + s] - 6.5)) for s in "12"]; p["v"] = sky[l][k] * p["vc"] * np.sqrt((m[0] + m[1]) / p["M"]); Q[l] = p
            r.append(A.b_pairs(A.table(Q, C), est))
        print("pairs, planted %.1f, %-6s: mean %.3f, scatter of one %.3f, error of the mean %.3f" % (b, est, np.mean(r), np.std(r), np.std(r) / 12 ** .5))
