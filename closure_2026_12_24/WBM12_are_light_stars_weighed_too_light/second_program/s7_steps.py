"""step 7 (no vote): can errors of the light ratio and of the masses make BMS1's steps by themselves? True masses 0.93 of the formula everywhere; real light taken as true, then errors added as stated (x1) or doubled (x2); BMS1's own reading of the steps. Then: who carries the faintest step?"""
from s1_lib import *
np.seterr(all="ignore"); D, _, _ = load_systems(); q = (np.minimum(D["MG1"], D["MG2"]) > .8) & (np.maximum(D["MG1"], D["MG2"]) < 11); D = {k: v[q] for k, v in D.items()}; n = len(D["G"]); g = np.random.default_rng(4); real, _ = B1.bins(*B1.per_component(D), boot=100)
print("%-34s" % "real light, real masses", " ".join("%+.3f" % r["mu"] if "mu" in r else "  -   " for r in real), " (steps 0.6-3, 3-4, ... 8-9, 9-10, 10-11.1)")
for f in (1, 2):
    for part in ("light ratio", "masses", "both"):
        R = []
        for _ in range(40):
            d = {k: v.copy() for k, v in D.items()}; s = g.normal(size=n) * f; t = g.normal(size=(2, n)) * f; sm = .1 * g.normal(size=n)
            for a, m in (("1", 0), ("2", 1)): d["m" + a] = D["F" + a] * .93 * np.exp(sm + (t[m] * D["sl" + a] if part != "light ratio" else 0))
            if part != "masses": z = np.exp(s * (D["fru"] - D["frl"]) / 2 / D["fr"]); d["fr"] = np.clip(D["fr"] * z, .01, 1.5); w = d["fr"] / D["fr"]; d["fru"], d["frl"] = D["fru"] * w, D["frl"] * w
            R.append([r.get("mu", np.nan) - np.log(.93) for r in B1.bins(*B1.per_component(d), boot=2)[0]])
        print("%-34s" % ("made up, %s x%d, minus truth" % (part, f)), " ".join("%+.3f" % x for x in np.nanmean(R, 0)))
MG, lr, sg, ix = B1.per_component(D); k = (MG >= 8) & (MG < 9); print("step 8-9:", k.sum(), "stars; stated errors", np.sort(sg[k]).round(3), "\n  ln r in that order", lr[k][np.argsort(sg[k])].round(3)); mu, sc = B1.ml_mean(lr[k], sg[k]); w = 1 / (sg[k] ** 2 + sc ** 2); print("  mean %.3f, middle %.3f, own scatter %.3f, effective number %.1f, plain mean %.3f +- %.3f" % (mu, np.median(lr[k]), sc, w.sum() ** 2 / (w ** 2).sum(), lr[k].mean(), lr[k].std(ddof=1) / k.sum() ** .5)); print("  their light ratios", D["fr"][ix[k]].round(2))
