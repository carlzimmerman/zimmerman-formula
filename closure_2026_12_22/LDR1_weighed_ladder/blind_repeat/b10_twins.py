"""Step 9: twins with the error sizes of the real fits. Truth N = H (law) or N = N_halo (simulation); shares of each word. Errors of the fit scale with N, drawn as Gaussian in ln N."""
from b_words import *
out = []
def P(s): print(s, flush=True); out.append(s)
b5 = np.load(os.path.join(CACHE, "b5.npz")); rng = np.random.default_rng(12); sh = lambda c: ", ".join(f"{k} {v/6:.0f}" for k, v in sorted(c.items(), key=lambda x: -x[1]))
for f in FEET:
    u = np.load(os.path.join(CACHE, f"um_{f}_A.npz"))
    for r in ("main", "lone_starmass"):
        o = np.load(os.path.join(CACHE, f"real_{f}_{r}.npz")); s = o["dN"].std(0); lnM = o["lm"] * np.log(10); W, C = b5[f], b5["C"][:, 0]; sW = b5[f + "_d"].std(0); H = W + C + .9
        for nm, law in (("truth N = held baryons", True), ("truth N = simulated halos", False)):
            c = [{}, {}, {}]
            for _ in range(600):
                g = .9 + .3 * rng.standard_normal() + .3 * rng.standard_normal(NB); t = np.log(np.maximum(W + sW * rng.standard_normal(NB) + C + g, .3)) if law else u["lnN"] + .15 * rng.standard_normal(NB)
                y = t + .10 * rng.standard_normal() + s * rng.standard_normal(NB); dN = y + s * rng.standard_normal((300, NB)); _, _, dH = heldraws(b5[f + "_d"], C, .25 * C, 300, rng); w = (word1(np.exp(y), np.exp(y) * s, W, sW, C, .25 * C)[0], word2(y, dN, H, dH, lnM, f)[0], word3(y, s, H, np.sqrt(sW ** 2 + .3 ** 2), u["lnN"], u["dN"].std(0))[0])
                for k in range(3): c[k][w[k]] = c[k].get(w[k], 0) + 1
            P(f"{f}, errors of the {r} fit, {nm} (per cent): word 1: {sh(c[0])} | word 2: {sh(c[1])} | word 3: {sh(c[2])}")
open(os.path.join(CACHE, "b10_twins.txt"), "w").write("\n".join(out) + "\n")
