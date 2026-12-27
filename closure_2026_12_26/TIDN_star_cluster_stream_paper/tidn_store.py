"""TIDN: takes from the large files outside git the little that the check and the figures need, and stores it here, so that both run from this folder and the four lanes alone. python3 -B tidn_store.py -> tidn_store.json, tidn_store.npz
The shapes' pictures (stack_*) are those of the run with the right sign (lane TID4); the made-up cluster of figure 1 is one of those of the first reading.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import glob, json, os, sys, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, "..", "..", "_external_data"); MIR = os.path.join(E, "tidn_squeeze", "mirror", "_external_data"); J, Z = {}, {}
J["shapes, made-up skies: F as read, first program"] = {k: [json.load(open(f))["F"] for f in sorted(glob.glob(os.path.join(E, "tid2", "fake_%s_*.json" % k)))] for k in ("tide", "tide-edge", "law", "law-edge")}
J["shapes, made-up clusters"] = {"Newton": sum(len(glob.glob(os.path.join(E, "tid2", x + "_*.npz"))) for x in ("gx_small", "gx_mid", "gx_large", "gx_huge")), "the law": sum(len(glob.glob(os.path.join(E, "tid2", x + "_*.npz"))) for x in ("law_canonical", "law_alt"))}
J["hearts, made-up skies of Newton: U in the loosest third"] = [json.load(open(f))["thirds"][2]["cb"]["K"][0] for f in sorted(glob.glob(os.path.join(E, "tid3", "common", "n*.json")))]
hand = json.load(open(os.path.join(H, "tidn_hand.json"))); T, G = hand["T"], 4.30091e-3; best = None        # figure 1: a made-up cluster of Newton's gravity that holds about 250 suns at about 200 million years: the first of the births with 650 stars that comes nearest
for f in sorted(glob.glob(os.path.join(E, "tid1", "lib_[0-9]*.npz"))):
    z = np.load(f)
    if z["birth"][0] != 650: continue
    k = int(np.argmin(abs(z["t"] - 200))); o = z["o"][k].astype(float); c = np.zeros(3); m = z["m"]
    for q in (25., 12., 6., 4., 3., 3.): i = np.linalg.norm(o[:, :3] - c, axis=1) < q; c = (m[i, None] * o[i, :3]).sum(0) / m[i].sum()
    x = o[:, :3] - c; s = np.linalg.norm(x, axis=1); u = np.argsort(s); w = np.flatnonzero(s[u] ** 3 * T < G * np.cumsum(m[u])); held = np.cumsum(m[u])[w[-1]] if len(w) else 0.
    if best is None or abs(held - 250) < abs(best[1] - 250): best = (os.path.basename(f), float(held), x, float(z["t"][k]), [float(v) for v in z["birth"]])
J["figure 1, made-up cluster"] = {"file": best[0], "suns held": best[1], "million years": best[3], "birth": best[4]}; Z["figure 1"] = best[2].astype(np.float32)
for k in ("real", "tide", "tide-edge", "law", "law-edge", "flat"): Z["stack " + k] = np.load(os.path.join(MIR, "tid2", "stack_%s.npy" % k)).astype(np.float32)
sys.path.insert(0, os.path.join(MIR, "..", "closure_2026_12_26", "TID2_the_shape_of_star_clusters"))        # the mean shape asked of the clusters that vote, with the reading's own weights: Newton star by star, Newton in the simpler way in which the law is computed, the law
from tid2_lib import clusters, radii, askedof, noise, mean, BIG2
c, _ = clusters(); r = radii(_); a = [askedof(k, c, r) for k in ("base", "smooth", "law")]; k = ~c.seen664.values & np.isfinite(a[0][:, 0]) & np.isfinite(a[2][:, 0]); q = mean(np.load(os.path.join(BIG2, "real_shapes.npz"))["all"][k, 0], noise(a[0], c.n.values)[k], also=[x[k, 0] for x in a]); d = c.distance_50.values[k] / 1e3
J["shapes, mean asked: Newton star by star, Newton in the law's simpler way, the law; read"] = [float(q[i][0]) for i in (2, 3, 4, 0)]; J["shapes, clusters that vote: distance at 16, 50, 84 per cent, share between 2 and 5 kpc, middle mass"] = [*[float(x) for x in np.percentile(d, [16, 50, 84])], float(((d > 2) & (d < 5)).mean()), float(np.median(c.M.values[k]))]
json.dump(J, open(os.path.join(H, "tidn_store.json"), "w"), indent=1); np.savez_compressed(os.path.join(H, "tidn_store.npz"), **Z)
print({k: (v if not isinstance(v, dict) else {a: (len(b) if isinstance(b, list) else b) for a, b in v.items()}) for k, v in J.items()}); print({k: v.shape for k, v in Z.items()}, os.path.getsize(os.path.join(H, "tidn_store.npz")), "bytes")
