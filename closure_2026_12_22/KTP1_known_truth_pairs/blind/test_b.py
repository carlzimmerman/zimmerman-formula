"""Test (b): backward and forward without slow fall, against the simulated sky. All galaxies, and the pairs of the mock sky (seeds 1 to 10): share within 10 kpc and 10 km/s in the relative place and speed. Test (b'): the same with a smaller step."""
from ptab import *
g = np.load(os.environ["MGP1_SCRATCH"] + "/simbase.npz"); P0, V0 = g["P"].astype(float) % 250, g["V"].astype(float)
for fn in sys.argv[1:]:
    z = np.load(f"{OUT}/world_{fn}.npz"); d = (z["P"] - P0 + 125) % 250 - 125; d *= 1e3 * A1 / h_; v = z["V"] - V0; r = np.sqrt((d ** 2).sum(1)); w = np.sqrt((v ** 2).sum(1)); print(f"{fn}: single galaxies within 10 kpc and 10 km/s {np.mean((r < 10) & (w < 10)):.4f}; median {np.median(r):.1e} kpc {np.median(w):.1e} km/s")
    setworld(None); a, b, c = [], [], []
    for k in range(1, 11): S = M1.sim(seed=k); a.append(S["a"]); b.append(S["b"]); c.append(S["R"])
    a, b, c = map(np.concatenate, (a, b, c)); dr = np.sqrt(((d[b] - d[a]) ** 2).sum(1)); dv = np.sqrt(((v[b] - v[a]) ** 2).sum(1)); ok = (dr < 10) & (dv < 10); print("  mock pairs back within 10 kpc and 10 km/s:", round(ok.mean(), 4), "per ring", [round(ok[(c >= x) & (c < y)].mean(), 4) for x, y in zip(M1.RG[:-1], M1.RG[1:])], "worst one per cent", np.percentile(dr, 99).round(3), "kpc", np.percentile(dv, 99).round(3), "km/s", flush=True)
