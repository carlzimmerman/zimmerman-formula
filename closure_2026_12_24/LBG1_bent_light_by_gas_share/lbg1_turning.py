"""LBG1 side check, reads no light: does the discs' own turning (radio line widths) show the trend when the gas share is the PREDICTED one used for the lenses, not the measured one? python3 -W ignore -B lbg1_turning.py
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
from lbg1_gas import *
P = json.load(open(os.path.join(H, "lbg1_gas.json"))); rng = np.random.default_rng(5); OUT = []
for mass, tilt in (("old", 0.), ("cig", 0.), ("old", .22 / .201)):
    p, t = fitgas("col", mass); f = np.load(os.path.join(E, "gsh1", "fashi.npz")); c = cat(); k = t["fi"]; q = f["sba"][k].astype(float); ci = np.sqrt(np.clip((q * q - .04) / .96, 0, 1)); i = np.degrees(np.arccos(ci)); lm = t["lm"] + tilt * (c["gr"][t["row"]] - .6); h = t["lm"] + t["y"]
    M = np.log10(10 ** lm + 10 ** h); g = h - lm; gp = t["lm"] + t["X"] @ np.array(P[f"col_{mass}"])[:-1] - lm; v = np.log10(f["W"][k] / 2 / np.sin(np.radians(i))); ok = (i > 45) & (i < 80) & np.isfinite(v) & (f["snr"][k] > 10) & (f["eW"][k] < .1 * f["W"][k]) & (M > 9.6) & (M < 11.2)
    # the law on ordinary matter: flat speed to the fourth power goes as M at the edge, plus the nearer pull; a free quadratic in log M stands for it, so only the slope at equal M is read
    for nm, x in (("measured", g), ("predicted", gp)):
        def s(w):
            m = M[ok] - 10.4; B = np.column_stack([np.ones(ok.sum()), m, m * m, x[ok]]); y = v[ok]; r = w.copy()
            for _ in range(6): b = np.linalg.lstsq(B * np.sqrt(r)[:, None], y * np.sqrt(r), rcond=None)[0]; d = y - B @ b; u = 1.4826 * np.median(np.abs(d - np.median(d))); r = w / np.maximum(np.abs(d) / (2 * u), 1.)
            return b[3]
        n = ok.sum(); a = s(np.ones(n)); e = np.std([s(np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(60)]); m = M[ok] - 10.4; B = np.column_stack([np.ones(n), m, m * m]); sx = (x[ok] - B @ np.linalg.lstsq(B, x[ok], rcond=None)[0]).std()
        l = f"star masses {mass}, colour tilt {tilt:.2f}: slope of log speed on {nm} gas share at equal ordinary mass {a:+.3f} +- {e:.3f} (discs {n}, spread of share {sx:.3f})"; print(l, flush=True); OUT.append(l)
open(os.path.join(H, "lbg1_turning.out"), "w").write("\n".join(OUT) + "\n")
