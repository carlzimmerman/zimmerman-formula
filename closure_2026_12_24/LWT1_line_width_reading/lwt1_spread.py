"""LWT1, after both programs: is the narrower spread of star masses edge-on made by dust, or by which discs count as edge-on?  Dust hardly touches 3.4 micron light and does not touch line widths at all.
python3 -B lwt1_spread.py     Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, numpy as np, lwt1_lib as L
L10 = np.log10; T = L.table(); T = L.cut(T, (T["comp"] == 0) & (T["snr"] * np.sqrt(T["W"]) > 320)); b = np.digitize(T["inc"], L.TB) - 1; g = T["mg"] - 9.8; R = {}; out = []
def say(s): print(s); out.append(s)
def spread(y, k):
    k = k & np.isfinite(y); P = np.stack([np.ones(k.sum()), g[k], g[k] ** 2], 1); w = np.ones(k.sum())
    for _ in range(30): p = np.linalg.solve((P.T * w) @ P, (P.T * w) @ y[k]); r = y[k] - P @ p; s = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
    return s, np.percentile(r, 5), np.percentile(r, 95)
rng = np.random.default_rng(4); lt = L10(np.clip(T["sersic"], .5, 6)); say("spread at one hydrogen mass by tilt, discs so bright in hydrogen that the signal cut passes them at any width: robust sigma (5th, 95th percentile)")
for lab, y in (("star mass, r light", T["ms"]), ("star mass, z light", T["mz"]), ("star mass, W1 light", T["mw"]), ("width over 2 sin tilt", L10(T["W"] / 2 / np.sin(np.radians(T["inc"])))), ("colour g - r", T["gr"])):
    v = []
    for q in range(5):
        k = b == q; s = spread(y, k); i = np.flatnonzero(k); e = np.std([spread(y[j := rng.choice(i, len(i))], np.ones(len(i), bool))[0] if False else 0 for _ in range(1)]); v.append((*s, s[0] / np.sqrt(2 * k.sum()) * 1.2, int(k.sum())))
    R[lab] = v; say(f"  {lab:24s}" + "; ".join(f"{a}: {s:.3f} +- {e:.3f} ({lo:+.2f}, {hi:+.2f})" for a, (s, lo, hi, e, n) in zip(("30-45", "45-60", "60-70", "70-80", "80-90"), v)))
say("  discs in each: " + " ".join(str(v[4]) for v in R["star mass, r light"]))
say("share of discs with a steep light profile (Sersic index over 2) by tilt: " + " ".join(f"{(T['sersic'][b == q] > 2).mean():.3f}" for q in range(5)) + "; their share among star-rich discs (0.4 dex over the usual star mass): " + " ".join(f"{(T['sersic'][(b == q) & (T['x'] < -.4)] > 2).mean():.3f}" for q in range(5)))
say("share of star-rich discs (x below -0.4) by tilt: " + " ".join(f"{(T['x'][b == q] < -.4).mean():.3f}" for q in range(5)) + "; of gas-rich ones (x over 0.4): " + " ".join(f"{(T['x'][b == q] > .4).mean():.3f}" for q in range(5)))
json.dump(R, open("lwt1_spread.json", "w"), indent=1, default=float); open("lwt1_spread.out", "w").write("\n".join(out) + "\nLWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
