# POST HOC information only (not a word): A1 mixture where it passes its screen; for the three clusters where A1's
# mixture swapped labels (NGC 104, 5139, 6752; f 0.03-0.08) the frozen single-Gaussian value, which passed the same
# sigma0 screen (x1.02, 0.86, 0.85). Same WLS, same words printed for orientation only. Adopts nothing.
import json, math, numpy as np
a1 = json.load(open("gfc1_a1.json"))["clusters"]; fr = json.load(open("gfc1_results.json"))["clusters"]
rows = dict(a1)
for n in ("NGC 104", "NGC 5139", "NGC 6752"): rows[n] = fr[n]
names = list(rows); x = {ft: np.array([rows[n]["x" + ft] for n in names]) for ft in ("can", "alt")}
y = np.array([rows[n]["y"] for n in names]); w = 1 / np.array([rows[n]["err"] for n in names]) ** 2
print(f"union N {len(names)}; predicted > 4 %: {sum(x['can'] > math.log(1.04))}, < 2 %: {sum(x['can'] < math.log(1.02))}")
for ft in ("can", "alt"):
    X = np.stack([np.ones_like(y), x[ft]], 1); C = np.linalg.inv(X.T @ (w[:, None] * X)); a, b = C @ (X.T @ (w * y))
    sb = math.sqrt(C[1, 1]); chi2 = float(np.sum(w * (y - a - b * x[ft]) ** 2))
    print(f"[{ft}] b {b:+.3f} +- {sb:.3f} (from 1: {(1-b)/sb:.1f} sigma; from 0: {b/sb:+.1f}), a {a:+.4f}, chi2 {chi2:.1f}/{len(y)-2}, "
          f"b +- sb*sqrt(chi2/dof) {sb*math.sqrt(chi2/(len(y)-2)):.3f}")
print(f"weighted mean y {np.sum(w*y)/w.sum():+.4f} +- {w.sum()**-0.5:.4f}")
print("Information only: two membership methods chosen after seeing which one failed where. No word.")
