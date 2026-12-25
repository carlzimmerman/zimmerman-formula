"""After the fact: sample A's V sin i from the raw line fit against the one its published W50 gives. No law, no D."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, hbm1_lib as L
LE = {"AGC " + r["AGC"]: r for r in L.vtab(L.os.path.join(L.REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv"))}
pr = np.exp(-.5 * ((L.SG - 8.5) / 1.) ** 2)[None, :, None]; A = L.sample_A(); x = []
def mid(l): p = (np.exp(l) * pr).sum((1, 2)); p /= p.sum(); c = np.cumsum(p); return [np.interp(q, c, L.LU) for q in (.16, .5, .84)]
for r in A:
    a = mid(L.line_like(r["v"], r["f"], r["rms"], r["cz"])); l = LE[r["name"]]; w = float(l["W50"]); b = mid(L.width_like(w, float(l["e_W50"]), L.W50B)); x.append((2 * (a[1] - b[1]), a[2] - a[0], w, r["weak"], r["snc"] / np.sqrt(r["W"])))
x = np.array(x, float); s = x[:, 3] == 0
print("2 log (V sin i from the line / from the published W50): all %+.3f, strong %+.3f, weak %+.3f (n %d, %d, %d)" % (np.median(x[:, 0]), np.median(x[s, 0]), np.median(x[~s, 0]), len(x), s.sum(), (~s).sum()))
for lo, hi in ((0, 35), (35, 50), (50, 80), (80, 400)): k = (x[:, 2] >= lo) & (x[:, 2] < hi); print(f"  W50 {lo}-{hi}: n {k.sum():2d} middle {np.median(x[k,0]):+.3f}, 16-84 % {np.percentile(x[k,0],16):+.2f} {np.percentile(x[k,0],84):+.2f}")
for lo, hi in ((0, 6.5), (6.5, 9), (9, 50)): k = (x[:, 4] >= lo) & (x[:, 4] < hi); print(f"  signal to noise {lo}-{hi}: n {k.sum():2d} middle {np.median(x[k,0]):+.3f}")
