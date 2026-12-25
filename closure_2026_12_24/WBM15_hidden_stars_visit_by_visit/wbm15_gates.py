#!/usr/bin/env python3
"""WBM15, gates G1 to G3 (before any bend is counted).   python3 -B wbm15_gates.py"""
from wbm15_find import *
F = dict(np.load(os.path.join(OUT, "found.npz"))); P = dict(np.load(os.path.join(OUT, "plan.npz"))); S = np.load(os.path.join(ROOT, "_external_data/wbm11/stars.npz")); at = P["at"]; have = (at >= 0).all(1); b, u = F["bin"], F["used"]
if __name__ == "__main__":
    d = []
    for j, n in enumerate("12"):
        k = at[:, j] >= 0; i = at[k, j]; z = [np.abs(F[a][i] - S["U|%s%s" % (c, n)][k]) / S["U|%s_error%s" % (c, n)][k] for a, c in (("mua", "pmra"), ("mud", "pmdec"), ("plx", "parallax"))]; d.append(np.stack(z, 1))
    d = np.concatenate(d); g1 = np.nanmedian(d, 0); print("G1 middle difference from Gaia's own motion (two parts) and parallax, in its errors: %s; 95 per cent below %s  %s" % (g1.round(3), np.nanpercentile(d, 95, 0).round(2), "PASS" if g1[:2].max() < .5 else "FAIL"))
    K = level(F, b, u); C = chance(F, b, u); ok = K["kD1"].min() > .8 and K["kD1"].max() < 3 and C[:, 0].max() <= .005; print("G2 noise factors of the bend, bright to faint:", K["kD1"].round(2), "of the change of bend:", K["kD2"].round(2)); print("   sign turns, share of stars over 13.8 by brightness:", C[:, 0].round(4), " mean %.4f; over 20 %.5f, 30 %.6f  %s" % (*C[:, :3].mean(0), "PASS" if ok else "FAIL"))
    print("   extra error a visit, by brightness (mas):", [round(float(np.nanmedian(F["x"][u & (b == i)])), 3) for i in range(10)], "; planned from the catalogue's errors:", [round(float(np.nanmedian(P["x"][u & (b == i)])), 3) for i in range(10)])
    q = [at[have][:, j] for j in (0, 1)]; e = lambda i: np.sqrt((F["Caa"][i] + F["Cdd"][i]) / 2 * K["kD1"][b[i]]); w = [np.stack([F["ga"][i], F["gd"][i]], 1) / e(i)[:, None] for i in q]; o = (np.hypot(*w[0].T) < 4) & (np.hypot(*w[1].T) < 4); z = (w[0] * w[1])[o]; m = z.sum(1) / 2; er = m.std() / np.sqrt(len(m)); print("G3 bends of the two stars of a pair alike: %.4f +- %.4f; the two directions apart: %s +- %.4f  %s" % (m.mean(), er, z.mean(0).round(4), z[:, 0].std() / np.sqrt(len(m)), "PASS" if abs(m.mean()) < 3 * er else "FAIL: SHARED"))
    br = np.maximum(F["mag"][q[0]], F["mag"][q[1]])[o]; print("   by the fainter star's brightness (five parts):", [("%.3f +- %.3f" % (m[k].mean(), m[k].std() / np.sqrt(k.sum()))) for k in (np.digitize(br, np.quantile(br, [.2, .4, .6, .8])) == i for i in range(5))])
