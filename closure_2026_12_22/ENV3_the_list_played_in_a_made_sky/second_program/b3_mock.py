#!/usr/bin/env python3
"""Step 4: the made sky. Light cones through the box (three viewing directions, each length of box moved sideways at random), galaxies kept as often as real ones of like mass and redshift are brighter than r 20,
photometric errors drawn from real galaxies of like mass and redshift, the list's rule played on the result. b3_mock.py AXIS -> scratch cone_AXIS.npz. Counts only, no light bending."""
from b3lib import *; from scipy.spatial import cKDTree; import time
NC = 8; LB = 250 / HB; ZMAX = .56
def cones(ax, nc=NC):
    B = np.load(os.path.join(W, "box.npz")); C = np.load(os.path.join(W, "counts.npz")); rng = np.random.default_rng(500 + ax); T = [i for i in range(3) if i != ax]; p = B["p"] / HB; v = B["v"][:, ax]; lm = B["lm"]; cmax = chi(ZMAX); tan = .5 * LB / cmax * .999; out = []
    from scipy.interpolate import RegularGridInterpolator as RI
    comp = RI((C["Mc"], np.r_[C["Zc"], .65]), np.c_[C["C"], .5 * C["C"][:, -1]], bounds_error=False, fill_value=None); g = (C["dzs"] > .03); tree = cKDTree(np.c_[C["dlt"][g] / .1, C["dzs"][g] / .01]); dz = C["dz"][g]
    for k in range(nc):
        off = rng.uniform(0, LB); parts = []
        for i in range(-1, int(cmax / LB) + 2):
            s = rng.uniform(0, LB, 2); c = p[:, ax] + off + i * LB; q = np.where((c > chi(.04)) & (c < cmax))[0]
            if not len(q): continue
            xy = (p[q][:, T] + s) % LB - LB / 2; w = (np.abs(xy) < tan * c[q][:, None]).all(1); parts.append(np.c_[q[w], xy[w], c[q[w]]])
        a = np.concatenate(parts); j = a[:, 0].astype(int); r = np.sqrt((a[:, 1:] ** 2).sum(1)); zs = zof(r); zs = zs + v[j] / 2.998e5 * (1 + zs); m = lm[j]; keep = rng.random(len(j)) < np.clip(comp(np.c_[np.clip(m, 8.55, 12.1), np.clip(zs, .0625, .65)]), 0, 1); a, j, r, zs, m = a[keep], j[keep], r[keep], zs[keep], m[keep]
        nn = tree.query(np.c_[m / .1, zs / .01], k=24)[1]; e = dz[nn[np.arange(len(j)), rng.integers(0, 24, len(j))]]; zp = zs + e * (1 + zs); ok = (zp > .005) & (zp < .5); a, j, r, zs, m, zp = a[ok], j[ok], r[ok], zs[ok], m[ok], zp[ok]
        mp = m + 2 * np.log10(chi(zp) * (1 + zp) / (chi(zs) * (1 + zs))); u = a[:, 1:] / r[:, None]; X = u * DA(zp)[:, None]; ed = np.abs(a[:, 1:3] / a[:, 3:]).max(1); lens = (zp > .1) & (mp >= 8.5) & (mp < 11) & (ed < tan - 3 / DA(zp)); bad = np.zeros(len(j), bool)
        pr = cKDTree(X).query_pairs(3., output_type="ndarray")
        for s, t in ((0, 1), (1, 0)): x, y = pr[:, s], pr[:, t]; bad[x[mp[y] > mp[x] - 1]] = True
        area = ((2 * np.maximum(tan - 3 / DA(np.linspace(.1, .5, 9)), 0)) ** 2 * 3282.8); out.append(np.c_[j, zs, zp, mp, ~bad, np.full(len(j), ax * nc + k)][lens]); print(ax, k, "galaxies", len(j), "per square degree %.0f" % (len(j) / ((2 * tan) ** 2 * 3282.8)), "lenses", lens.sum(), "pass", (~bad[lens]).mean().round(3), "useful area at z .1, .3, .5", fm(area[[0, 4, 8]], 0), flush=True)
    return np.concatenate(out)
if __name__ == "__main__":
    ax = int(sys.argv[1]); o = cones(ax); np.save(os.path.join(W, f"cone_{ax}.npy"), o)
