"""Step 2: how light a galaxy each survey still sees, by redshift (Pozzetti's way: scale the star mass of galaxies near the limit to the limit)."""
from lib import *
from astropy.io import fits
P = Log("s2"); D = np.load(os.path.join(CACHE, "desi.npz")); S = np.load(os.path.join(CACHE, "sdss.npz"))
with fits.open(F_DESI, memmap=True) as h: fl = np.array(h[1].data["Z_ASSIGNED_FLAG"])
v, n = np.unique(fl[fl < 1], return_counts=True); P("flags below 1:", dict(zip(v.tolist(), n.tolist())))
P("DESI apparent r: percentiles 50 99 100", np.percentile(D["ap"][D["f0"]], [50, 99, 100]))
z, ap, lm = D["z"], D["ap"], D["lm"]; k0 = D["f0"] & (lm > 6); zc = np.r_[.0225, np.arange(.03, .2, .01)]; out = {}
P("DESI, r < 19.5: star mass at the limit; percentiles 50, 90, 95 of all galaxies, 50 and 95 of red ones")
L = []
for x in zc:
    k = k0 & (np.abs(z - x) < .005) & (ap > 18.7) & (ap < 19.5); ml = lm + .4*(ap - 19.5); r = k & D["red"]; L.append(np.r_[np.percentile(ml[k], [50, 90, 95]), np.percentile(ml[r], [50, 95])]); P("  z %.3f: " % x + " ".join("%.2f" % y for y in L[-1]), k.sum(), r.sum())
out["desi"] = np.array(L)
# SDSS r magnitudes are not in the Wisconsin file: take DESI's r for matched ones to find the limit in star mass (17.77 Petrosian in SDSS; DESI r differs by a few hundredths)
idx = np.flatnonzero(np.isfinite(D["mw"])); from scipy.spatial import cKDTree
T = cKDTree(unit(D["ra"][idx], D["de"][idx])); dd, j = T.query(unit(S["ra"], S["de"]), distance_upper_bound=chord(1.5)); g = np.isfinite(dd); a = np.full(len(g), np.nan); a[g] = ap[idx[j[g]]]
P("SDSS main sample with DESI r:", g.sum(), "; r percentiles 50 90 95 98", np.nanpercentile(a, [50, 90, 95, 98]))
hh, e = np.histogram(a[g], np.arange(17, 18.2, .1)); P("counts by r from 17.0 in 0.1:", hh)
L = []
for x in zc:
    k = g & (np.abs(S["z"] - x) < .005) & (a > 16.9) & (a < 17.75); ml = S["lm"] + .4*(a - 17.75); r = k & S["red"]
    if r.sum() < 30: L.append(np.full(5, np.nan)); continue
    L.append(np.r_[np.percentile(ml[k], [50, 90, 95]), np.percentile(ml[r], [50, 95])]); P("  SDSS z %.3f: " % x + " ".join("%.2f" % y for y in L[-1]), k.sum(), r.sum())
out["sdss"] = np.array(L); np.savez(os.path.join(CACHE, "depth.npz"), zc=zc, **out)
