#!/usr/bin/env python3
"""Step 3: own stack of ALL unmasked KiDS-bright galaxies (0.1 < z < 0.5, star mass 8.5 to 11 on the list's scale) in the list's rings, with the list's own members kept apart, in 52 sky patches (method F: calibrated n(z) of each
source's own bin, Z_B > z + 0.2, no random points taken off; the shear correction by bin). Also random points (information). b3_sky.py part n [rand] -> scratch sky_part.npz"""
from b3lib import *; from astropy.io import fits; import time
def lenses():
    L = np.load(os.path.join(NWT, "NWT30_two_stacks", "cache", "lens.npz")); z = L["z"]; lm = L["mbest"] + L["fs8"] + .056; mk = np.array(fits.getdata(os.path.join(LRD, "KiDS_DR4_brightsample.fits"), 1)["masked"]) != 0
    c = np.where(np.isfinite(lm) & ~mk & (z > .1) & (z < .5) & (lm >= 8.5) & (lm < 11))[0]; iso = np.zeros(len(z), bool); iso[L["row_V8"]] = True; ra, dec = L["ra"][c] % 360, L["dec"][c]; return ra, dec, z[c], lm[c], iso[c]
def patches(ra, dec, ref=None):
    r0, d0 = (ra, dec) if ref is None else ref; o = np.zeros(len(ra), int)
    for h, (n0, n) in enumerate(((d0 > -15, dec > -15), (d0 <= -15, dec <= -15))):
        f = lambda a: (a + 60) % 360 if h else a
        e = np.percentile(f(r0[n0]), np.linspace(0, 100, 14))[1:-1]; k0 = np.searchsorted(e, f(r0[n0])); k = np.searchsorted(e, f(ra[n])); md = np.array([np.median(d0[n0][k0 == i]) for i in range(13)]); o[n] = h * 26 + 2 * k + (dec[n] > md[k])
    return o
if __name__ == "__main__":
    part, n = int(sys.argv[1]), int(sys.argv[2]); rnd = sys.argv[3:] == ["rand"]; t0 = time.time(); S = np.load(os.path.join(NWT, "NWT30_two_stacks", "cache", "src.npz")); s = {k: np.ascontiguousarray(S[k]) for k in ("ra", "dec", "e1", "e2", "w", "zi", "start", "zv")}
    ra, dec, z, lm, iso = lenses(); b = mbin(lm); pt = patches(ra, dec)
    if rnd:                                                                      # uniform over the footprint: a source within half an arcminute
        from scipy.spatial import cKDTree; rng = np.random.default_rng(77); m = 6000000; a = np.where(rng.random(m) < .5, rng.uniform(128, 239.5, m), rng.uniform(-31, 54.5, m)) ; no = a > 100; d = np.where(no, rng.uniform(-4.2, 3.2, m), rng.uniform(-36, -26.5, m)); keep = rng.random(m) < np.cos(np.radians(d)); a, d = a[keep] % 360, d[keep]
        uv = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1); ok = np.isfinite(cKDTree(uv(s["ra"][::3], s["dec"][::3])).query(uv(a, d), distance_upper_bound=np.radians(.5 / 60))[0]); a, d = a[ok][:800000], d[ok][:800000]
        i = rng.integers(0, len(z), len(a)); pt = patches(a, d, (ra, dec)); ra, dec, z, lm, iso, b = a, d, z[i], lm[i], iso[i], b[i]; print("random points", len(a), ok.mean(), flush=True)
    grp = (b * 2 + iso) * 52 + pt; q = np.arange(len(ra))[part::n]; zm, p = sources(); tb = tomo(s["zv"]); out = np.zeros((8 * 52, 5, 15)); lib = cc("b3_stack"); re = np.ascontiguousarray(RE)
    for i in range(0, len(q), 5000):
        g = q[i:i + 5000]; k = np.ascontiguousarray(kbin(z[g], zm, p)[:, tb] * (s["zv"][None] > z[g][:, None] + .2)); a = [np.ascontiguousarray(x, "f8") for x in (ra[g], dec[g], DA(z[g]))]; gr = np.ascontiguousarray(grp[g], "i4"); m = np.ascontiguousarray(MB[tb])
        lib.stack(ctypes.c_int64(len(g)), *map(ptr, a), ptr(gr), len(tb), ptr(k), ptr(m), ptr(s["start"]), ctypes.c_double(float(S["SW"])), ptr(s["ra"]), ptr(s["dec"]), ptr(s["e1"]), ptr(s["e2"]), ptr(s["w"]), ptr(s["zi"]), ptr(re), ptr(out))
        if i % 50000 == 0: print(part, i, len(q), f"{time.time()-t0:.0f} s", flush=True)
    np.savez(os.path.join(W, f"sky{'_rand' if rnd else ''}_{part}.npz"), out=out.reshape(4, 2, 52, 5, 15), n=np.bincount(grp[q], minlength=416).reshape(4, 2, 52))
