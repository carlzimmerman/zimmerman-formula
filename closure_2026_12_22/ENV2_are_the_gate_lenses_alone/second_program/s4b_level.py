#!/usr/bin/env python3
"""ENV2 second program, step 4b: why is the level of the lenses with a real redshift below that of the whole list? No company is read. Levels in units of the smooth V8 stack, counted errors, no random points."""
from est2 import *
T = template(); S = sources(); f = os.path.join(C, "V8perlens.npy"); r = np.where((c["V8"] == 1) & (bins(c["lm"]) >= 0))[0]
if not os.path.exists(f): np.save(f, np.concatenate([perpos(S, c["ra"][q], c["dec"][q], c["zp"][q]) for q in np.array_split(r, 60)]))
X = np.load(f).astype("f8"); b = bins(c["lm"][r])
def lev(nm, m, X=X, b=b):
    o = np.array([X[m & (b == k)].sum(0) for k in range(4)]); o[..., 3] = np.where(o[..., 2] > 0, o[..., 3], 1e90); o[..., 2] = np.where(o[..., 2] > 0, o[..., 2], 1e10); d = o[..., 0] / o[..., 2]; v = o[..., 3] / o[..., 2] ** 2; t = [((T[:, i] * d[:, i] / v[:, i]).sum() / (T[:, i] ** 2 / v[:, i]).sum(), (T[:, i] ** 2 / v[:, i]).sum() ** -.5) for i in RI.values()]; print(f"{nm:60s} {m.sum():7,}  " + "  ".join(f"{a:.3f}+-{e:.3f}" for a, e in t), flush=True)
ra, dec, z, zs = c["ra"][r], c["dec"][r], c["zp"][r], c["zs"][r]; N = dec > -10; st = N & (dec > -4) & (dec < 3) & (ra > 128.5) & (ra < 237.5); ok = np.isfinite(zs); g = ok & (zs > .05) & (zs < .5)
lev("whole V8", N | ~N); lev("south", ~N); lev("north", N); lev("north, real redshift", st & g); lev("north, no real redshift", st & ~ok);
Z = np.full(len(r), 99.); Z[N] = cKDTree(uv(c["ra"][np.isfinite(c["zs"])], c["dec"][np.isfinite(c["zs"])])).query(uv(ra[N], dec[N]), distance_upper_bound=400 * AS)[0] / AS / 60; lev("north, no real redshift, none within 5 arcmin (no DESI)", N & (Z > 5)); lev("north, no real redshift, inside DESI", st & ~ok & (Z < 5))
for a, e in ((128, 142), (142, 180), (180, 210), (210, 240)): lev(f"  north RA {a}-{e}", N & (ra >= a) & (ra < e)); lev(f"    with a real redshift", st & g & (ra >= a) & (ra < e))
P_ = per("phot"); Q = per("spec"); w = np.where(c["V8"][row] == 1, bins(c["lm"][row]), -1); lev("lenses to split, photometric distances", w >= 0, P_, w); lev("lenses to split, real distances", w >= 0, Q, w); e = abs(c["zp"][row] - c["zs"][row]) / (1 + c["zs"][row]); lev("   redshift right within 0.05", (w >= 0) & (e < .05), Q, w); lev("   wrong", (w >= 0) & (e > .05), Q, w)
R4 = per("rand", 4); lev("their random points", w >= 0, R4, w)
