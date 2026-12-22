#!/usr/bin/env python3
"""ENV2 second program, step 4c: where do lenses lack a DESI redshift? Shares with a redshift by the number of KiDS-bright galaxies round them and by brightness; the pull of both kinds at like crowding. No company is read."""
from est2 import *
T = template(); r = np.where((c["V8"] == 1) & (bins(c["lm"]) >= 0))[0]; X = np.load(os.path.join(C, "V8perlens.npy"), mmap_mode="r"); ra, dec = c["ra"][r], c["dec"][r]; k = (dec > -4) & (dec < 3) & (ra > 128.5) & (ra < 237.5); r = r[k]; X = np.array(X[np.where(k)[0]], "f8"); b = bins(c["lm"][r]); ok = np.isfinite(c["zs"][r]); U = uv(c["ra"][r], c["dec"][r])
st = (c["dec"] > -5) & (c["dec"] < 4) & (c["ra"] > 127) & (c["ra"] < 239); A = cKDTree(uv(c["ra"][st], c["dec"][st])); I = np.where(st)[0]; has = np.isfinite(c["zs"])[I]; HT = cKDTree(uv(c["ra"][I[has]], c["dec"][I[has]]))
def lev(nm, m):
    o = np.array([X[m & (b == q)].sum(0) for q in range(4)]); o[..., 3] = np.where(o[..., 2] > 0, o[..., 3], 1e90); o[..., 2] = np.where(o[..., 2] > 0, o[..., 2], 1e10); d = o[..., 0] / o[..., 2]; v = o[..., 3] / o[..., 2] ** 2; t = [((T[:, i] * d[:, i] / v[:, i]).sum() / (T[:, i] ** 2 / v[:, i]).sum(), (T[:, i] ** 2 / v[:, i]).sum() ** -.5) for i in RI.values()]; print(f"  {nm:50s} {m.sum():7,}  " + "  ".join(f"{a:.3f}+-{e:.3f}" for a, e in t), flush=True)
for am in (3, 10):
    n = A.query_ball_point(U, am * 60 * AS, return_length=True) - 1; nh = HT.query_ball_point(U, am * 60 * AS, return_length=True) - ok; loc = nh / np.maximum(n, 1); q = np.quantile(n, [0, .2, .4, .6, .8, 1]); print(f"KiDS-bright galaxies within {am} arcmin, fifths {q}"); f = np.clip(np.searchsorted(q, n, side="right") - 1, 0, 4)
    print("  share with a redshift", " ".join(f"{ok[f == x].mean():.3f}" for x in range(5)), "| mean number round lenses with / without", f"{n[ok].mean():.2f} / {n[~ok].mean():.2f}", "| share of the others within that circle with a redshift, with / without", f"{loc[ok & (n > 0)].mean():.3f} / {loc[~ok & (n > 0)].mean():.3f}")
    for x in range(5): lev(f"fifth {x + 1}, with a redshift", ok & (f == x)); lev(f"fifth {x + 1}, without", ~ok & (f == x))
print("by brightness r"); rr = c["r"][r]
for a, z in ((15, 18.5), (18.5, 19.5), (19.5, 20.1)): m = (rr >= a) & (rr < z); print(f"  r {a}-{z}: share with a redshift {ok[m].mean():.3f}"); lev("with", m & ok); lev("without", m & ~ok)
n3, n10 = (A.query_ball_point(U, am * 60 * AS, return_length=True) - 1 for am in (3, 10)); g = lambda v: np.clip(np.searchsorted(np.quantile(v, [.2, .4, .6, .8]), v), 0, 4); cl = g(n3) * 15 + g(n10) * 3 + np.clip(np.searchsorted([18.5, 19.5], rr), 0, 2); p = np.bincount(cl, weights=ok, minlength=75) / np.maximum(np.bincount(cl, minlength=75), 1); full = np.ones(len(c["zs"])); full[r] = 1 / np.maximum(p[cl], .05); np.save(os.path.join(C, "iw.npy"), full[row])
w3 = full[r]; X0 = X; X = X0 * w3[:, None, None]; X[..., 3] *= w3[:, None]; lev("with a redshift, weighted by 1/chance", ok); X = X0; lev("with a redshift, plain", ok); lev("all", ok | ~ok)
print("by star mass bin"); [(lev(f"bin {x + 1} with", ok & (b == x)), lev(f"bin {x + 1} without", ~ok & (b == x))) for x in range(4)]
