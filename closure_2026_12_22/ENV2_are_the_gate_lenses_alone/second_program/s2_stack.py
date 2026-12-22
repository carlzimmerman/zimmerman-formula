#!/usr/bin/env python3
"""ENV2 second program, step 2: pair sums per lens, no split, nothing printed about the signal of a split.
   s2_stack.py legacy          builds the KiDS-Legacy source file (Z_B 0.1 to 1.2, weight above 0, both hemispheres)
   s2_stack.py JOB i/n         JOB: V8 (whole list, photometric distances, summed per bin and per lens for the lenses with a real redshift), spec, specinj, leg, rand
Information only; no theory loaded."""
from lib2 import *
import time
def legacy():
    f = os.path.join(D, "klg1_kids_legacy", "KiDS_Legacy_NS_unblind_final.fits"); h = fits.open(f, memmap=True); off = h.fileinfo(1)["datLoc"]; n = h[1].header["NAXIS2"]; dt = h[1].columns.dtype.newbyteorder(">"); O = {k: [] for k in ("ra", "dec", "e1", "e2", "w", "zb")}
    with open(f, "rb") as g:
        g.seek(off)
        for i in range(0, n, 300000):
            m = min(300000, n - i); a = np.frombuffer(g.read(m * dt.itemsize), dtype=dt, count=m); k = (a["weight"] > 0) & (a["Z_B"] > 0.1) & (a["Z_B"] <= 1.2001)
            for q, x in (("ra", "RAJ2000"), ("dec", "DECJ2000"), ("e1", "e1"), ("e2", "e2"), ("w", "weight"), ("zb", "Z_B")): O[q].append(a[x][k].astype("f8" if q in ("ra", "dec", "zb") else "f4"))
    S = {k: np.concatenate(v) for k, v in O.items()}; SW = 0.05; S["ra"] %= 360; st = np.floor((S["dec"] + 90) / SW).astype("i4"); o = np.lexsort((S["ra"], st)); zb = np.round(S.pop("zb"), 2); zv, zi = np.unique(zb[o], return_inverse=True)
    np.savez(os.path.join(C, "src_leg.npz"), **{k: v[o] for k, v in S.items()}, zi=zi.astype("i4"), zv=zv, start=np.searchsorted(st[o], np.arange(int(180 / SW) + 2)).astype("i8"), SW=SW); print("Legacy sources", n, "kept", len(o), "Z_B values", len(zv))
def srccheck():
    """the cached source file (a reordered copy made by NWT30) against the raw catalogue, 200,000 rows"""
    f = os.path.join(D, "KiDS_DR4.1_SOM_gold_WL_cat.fits"); h = fits.open(f, memmap=True); off = h.fileinfo(1)["datLoc"]; n = h[1].header["NAXIS2"]; dt = h[1].columns.dtype.newbyteorder(">"); S = sources()
    with open(f, "rb") as g: g.seek(off + dt.itemsize * 9000000); a = np.frombuffer(g.read(200000 * dt.itemsize), dtype=dt)
    s, j = cKDTree(uv(S["ra"], S["dec"])).query(uv(a["RAJ2000"].astype("f8"), a["DECJ2000"].astype("f8"))); ok = (abs(S["e1"][j] - a["e1"]) < 1e-6) & (abs(S["e2"][j] - a["e2"]) < 1e-6) & (abs(S["w"][j] - a["weight"]) < 1e-4) & (abs(S["zv"][S["zi"][j]] - a["Z_B"]) < 1e-6); print("source file rows", len(S["ra"]), "raw rows", n, "share of 200,000 raw rows found with the same shape, weight and Z_B:", ok.mean())
if sys.argv[1] in ("legacy", "srccheck"): globals()[sys.argv[1]](); sys.exit()
job, part = sys.argv[1], sys.argv[2]; i, n = map(int, part.split("/")); t0 = time.time(); c = catalogue(); s = np.load(os.path.join(C, "sel.npz")); row = s["row"]; S = sources("legacy" if job == "leg" else "K1000")
if job == "V8":
    r = np.where((c["V8"] == 1) & (bins(c["lm"]) >= 0))[0][i::n]; b = bins(c["lm"])[r]; o = np.zeros((4, 15, 4)); m = np.zeros(4)
    for a in range(0, len(r), 5000): q = r[a:a + 5000]; x = perpos(S, c["ra"][q], c["dec"][q], c["zp"][q]).astype("f8"); np.add.at(o, b[a:a + 5000], x); m += np.bincount(b[a:a + 5000], minlength=4)
    np.savez(os.path.join(C, f"V8_{i}.npz"), o=o, n=m)
elif job in ("spec", "specinj", "leg", "phot"): r = row[i::n]; np.save(os.path.join(C, f"{job}_{i}of{n}.npy"), perpos(S, c["ra"][r], c["dec"][r], c["zp"][r] if job == "phot" else c["zs"][r], inj=40.0 if job == "specinj" else 0.0))
elif job == "rand":                                                       # points of a lens summed over its 30
    r = np.arange(len(row))[i::n]; X = s["rand"][r]; o = np.zeros((len(r), 15, 4))
    for k in range(X.shape[1]): o += perpos(S, X[:, k, 0], X[:, k, 1], c["zs"][row[r]])
    np.save(os.path.join(C, f"rand_{i}of{n}.npy"), o.astype("f4"))
print(job, part, f"done, {time.time() - t0:.0f} s", flush=True)
