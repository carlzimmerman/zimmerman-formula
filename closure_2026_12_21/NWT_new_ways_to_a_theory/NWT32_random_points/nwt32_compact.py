#!/usr/bin/env python3
"""NWT32: write the Legacy catalogue (Z_B up to 1.2) sorted into cells as plain arrays, column by column, so that the counter can map them from disk and
stay below the memory limit. Same columns as Src in nwt32_lib.py, without the rotated and PSF columns. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from nwt32_lib import *
import gc
D_ = os.path.join(C, "L"); os.makedirs(D_, exist_ok=True); z = np.load(os.path.join(C, "src_L.npz"))          # made by nwt32_prep.py L; delete it afterwards
keep = z["zb"] <= 1200; n = int(keep.sum()); H = 0.1 * D2R
def put(k, a): np.save(os.path.join(D_, k + ".npy"), a)
dec = z["dec"][keep] / 1e7 * D2R; dec0 = dec.min() - 1e-6; row = ((dec - dec0) / H).astype("i4"); nrow = int(row.max()) + 1; wrow = H / np.cos(dec0 + (np.arange(nrow) + 0.5) * H); ncol = np.ceil(2 * np.pi / wrow).astype("i4"); off = np.concatenate([[0], np.cumsum(ncol)[:-1]]).astype("i8")
ra = shift(z["ra"][keep] / 1e7) * D2R; cid = off[row].astype("i4") + (ra / wrow[row]).astype("i4"); del row; o = np.argsort(cid, kind="stable").astype("i4"); cell = np.concatenate([[0], np.cumsum(np.bincount(cid, minlength=int(ncol.sum())))]).astype("i8"); del cid
put("ra", ra[o]); del ra; dec = dec[o]; put("dec", dec); put("cd", np.cos(dec).astype("f4")); del dec; gc.collect()
w = z["w"][keep][o]; put("w", w); zb = (z["zb"][keep][o] / 1e3).astype("f4"); put("zb", zb); tb = tomo(zb).astype("u1"); put("tb", tb); del zb; g = z["tile"][keep][o].astype("i4") * 5 + tb; W = np.bincount(g, w); np.savez(os.path.join(D_, "meta.npz"), dec0=dec0, nrow=nrow, wrow=wrow, ncol=ncol, rowoff=off, cell=cell, n=n, h=H)
E = np.lib.format.open_memmap(os.path.join(D_, "e.npy"), "w+", "f4", (n, 4)); a = z["e"]; e1 = a[:, 0][keep][o]; e2 = -a[:, 1][keep][o]; del a; gc.collect()
for i, e in enumerate((e1, e2)): E[:, i] = e; m = np.bincount(g, w * e) / np.maximum(W, 1e-30); E[:, 2 + i] = e - m[g].astype("f4")
E.flush(); print(n, "sources written")
