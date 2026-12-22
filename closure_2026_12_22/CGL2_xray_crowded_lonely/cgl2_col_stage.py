#!/usr/bin/env python3
"""CGL2 addendum A2, step 1: photons by band at the crowded and lonely red galaxies, at the same 20 empty places each and at the known clusters. Prints empty-sky numbers only. -> _external_data/cgl2/colour.npz (outside git), cgl2_col_stage.out"""
from cgl2_stage import *; import logging, warnings; logging.disable(50); warnings.simplefilter("ignore"); BANDS = ((600, 1000), (1000, 1500), (1500, 2300))
def jobc(a):
    from astropy.io import fits; from scipy.spatial import cKDTree; q, r, d, th = a; c = unit(r, d); o = np.zeros((len(r), th.shape[1], 3), "i4")
    with fits.open(paths(q)[0], memmap=False) as h: e = h["EVENTS"].data; v = unit(np.array(e["RA"], float), np.array(e["DEC"], float)); pi = np.array(e["PI"], float)
    for b, (lo, hi) in enumerate(BANDS):
        t = cKDTree(v[(pi >= lo) & (pi < hi)]); n = np.stack([t.query_ball_point(c, 2 * np.sin(np.radians(th[:, i]) / 2), return_length=True) for i in range(th.shape[1])], 1); o[:, :, b] = np.diff(np.c_[np.zeros(len(r), int), n], axis=1)
    return o
if __name__ == "__main__":
    D = np.load(os.path.join(W2, "counts.npz")); Q = np.load(os.path.join(REPO, "_external_data", "rgx1", "lens.npz")); u = D["use"]; k = np.flatnonzero((Q["ur"][u] > 2.2) & (Q["mid"][u] >= 10.9) & (Q["mid"][u] < 11.3)); n = len(k); th = np.degrees(RK[1:3] / DA(Q["z"][u][k])[:, None])
    from astropy.io import fits; c = fits.getdata(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"), 1)[D["ks"]]
    a = np.r_[Q["ra"][u][k], D["ea"][k].ravel()]; d = np.r_[Q["dec"][u][k], D["ed"][k].ravel()]; t = np.r_[th, np.repeat(th, NE, 0)]; b, s = near(a, d); o = np.argsort(b, kind="stable"); g = [x for x in np.split(o, np.flatnonzero(np.diff(b[o])) + 1)]; O = np.zeros((len(a), 2, 3), "i4"); ka, kd = np.array(c["RA"], float), np.array(c["DEC"], float); kb = near(ka, kd)[0]; kO = np.zeros((len(ka), 3, 3), "i4"); kg = [np.flatnonzero(kb == j) for j in np.unique(kb)]
    with ProcessPoolExecutor(5) as ex:
        for x, v in zip(g, ex.map(jobc, [(TILES[b[x[0]]], a[x], d[x], t[x]) for x in g])): O[x] = v
        for x, v in zip(kg, ex.map(jobc, [(TILES[kb[x[0]]], ka[x], kd[x], D["kth"][x]) for x in kg])): kO[x] = v
    eO = O[n:].reshape(n, NE, 2, 3); w = float(D["eC"][k][:, :, 0].sum()); ln = f"red galaxies {n:,}, empty places {n * NE:,}; photons of the empty circles by band {eO[:, :, 0].sum((0, 1)).tolist()}, sum over the main run's {eO[:, :, 0].sum() / w:.5f}"; print(ln); np.savez(os.path.join(W2, "colour.npz"), k=k, O=O[:n], eO=eO, kO=kO); open(os.path.join(HERE, "cgl2_col_stage.out"), "w").write(ln + "\n")
