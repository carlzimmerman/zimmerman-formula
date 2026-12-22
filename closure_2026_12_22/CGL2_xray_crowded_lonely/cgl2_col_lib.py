"""CGL2 addendum A2: the colour of the light. Counts in three bands (0.6 to 1.0, 1.0 to 1.5, 1.5 to 2.3 keV) from gas or a power law, through the camera's own redistribution. Adopts nothing."""
from cgl2_lib import *; BANDS = ((.6, 1.0), (1.0, 1.5), (1.5, 2.3)); _p = os.path.join(W2, "fold_col.npz")
if not os.path.exists(_p):
    from astropy.io import fits
    with tarfile.open(glob.glob(os.path.join(RAW, "erass1_dr1_sourceproducts", "*.tar.xz"))[0]) as t: r = fits.open(io.BytesIO(t.extractfile([m for m in t.getmembers() if m.isfile() and "_020_RMF_" in m.name][0]).read()))
    e = r["EBOUNDS"].data; ch = np.array(e["CHANNEL"]); mid_ = (np.array(e["E_MIN"]) + np.array(e["E_MAX"])) / 2; m = r["MATRIX"].data; Em = (np.array(m["ENERG_LO"]) + np.array(m["ENERG_HI"])) / 2; PB = np.zeros((3, len(m)))
    for b, (lo, hi) in enumerate(BANDS):
        on = np.zeros(ch.max() + 2); on[ch[(mid_ >= lo) & (mid_ < hi)]] = 1
        for i, x in enumerate(m):
            k = 0
            for f, n in zip(np.atleast_1d(x["F_CHAN"])[:x["N_GRP"]], np.atleast_1d(x["N_CHAN"])[:x["N_GRP"]]): PB[b, i] += np.dot(np.atleast_1d(x["MATRIX"])[k:k + n], on[f:f + n]); k += n
    d = np.load(os.path.join(REPO, "_external_data", "exr1r_erass1", "apec_fine_table.npz")); E = np.geomspace(1e-3, 60, 40001); em = np.sqrt(E[1:] * E[:-1]); H, M = d["hhe"], d["met"]; F = np.zeros((2, 3, len(ZG), len(d["kT"]))); A = np.interp(Em, ER, AR); PLW = np.zeros((3, 3))
    for b in range(3):
        for j, zz in enumerate(ZG): o = em / (1 + zz); s = np.interp(o, Em, A * PB[b], 0, 0) * np.exp(-3e20 * 2e-22 * np.maximum(o, .1) ** (-8 / 3)); F[0, b, j], F[1, b, j] = H @ s, M @ s
        for g, G_ in enumerate((1.5, 1.9, 2.3)): x = np.geomspace(.2, 6, 20000); PLW[g, b] = np.trapz(x ** -G_ * np.exp(-3e20 * 2e-22 * x ** (-8 / 3)) * np.interp(x, Em, A * PB[b], 0, 0), x)
    np.savez(_p, F=F, kT=d["kT"], PL=PLW)
_q = np.load(_p); FC, LT, PLW = _q["F"], np.log(_q["kT"]), _q["PL"]
def eps3(kT, Z, z): j = np.clip(np.searchsorted(ZG, z) - 1, 0, len(ZG) - 2); t = (z - ZG[j]) / (ZG[j + 1] - ZG[j]); T = (1 - t) * FC[:, :, j] + t * FC[:, :, j + 1]; x = np.log(np.maximum(kT, 1e-3)); return np.array([np.where(kT > 1e-3, np.interp(x, LT, T[0, b]) + Z * np.interp(x, LT, T[1, b]), 0) for b in range(3)])
def rate3(f, Mst, z, fc, foot, edge=250., beta=.37, Z=.3, ap=250.): e2, kT = gas_em(f, Mst, fc, foot, edge, beta); return (e2[None] * eps3(kT, Z, z)) @ seen(z, ap)
