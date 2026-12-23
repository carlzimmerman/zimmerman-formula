"""LHL2B: DESI's crowds of heavy galaxies.
  python3 -B desi.py count    numbers of companions by class and ring only; no speed is printed or stored
  python3 -B desi.py read     stores the speed differences (only after PLAN.md)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np; from scipy.spatial import cKDTree; from astropy.io import fits
from sky import select, EXT, OUT, HERE, UP
C = 299792.458
def crowds(own=False, zr=(.02, .20)):
    sys.path.insert(0, UP + "/RBS1_red_blue_satellite_speeds"); from rbs1_lib import catalogue; c = catalogue()
    fl = np.array(fits.open(EXT + "/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", memmap=True)[1].data["Z_ASSIGNED_FLAG"]).astype(int)
    k = np.flatnonzero((fl == 0 if own else c["meas"]) & (c["lm"] >= 10.6) & (c["z"] > zr[0] - .01) & (c["z"] < zr[1] + .01)); u, z, lm, DA = c["u"][k], c["z"][k], c["lm"][k], c["DA"][k]; T = cKDTree(u); I, J = [], []
    for a in range(0, len(k), 20000):
        s = np.arange(a, min(a + 20000, len(k))); nb = T.query_ball_point(u[s], 1 / DA[s]); n = [len(x) for x in nb]; I.append(np.repeat(s, n)); J.append(np.concatenate([np.array(x, int) for x in nb]))
    i, j = np.concatenate(I), np.concatenate(J); dv = C * (z[j] - z[i]) / (1 + z[i]); q = (i != j) & (np.abs(dv) < 2000) & (z[i] > zr[0]) & (z[i] < zr[1]); i, j, dv = i[q], j[q], dv[q]; R = np.sqrt(((u[i] - u[j]) ** 2).sum(1)) * DA[i] * 1e3
    r, N = select(i, j, R, dv, lm, len(k)); return dict(host=k[i[r]], N=N, R=R[r], dv=dv[r], z=z[i[r]], lh=lm[i[r]], u=u[i[r]], comp=k[j[r]])
RE = np.array([50., 100., 200., 350.]); ring = lambda R: np.digitize(R, RE) - 1; clas = lambda N: np.digitize(N, [3, 5, 9])
if __name__ == "__main__":
    if sys.argv[1] == "count":
        out = {}
        for nm, kw in (("main", {}), ("own", dict(own=True)), ("near", dict(zr=(.02, .12))), ("far", dict(zr=(.12, .20)))):
            d = crowds(**kw); n = np.zeros((4, 4), int); np.add.at(n, (clas(d["N"]), ring(d["R"])), 1); print(nm, "crowds", len(np.unique(d["host"])), "companions by class (N 2, 3-4, 5-8, 9+) and ring", n.tolist(), "sum", n.sum(0).tolist(), "median log host mass by class", [round(float(np.median(d["lh"][clas(d["N"]) == c])), 3) for c in range(4)]); out[nm] = n
        np.savez(OUT + "/counts.npz", **out)
    if sys.argv[1] == "read":
        assert os.path.exists(HERE + "/PLAN.md")
        for nm, kw in (("main", {}), ("own", dict(own=True)), ("near", dict(zr=(.02, .12))), ("far", dict(zr=(.12, .20)))): np.savez(f"{OUT}/desi_{nm}.npz", **crowds(**kw))
