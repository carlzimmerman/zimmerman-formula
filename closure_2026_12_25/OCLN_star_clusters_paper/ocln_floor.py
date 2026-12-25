"""OCLN, after the readings (no word hangs on it): the floor of the relation's speed, sigma^2 = (2/9) sqrt(G M a0), proved for any round layout with the mass laid out like the stars (lean/OCLN_Cluster.lean, width_between), for the same 264 small clusters.  python3 -B -W ignore ocln_floor.py -> ocln_floor.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "OCL1_do_star_clusters_follow_the_galaxy_law"))
from ocl1_lib import *
C, m = table(), members(); k, U = pick(m, C); I = []
for i in U:
    j = np.flatnonzero(k & (m["c"] == i)); vx = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i])[0]
    if C["NJ"][i] <= 250 and (abs(vx) < WIN).sum() >= 20: I.append(i)
M, R = C["MassJ"][I], C["r50Jpc"][I]; N = spread(M, R); assert np.allclose(N, np.sqrt(np.pi * GN * M / 32 / R), rtol=2e-3); o = []
for n, a in A0.items():
    f, l = np.sqrt(2 / 9 * np.sqrt(GN * M * a / UN)), spread(M, R, a); assert (l > .999 * f).all() and (l ** 2 < 1.001 * (f ** 2 + N ** 2)).all()
    o.append(f"{n}: {len(I)} clusters, middle floor {np.median(f):.3f}, middle speed the relation asks for {np.median(l):.3f} km/s; speed over floor, middle {np.median(l / f):.3f}, largest {(l / f).max():.3f}")
o.append("Newton's speed agrees with sqrt(pi G M/(32 R)), and every speed lies between the floor and the proved roof"); print("\n".join(o)); open(H + "/ocln_floor.out", "w").write("\n".join(o) + "\n")
