"""MGP1 section 7 (f): every pair pulled apart by 6000 km/s in redshift; what is left are chance pairs. python3 -B mgp1_shift.py"""
from mgp1_lib import *; L = []; a = desi(); n = np.histogram(a["R"], RG)[0]
for sh in (6000., -6000.):
    X = desi(shift=sh); m = np.histogram(X["R"], RG)[0]; L.append(f"shift {sh:+.0f} km/s: {m.tolist()} chance pairs against {n.tolist()} pairs; share " + " ".join(f"{x:.2f}" for x in m / n))
    h = np.array([np.histogram(np.abs(X["dv"]), [0, 250, 500, 750, 1000])[0]]); L.append(f"  spread over |dv| 0-250-500-750-1000: {h[0].tolist()} (flat = no Gaussian)")
print("\n".join(L)); open(HERE + "/mgp1_shift.out", "w").write("\n".join(L) + "\n")
