"""LGF1: this lane's numbers at the blind reader's set points, written before the report was read. python3 -B lgf1_setpoints.py"""
from lgf1_lib import *; L = []
for nm, Q in (("A", (5.0e11, 1.0e12)), ("B", (1.8e12, 3.8e12))):
    Q = np.array(Q); M = np.array([6e10, 1.2e11]) + Q; K = Q.prod() / M.prod(); Kg = Q.sum() / M.sum() * 40 / 41
    for mu, h in ((None, "late"), (0, "always"), (0, "late"), (0.95, "late"), (3.5, "late"), (2, "always")):
        t = 0.0 if mu is None else HIST[h]; m = mu or 0; L.append(f"{nm} mu {str(mu):5s} {h:7s}: radial speed today {speed(770, 82.4, M.sum(), K, m, t):9.3f} km/s; lambda {lam(770, -109.3, 82.4, M.sum(), K, m, t):8.4f}; still distance {edge(M.sum(), Kg, m, t):9.2f} kpc")
print("\n".join(L)); open(HERE + "/lgf1_setpoints.out", "w").write("\n".join(L) + "\n")
