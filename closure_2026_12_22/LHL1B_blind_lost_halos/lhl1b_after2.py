"""LHL1B after the fact, no vote: Simba's own choices (halo's lowest-potential point and its velocity for the galaxy's), and source C's shape term and rings. python3 -B lhl1b_after2.py -> .out"""
import lhl1b_s as L; from lhl1b_s import *; np.seterr(all="ignore"); U, CU, rank = um(); real = h5py.File
class W:                                                                                                       # the file with pos, vel replaced by minpotpos, minpotvel for galaxies
    def __init__(s, g): s.g = g
    def __getitem__(s, k): return s.g[dict(pos="minpotpos", vel="minpotvel").get(k, k)]
class H:
    def __init__(s, *a): s.h = real(*a)
    def __getitem__(s, k): return W(s.h[k]) if k == "galaxy_data" else s.h[k]
S0, _ = simba(rank, U["V"]); L.h5py.File = H; S1, _ = simba(rank, U["V"]); L.LG.clear()
for c in CLS:
    for lab, S in (("mean position and velocity", S0), ("lowest-potential point and its velocity", S1)):
        kS, kU = cls(S, c), cls(U, c); tS, n = table(S, kS, "one"); e = np.maximum(jk(tS, 0.)[1], 1 / np.sqrt(6 * n)); tU, _ = table(U, kU, "main"); y = lns(tS.sum(1), 0.); t, ch, A, _c = fit(y, np.hypot(e, jk(tU, .7)[1]), tU.sum(1), full=True); P(f"class {c}, {lab}: n {n.tolist()}, s {f_(np.exp(y))}, t {t:+.2f}, factor {np.exp(A):.3f}, chi-square {ch:.1f}")
open(HERE + "/lhl1b_after2.out", "w").write("\n".join(L.LG) + "\n")
