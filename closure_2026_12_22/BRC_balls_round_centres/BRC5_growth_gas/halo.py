#!/usr/bin/env python3
"""BRC5 section 2: lone halos under the ball law, from shells.  halo.py one MASS PROFILE FOOTING LAW SIGMA X2 -> runs/H_...json ; halo.py control ; halo.py table -> halo.out"""
from sphere import *
import sphere as S, json, glob
Z = (0, .25, .5, .75, 1, 1.5, 2, 3, 4)
def one(M, prof, foot, lw, sig, x2):
    kw = dict(sig=sig, x2=x2); o = {}
    S.PROF = prof; b0 = barrier0(M, prof); o["height"] = b0; H = halo(M, b0, foot, lw, zs=Z, **kw); o["z"], o["M200"], o["r200"], o["fbar"] = H["z"], H["M200"], H["r200"], H["fbar"]; o["fallen"] = fallen(H); v, r = H["v"], H["r"]; m = np.cumsum(H["m"]) / GMU; out = np.nonzero((v[:-1] < 0) & (v[1:] >= 0) & (r[1:] > 1.5 * H["r200"][-1]))[0]
    o["edge"] = [float(r[out[-1]]), float(m[out[-1]])] if len(out) else None; o["r_M"] = [r[::20].tolist(), m[::20].tolist()]; o["barrier"] = barrier(M, foot, lw, **kw); return o
_b0 = {}
def barrier0(M, prof):
    if (M, prof) not in _b0: S.PROF = prof; _b0[M, prof] = barrier(M, "canonical", "none")
    return _b0[M, prof]
name = lambda M, p, f, l, s, x: f"{HERE}/runs/H_{M:.0e}_{p}_{f}_{l}_s{s:g}_x{x:g}.json"
if __name__ == "__main__":
    os.makedirs(HERE + "/runs", exist_ok=True); cmd = sys.argv[1]
    if cmd == "one":
        M, p, f, l, s, x = float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], float(sys.argv[6]), float(sys.argv[7]); q = name(M, p, f, l, s, x)
        if not os.path.exists(q): json.dump(one(M, p, f, l, s, x), open(q, "w"))
