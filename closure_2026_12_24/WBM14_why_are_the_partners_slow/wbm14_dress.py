#!/usr/bin/env python3
"""WBM14: WBM13's made-up skies with hidden stars placed by colour, now for the close lists too (Newton only: the pull there is 8 a0 and more). Same program, same model, same seeds rule.
python3 -B wbm14_dress.py CASE LIST FIRST LAST   -> _external_data/wbm14/part_CASE_LIST_FIRST.npz"""
import sys
import wbm14_lib as L
from wbm13_dress import *
O14 = L.O14


def base14(l, h, a, b): return np.load(os.path.join(O14, "close_nohidden_N.npy"), mmap_mode="r")[a:b].astype(float) if l == "cN" else base(l, h, a, b)


if __name__ == "__main__":
    case, l, a, b = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); tr = track(); S = L.STARS; o = stars(l, S, tr); sl = SL.track(); m = CASE[case][1]; q = Model(os.path.join(L.W13, "wbm13_model_%s.npz" % m)) if m else None; k = .17 ** .5 if l[-1] != "N" else 0.; V = base14(l, "N", a, b); D, on, lf = [], [], []
    for i in range(a, b): r, h1, left = dress(case, l, i, {"N": V[i - a]}, o, q, sl, k); D.append(r["N"].astype(np.float32)); on.append(h1.mean()); lf.append(left["N"])
    np.savez(os.path.join(O14, "part_%s_%s_%03d.npz" % (case, l, a)), N=np.array(D)); print(case, l, a, b, "pairs hiding a star %.3f, never passed at most %d of %d, middle %.4f" % (np.mean(on), max(lf), len(o["M"]), np.median(D)))
