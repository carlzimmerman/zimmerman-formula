#!/usr/bin/env python3
"""DR4RS1 D-RS1-01 (information only, after the run): the headline's per-sub-bin removed - kept Delta recombined with
(a) inverse-variance weights (the headline), (b) pool-count weights (the second path's weighting), (c) inverse variance over
2-7 kAU (sub-bins 0-5) and 7-30 kAU (sub-bins 6-13) separately.  No word depends on it.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B rs1_diag.py
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def comb(d, s, w):
    w = w / w.sum()
    return float(w @ d), float(math.sqrt((w ** 2) @ (s ** 2)))


def main():
    z = np.load(os.path.join(HERE, "rs1_headline_cells.npz"))
    out, lines = {}, []
    for t in ("U", "V"):
        dr, dk, sr, sk, nr, nk = (z[f"{t}_{k}"] for k in ("Delta_removed", "Delta_kept", "sig_removed", "sig_kept", "n_removed", "n_kept"))
        ok = (nr >= 5) & (nk >= 5) & np.isfinite(dr) & np.isfinite(dk)
        d, s = (dr - dk)[ok], np.hypot(sr, sk)[ok]
        npool = (nr + nk)[ok].astype(float)
        idx = np.flatnonzero(ok)
        r = dict(inv_var=comb(d, s, 1 / s ** 2), pool_count=comb(d, s, npool),
                 low_2_7=comb(d[idx < 6], s[idx < 6], 1 / s[idx < 6] ** 2), high_7_30=comb(d[idx >= 6], s[idx >= 6], 1 / s[idx >= 6] ** 2))
        out[t] = r
        ln = f"{t}: " + "; ".join(f"{k} {v[0]:+.4f} +- {v[1]:.4f}" for k, v in r.items())
        print(ln); lines.append(ln)
    json.dump(out, open(os.path.join(HERE, "rs1_diag.json"), "w"), indent=1)
    open(os.path.join(HERE, "rs1_diag.out"), "w").write("DR4RS1 D-RS1-01 information only.\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
