#!/usr/bin/env python3
"""DR4FA1 D-FA1-02 diagnostic (information only): F_s with DR4RS1's own cell functions and bootstrap key.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B fa1_d2.py
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa1_common as C  # noqa: E402
sys.path.pop(0)


def main():
    R = C.rs(); out = {}; L = ["D-FA1-02 diagnostic: F_s with DR4RS1's cell functions and bootstrap key. " + C.HDR]
    for t in C.TAGS:
        P = C.load_pool(t, with_data_vt=True)
        N = int(np.load(C.cache_path(t))["n_sample"]); idx = P.idx
        full = lambda a, fill=-1: (lambda z: (z.__setitem__(idx, a), z)[1])(np.full(N, fill, dtype=np.asarray(a).dtype))
        sub = full(P.sub); g = full(C.halves(P.sub, P.m, C.NCELL)); strat = full(np.zeros(P.n, int))
        vt = full(P.vt, 99.0)
        ncell = 2 * C.NCELL
        cell = R.cell_ids(sub, g, strat, 1)
        r, n = R.cell_rb(cell, vt, ncell, P.norm_sub)
        e = R.cell_boot(cell, vt, ncell, P.norm_sub, (t, "half_G_faint"))
        NS = np.array([R.cell_rb(R.cell_ids(full(R.sub_of(P.sky_s[k])), g, strat, 1), full(P.sky_v[k], 99.0), ncell, P.norm_sub)[0]
                       for k in range(C.NSKY)])
        D = (r - np.nanmean(NS, 0)).reshape(2, C.NCELL); S = np.sqrt(e ** 2 + np.nanstd(NS, 0, ddof=1) ** 2 / C.NSKY).reshape(2, C.NCELL)
        n = n.reshape(2, C.NCELL)
        ok = np.isfinite(D[0]) & np.isfinite(D[1]) & (n[0] >= 5) & (n[1] >= 5)
        w = 1 / (S[0] ** 2 + S[1] ** 2)[ok]
        val = float(np.sum(w * (D[1] - D[0])[ok]) / np.sum(w)); sig = float(1 / math.sqrt(np.sum(w)))
        dw = float(np.mean((D[1] - D[0])[ok]))
        out[t] = dict(F_s=val, sig=sig, equal_weight=dw)
        L.append(f"  {t}: F_s with DR4RS1's keys {val:+.5f} +- {sig:.5f}; equal-weight mean over cells {dw:+.5f}")
    json.dump(out, open(os.path.join(C.HERE, "fa1_d2.json"), "w"), indent=1)
    open(os.path.join(C.HERE, "fa1_d2.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))


if __name__ == "__main__":
    main()
