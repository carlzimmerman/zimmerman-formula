#!/usr/bin/env python3
"""WBM7, K5 with stars that are too red for their brightness left out (a sign of a hidden star).  Strong pull only; the weak-pull pairs are only counted.
  python3 -B diag3_wbm7.py OUT NPROC      -> OUT/red7.npz (redness of every star), wbm7_diag3.json
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
import wbm7 as Y
X, W, GL = Y.X, Y.W, Y.GL


def redness(Z, out):
    """colour of each star minus the middle colour at its absolute magnitude (new pairs, wide and close together)."""
    S = np.load(os.path.join(W.EXT["R"], "stage_A.npz")); sid = S["source_id"]; o = np.argsort(sid); col = S["bp_rp"].astype(float); T = {}
    for s in ("N", "cN"):
        for n in "12":
            T[s, n] = (col[o[np.searchsorted(sid[o], Z["%s_main|source_id%s" % (s, n)])]], Z["%s_geo|mg%s" % (s, n)])
    c, m = (np.concatenate([v[i] for v in T.values()]) for i in (0, 1)); e = np.linspace(4, 11, 29); mid = [np.median(c[abs(m - x) < .125]) for x in e]; R = {"%s%s" % k: v[0] - np.interp(v[1], e, mid) for k, v in T.items()}; np.savez(os.path.join(out, "red7.npz"), **R); return R


def main(out, nproc):
    Z = Y.setup(out, ("cN",)); GL["J"] = json.load(open(Y.j("wbm7_shapes.json"))); R = redness(Z, out); S = np.array(Y.run(Y.cjob, list(range(48)), nproc)); np.save(os.path.join(out, "close_sky7.npy"), S); vt = W.arr({k: Z["cN_main|" + k] for k in W.COLS})[1]; J = {}
    sv, G = Z["cN_geo|sv"], np.maximum(Z["cN_geo|G1"], Z["cN_geo|G2"]); Mt = Z["cN_main|M1_msun"] + Z["cN_main|M2_msun"]; gw = Z["N_main|M1_msun"] + Z["N_main|M2_msun"]; y = Y.H.G * gw * Y.H.MSUN / (Z["N_main|sep_kAU"] * Y.H.KAU) ** 2

    def ratio(m):
        s = np.median(S[:, m], 1); return [round(float(np.median(vt[m]) / s.mean()), 3), round(float(s.std(ddof=1) / s.mean()), 3)]
    for t in (9., .1, .05, 0.):
        m = (R["cN1"] < t) & (R["cN2"] < t); w = (R["N1"] < t) & (R["N2"] < t); k = "redder than the middle by less than %.2f" % t; J[k] = dict(close=int(m.sum()), wide=int(w.sum()), wide_below_a0={f: int((w & (y < a)).sum()) for f, a in Y.H.FOOT.items()}, all=ratio(m))
        for nm, x in (("expected error", sv), ("faintest star", G), ("mass", Mt)):
            q = np.percentile(x[m], [0, 100 / 3, 200 / 3, 100]); J[k][nm] = [ratio(m & (x >= q[i]) & (x <= q[i + 1])) for i in range(3)]
        J[k]["quartiles"] = [round(float(np.percentile(vt[m], p) / np.percentile(S[:, m], p)), 3) for p in (10, 25, 50, 75, 90)]; print(k, json.dumps(J[k]))
    json.dump(J, open(Y.j("wbm7_diag3.json"), "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
