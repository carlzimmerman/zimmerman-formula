#!/usr/bin/env python3
"""DR4ERR1 second path (criteria section 8): f on all pairs of U and of V by an independent route.
Own loading (catalogue csv + stage_A.npz by source_id, nothing imported from the lane or earlier lanes), own truncation limits,
and a different estimator: the truncated method of moments, sum z^2 = sum f^2 [1 - 2 t phi(t) / (2 Phi(t) - 1)], t = T / f,
solved by bisection.  PASS if |f_mom - f_M1| < sigma_M1 (err1_results.json) for both samples.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B err1_check.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os
import numpy as np
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = {"U": ("real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv",
             "real_research/data/widebinaries/dr4_extract/stage_A.npz"),
       "V": ("_external_data/dr4zx1_inputs/asx1_sample_V_copy.csv",
             "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/stage_A.npz")}


def moments_f(z, T):
    def g(f):
        t = T / f
        m2 = f ** 2 * (1 - 2 * t * np.exp(-t ** 2 / 2) / math.sqrt(2 * math.pi) / erf(t / math.sqrt(2)))
        return np.sum(z ** 2) - np.sum(m2)
    lo, hi = 0.5, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    res = json.load(open(os.path.join(HERE, "err1_results.json")))
    out, lines, ok_all = {}, ["DR4ERR1 second path: truncated method of moments on all pairs (independent loading)"], True
    for t, (cat, stg) in SRC.items():
        rows = list(csv.DictReader(open(os.path.join(ROOT, cat))))
        i1 = np.array([int(r["source_id1"]) for r in rows], np.int64); i2 = np.array([int(r["source_id2"]) for r in rows], np.int64)
        th = np.array([float(r["theta_arcsec"]) for r in rows])
        S = np.load(os.path.join(ROOT, stg))
        sid = S["source_id"]
        o = np.argsort(sid, kind="stable")
        j1 = o[np.searchsorted(sid, i1, sorter=o)]; j2 = o[np.searchsorted(sid, i2, sorter=o)]
        assert np.all(sid[j1] == i1) and np.all(sid[j2] == i2)
        plx, eplx = S["parallax"], S["parallax_error"]
        p1, p2, e1, e2 = (np.asarray(x, float) for x in (plx[j1], plx[j2], eplx[j1], eplx[j2]))
        del S, sid, o, plx, eplx
        sg = np.sqrt(e1 ** 2 + e2 ** 2)
        z = (p1 - p2) / sg
        dd = np.sqrt((1000 * e1 / p1 ** 2) ** 2 + (1000 * e2 / p2 ** 2) ** 2)
        T = np.minimum(np.where(th < 4, 6.0, 3.0), np.minimum(4 * dd, 8.0) * p1 * p2 / 1000 / sg)
        keep = np.abs(z) < T
        fm = moments_f(z[keep], T[keep])
        fML, sML = res["Q1"][t]["all"]["f"], res["Q1"][t]["all"]["sf_used"]
        ok = abs(fm - fML) < sML
        ok_all &= ok
        out[t] = dict(n=int(keep.sum()), n_excluded=int((~keep).sum()), f_moments=fm, f_M1=fML, sigma_M1=sML, passed=bool(ok))
        lines.append(f"  {t}: n {keep.sum()} (excluded {(~keep).sum()}); f_moments {fm:.4f} vs main path M1 {fML:.4f} +- {sML:.4f}: {'PASS' if ok else 'FAIL'}")
    lines.append(f"second path: {'PASS' if ok_all else 'FAIL'}")
    out["passed"] = bool(ok_all)
    json.dump(out, open(os.path.join(HERE, "err1_check.json"), "w"), indent=1)
    open(os.path.join(HERE, "err1_check.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
