#!/usr/bin/env python3
"""ASX1 POST HOC information (written after the main result): the test-2 trends of G_faint, bp_rp_red, rel_plx_err and
ruwe_max per sample, with terciles stratified within (s-bin x distance tercile) so distance cannot carry them.
Same cell r_b, same 64 Newton skies, same data weights. No word; adopts nothing.
  python3 -B asx1_t2_split.py --scr <scratch>"""
import sys
sys.dont_write_bytecode = True
import argparse, math, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asx1_run as A  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); a = ap.parse_args()
S = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", os.path.join(a.scr, "asx1_sample_V_copy.csv"), A.EXT_V)}
skX, vtX, _ = A.SX.SM.extended_model("thermal")
mm = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < A.wbp.VTCAP)]) for lo, hi in zip(A.S_EDGES[:-1], A.S_EDGES[1:])])
del skX, vtX
lines = ["ASX1 POST HOC split (information only; written after the main result). Trend = top - bottom tercile, stratified within (s-bin x distance tercile)."]
for t, sm in S.items():
    z = np.load(os.path.join(a.scr, f"asx1_skies_{t}.npz"))
    ss, vv = z["H0_s"].astype(float), z["H0_v"].astype(float)
    jb = A.sbin(sm["s"])
    dl = np.full(sm["n"], -1)
    for j in range(A.NS):
        ib = np.flatnonzero(jb == j)
        if len(ib) >= 3:
            q = np.quantile(sm["d"][ib], [1 / 3, 2 / 3]); dl[ib] = np.digitize(sm["d"][ib], q)
    for vn in ("G_faint", "bp_rp_red", "rel_plx_err", "ruwe_max"):
        x = sm["var"][vn]; lab = np.full(sm["n"], -1)
        for j in range(A.NS):
            for k in range(3):
                ib = np.flatnonzero((jb == j) & (dl == k) & np.isfinite(x))
                if len(ib) >= 3:
                    q = np.quantile(x[ib], [1 / 3, 2 / 3]); lab[ib] = np.digitize(x[ib], q, right=True)
        out = []
        for q in (0, 2):
            lq = np.where(lab == q, 0, -1)
            r, e, n = A.cell_rb(sm["s"], sm["vt"], lq, 1, mm, A.NBOOT, (20261203, A.SIDX[t], 90, q))
            M = np.array([A.cell_rb(ss[k], vv[k], lq, 1, mm)[0] for k in range(A.R)])
            mH, sH = np.nanmean(M, 0), np.nanstd(M, 0, ddof=1)
            ok = n[:, 0] >= A.NMIN
            y = (r[:, 0] - mH[:, 0])[ok]; sg = np.sqrt(e[:, 0] ** 2 + sH[:, 0] ** 2 / A.R)[ok]
            w = 1 / sg ** 2
            out.append((float(np.sum(w * y) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
        tr = out[1][0] - out[0][0]; st = math.hypot(out[0][1], out[1][1])
        lines.append(f"  {t} {vn:12s} bottom {out[0][0]:+.4f} +- {out[0][1]:.4f} | top {out[1][0]:+.4f} +- {out[1][1]:.4f} | trend {tr:+.4f} +- {st:.4f} (z {tr / st:+.2f})")
lines.append("Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
print("\n".join(lines)); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "asx1_t2_split.out"), "w").write("\n".join(lines) + "\n")
