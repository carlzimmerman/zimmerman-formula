#!/usr/bin/env python3
"""ASX1 POST HOC information (written after test 2b's words): the five new fingerprint variables per sample, with
terciles stratified within (s-bin x distance tercile) and, separately, within (s-bin x faint-G tercile), so neither
distance nor faintness can carry them. Same cell r_b, same 64 Newton skies, same data weights as asx1_t2_split.py.
No word; adopts nothing.
  python3 -B asx1_t2b_split.py --scr <scratch>"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, math, os
import numpy as np
from astropy.table import Table
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asx1_run as A  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); a = ap.parse_args()
PV = os.path.join(a.scr, "asx1_sample_V_copy.csv")
S = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", PV, A.EXT_V)}
skX, vtX, _ = A.SX.SM.extended_model("thermal")
mm = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < A.wbp.VTCAP)]) for lo, hi in zip(A.S_EDGES[:-1], A.S_EDGES[1:])])
del skX, vtX
tabs = {k: Table.read(os.path.join(a.scr, f"asx1_t2b_{k}.fits")) for k in ("asa", "ss")}
NEW = [("asa", "astrometric_excess_noise"), ("asa", "ipd_gof_harmonic_amplitude"), ("ss", "astro_scanangle_sig35"),
       ("ss", "phot_g_scanangle_sig24"), ("ss", "astro_scanangle_red_chi2")]
for t, sm in S.items():
    rows = list(csv.DictReader(open(A.CAT_U if t == "U" else PV)))
    i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
    for tb, col in NEW:
        T = tabs[tb]; sid = np.asarray(T["source_id"], np.int64); o = np.argsort(sid)
        v = np.ma.filled(np.ma.asarray(T[col]).astype(float), np.nan)
        def look(x):
            j = o[np.clip(np.searchsorted(sid[o], x), 0, len(sid) - 1)]
            return np.where(sid[j] == x, v[j], np.nan)
        x1, x2 = look(i1), look(i2)
        sm["var"][col] = np.where(np.isfinite(x1) & np.isfinite(x2), np.maximum(x1, x2), np.nan)
lines = ["ASX1 POST HOC test-2b split (information only; written after test 2b's words). Trend = top - bottom tercile,"
         " stratified within (s-bin x control tercile); control = distance or faint G."]
for t, sm in S.items():
    z = np.load(os.path.join(a.scr, f"asx1_skies_{t}.npz"))
    ss, vv = z["H0_s"].astype(float), z["H0_v"].astype(float)
    jb = A.sbin(sm["s"])
    for cname, cx in (("dist", sm["d"]), ("G_faint", sm["var"]["G_faint"])):
        cl = np.full(sm["n"], -1)
        for j in range(A.NS):
            ib = np.flatnonzero((jb == j) & np.isfinite(cx))
            if len(ib) >= 3:
                q = np.quantile(cx[ib], [1 / 3, 2 / 3]); cl[ib] = np.digitize(cx[ib], q)
        for vi, (_, vn) in enumerate(NEW):
            x = sm["var"][vn]; lab = np.full(sm["n"], -1)
            for j in range(A.NS):
                for k in range(3):
                    ib = np.flatnonzero((jb == j) & (cl == k) & np.isfinite(x))
                    if len(ib) >= 3:
                        q = np.quantile(x[ib], [1 / 3, 2 / 3]); lab[ib] = np.digitize(x[ib], q, right=True)
            out = []
            for q in (0, 2):
                lq = np.where(lab == q, 0, -1)
                r, e, n = A.cell_rb(sm["s"], sm["vt"], lq, 1, mm, A.NBOOT, (20261203, A.SIDX[t], 200 + 10 * vi + (cname == "G_faint"), q))
                M = np.array([A.cell_rb(ss[k], vv[k], lq, 1, mm)[0] for k in range(A.R)])
                mH, sH = np.nanmean(M, 0), np.nanstd(M, 0, ddof=1)
                ok = n[:, 0] >= A.NMIN
                y = (r[:, 0] - mH[:, 0])[ok]; sg = np.sqrt(e[:, 0] ** 2 + sH[:, 0] ** 2 / A.R)[ok]
                w = 1 / sg ** 2
                out.append((float(np.sum(w * y) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))))
            tr = out[1][0] - out[0][0]; st = math.hypot(out[0][1], out[1][1])
            lines.append(f"  {t} at fixed {cname:7s} {vn:28s} bottom {out[0][0]:+.4f} +- {out[0][1]:.4f} | top {out[1][0]:+.4f} +- {out[1][1]:.4f} | trend {tr:+.4f} +- {st:.4f} (z {tr / st:+.2f})")
lines.append("Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
print("\n".join(lines)); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "asx1_t2b_split.out"), "w").write("\n".join(lines) + "\n")
