#!/usr/bin/env python3
"""r8e — stellar-normalisation sensitivity of the carriers.

Two scans of the assumed stellar M/L, both re-deriving BOTH estimators at every point:
  (a) common stellar scale s: Ud = 0.5 s, Ub = 0.7 s   (s 0.6 ... 2.4  ->  Ud 0.30 ... 1.20)
  (b) REDTEAM-compatible disk sweep: Ub = 1.4 Ud, Ud 0.30 ... 0.95 (zero-crossing check)

For each scale: slopes of logSBeff, T, logSBdisk, logMb on la_rec (outermost rotmod point,
same point as the pinned row) and on la_med (median over radii), plus the joint SBeff+T fit.
"""
import numpy as np

import r8lib as R

CARRIERS = ["logSBeff", "T", "logSBdisk", "logMb"]


def table_at(ud, ub, nmin=2):
    """rebuild both estimators on the rotmod mass model at (ud, ub)."""
    mst, rec, names = R.load_baseline()
    rows = []
    for gname in names:
        P = R.read_points(gname)
        if P is None:
            continue
        Rk, Vo, eV, Vg, Vd, Vb, SBd, SBb = P.T
        gbar = R.gbars(Rk, Vg, Vd, Vb, ud, ub)
        gobs = R.gobss(Rk, Vo)
        a = R.a0eff(gobs, gbar)
        ok = (Rk > 0) & np.isfinite(Vo) & np.isfinite(a)
        m = ok & (a > 0)
        if m.sum() < nmin:
            continue
        la = np.log10(a[m] / R.A0)
        # outermost valid point = the last one (R is sorted); at Ud=0.5/Ub=0.7 this is
        # the pinned row's point to 2e-6 dex (checked in r8a)
        row = dict(name=gname, la_rec=float(la[-1]), la_med=float(np.median(la)),
                   n=int(m.sum()))
        mm = mst[gname]
        for k in ["SBeff", "SBdisk", "Reff", "Rdisk", "Vflat", "T", "Q", "D"]:
            row[k] = mm[k]
        row["Mb"] = rec[gname]["Mb_tot"]
        row["fg"] = rec[gname]["fg"]
        row["logSBeff"] = R.safe_log(row["SBeff"])
        row["logSBdisk"] = R.safe_log(row["SBdisk"])
        row["logMb"] = R.safe_log(row["Mb"])
        rows.append(row)
    return rows


def fit_all(rows):
    out = {}
    for yk in ["la_rec", "la_med"]:
        y = R.arr(rows, yk)
        d = {}
        for k in CARRIERS:
            s = R.ols_full(R.arr(rows, k), y)
            d[k] = [s["slope"], s["se"], s["r2"], s["n"]]
        m = R.ols_multi([R.arr(rows, "logSBeff"), R.arr(rows, "T")], y)
        d["joint"] = dict(sb=[m["coefs"][1], m["ses"][1]],
                          t=[m["coefs"][2], m["ses"][2]], r2=m["r2"])
        out[yk] = d
    return out


def main():
    out = dict(scans={})

    print("=== (a) common stellar scale: Ud = 0.5 s, Ub = 0.7 s ===")
    hdr = "%-6s %-6s %-6s" % ("s", "Ud", "Ub")
    for yk in ["la_rec", "la_med"]:
        hdr += " | %s: SBeff  T  SBdisk  Mb  joint(SB,T)" % yk
    print(hdr)
    scanA = []
    for s in [0.6, 0.8, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4]:
        rows = table_at(0.5 * s, 0.7 * s)
        f = fit_all(rows)
        line = "%-6.2f %-6.2f %-6.2f n=%3d" % (s, 0.5 * s, 0.7 * s, len(rows))
        for yk in ["la_rec", "la_med"]:
            d = f[yk]
            line += (" | SB %+0.3f+-%0.3f T %+0.3f+-%0.3f SBd %+0.3f+-%0.3f Mb %+0.3f+-%0.3f"
                     " joint %+0.3f/%+0.3f" % (
                         d["logSBeff"][0], d["logSBeff"][1], d["T"][0], d["T"][1],
                         d["logSBdisk"][0], d["logSBdisk"][1], d["logMb"][0], d["logMb"][1],
                         d["joint"]["sb"][0], d["joint"]["t"][0]))
        print(line)
        scanA.append(dict(s=s, ud=0.5 * s, ub=0.7 * s, n=len(rows), fit=f))
    out["scans"]["common_scale"] = scanA

    print("\n=== (b) disk sweep, Ub = 1.4 Ud (REDTEAM-compatible) ===")
    scanB = []
    for ud in [0.30, 0.40, 0.50, 0.55, 0.60, 0.70, 0.80, 0.853, 0.90, 0.95]:
        rows = table_at(ud, 1.4 * ud)
        f = fit_all(rows)
        line = "Ud %-5.3f Ub %-5.3f" % (ud, 1.4 * ud)
        for yk in ["la_rec", "la_med"]:
            d = f[yk]
            line += (" | %s: SB %+0.3f+-%0.3f T %+0.3f+-%0.3f" % (
                yk, d["logSBeff"][0], d["logSBeff"][1], d["T"][0], d["T"][1]))
        print(line)
        scanB.append(dict(ud=ud, ub=1.4 * ud, n=len(rows), fit=f))
    out["scans"]["disk_ub14ud"] = scanB

    # fixed-sample version: the a0_eff>0 cut removes galaxies at high Ud, so hold the
    # galaxy set fixed at the intersection over the whole scan
    print("\n=== (c) common stellar scale on a FIXED galaxy set ===")
    scales = [0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4]
    tabs = {s: {r["name"]: r for r in table_at(0.5 * s, 0.7 * s)} for s in scales}
    common = set.intersection(*[set(t) for t in tabs.values()])
    fixed = []
    print("  fixed set: %d galaxies" % len(common))
    for s in scales:
        rr = [tabs[s][gname] for gname in sorted(common)]
        line = "  s=%-4.1f Ud=%-4.2f n=%3d" % (s, 0.5 * s, len(rr))
        for yk in ["la_rec", "la_med"]:
            a = R.ols_full(R.arr(rr, "logSBeff"), R.arr(rr, yk))
            b = R.ols_full(R.arr(rr, "T"), R.arr(rr, yk))
            line += " | %s: SB %+0.3f+-%0.3f T %+0.3f+-%0.3f" % (
                yk, a["slope"], a["se"], b["slope"], b["se"])
        print(line)
        fixed.append(dict(s=s, ud=0.5 * s, n=len(rr), fit=fit_all(rr)))
    out["scans"]["fixed_sample"] = fixed
    out["scans"]["fixed_n"] = len(common)

    # zero crossings, from a fine sweep
    print("\n=== zero crossing of the SBeff and T slopes (fine Ud sweep, Ub = 1.4 Ud) ===")
    fine = []
    for ud in np.arange(0.30, 1.001, 0.02):
        rows = table_at(round(float(ud), 3), round(float(1.4 * ud), 3))
        fine.append(dict(ud=float(ud), fit=fit_all(rows)))
    for yk in ["la_rec", "la_med"]:
        for k in ["logSBeff", "T"]:
            x = np.array([f["ud"] for f in fine])
            b = np.array([f["fit"][yk][k][0] for f in fine])
            sgn = np.sign(b)
            cross = None
            for i in range(len(x) - 1):
                if sgn[i] != sgn[i + 1] and np.isfinite(b[i]) and np.isfinite(b[i + 1]):
                    cross = float(x[i] + (x[i + 1] - x[i]) * b[i] / (b[i] - b[i + 1]))
                    break
            print("  %-7s %-9s slope at Ud 0.30: %+0.3f  at Ud 1.00: %+0.3f  zero at Ud = %s"
                  % (yk, k, b[0], b[-1], ("%.3f" % cross) if cross else "none in range"))
            out.setdefault("zero", {}).setdefault(yk, {})[k] = dict(
                b_lo=float(b[0]), b_hi=float(b[-1]), zero_ud=cross)
    out["scans"]["fine"] = [dict(ud=f["ud"], fit=f["fit"]) for f in fine]

    R.save(R.clean(out), "r8e_ud.json")


if __name__ == "__main__":
    main()
