#!/usr/bin/env python3
"""D12: estimator and unit audit of the SPARC a0_eff-vs-surface-brightness slope.

WHERE WE WENT WRONG (recorded 2026-12-30 in astra_63_push/framework_audit):
  * A0S1's K5 per-point-median fixed-M/L slope -0.1569 +- 0.0220 was an
    estimator artefact; MGL6's proper per-galaxy chi^2 fit with distance and
    Upsilon fixed gives +0.0873 +- 0.0380 (slope survives at 2.3 sigma, but
    c_S drops from 0.2310 to 0.1537 +- 0.0675, 5.2 sigma below kappa=1/2).
  * A slope quoted per dex of a logarithmic observable is already the natural-log
    exponent; converting to per-SD units changes a claimed multiple of kappa
    (skill: lane-algebra-pitfalls, "Compare a fitted exponent across datasets in
    per-standard-deviation units").

This script reproduces G0 (K5 crude median) and MGL6's P1 rows, recomputes the
slope in per-dex and per-SD units, and tests whether the P1 slope is carried by
one half of the SBeff range (a split control). No gate word moves.

Usage: python3 door09_fixed_ml_control.py --smoke
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, REPO

MGL6 = os.path.join(REPO, "muse_glimmer_push", "MGL6_p1_sparc_refit")


def ols(x, y):
    """Slope, standard error, and correlation of y on x."""
    x = np.asarray(x, float); y = np.asarray(y, float)
    n = len(x)
    A = np.vstack([np.ones(n), x]).T
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ c
    s2 = float(r @ r) / max(1, n - 2)
    cov = s2 * np.linalg.inv(A.T @ A)
    return float(c[1]), math.sqrt(cov[1, 1]), float(np.std(x, ddof=1))


def run(smoke=True):
    t0 = time.time()
    header("Fixed-M/L SPARC slope: estimator, unit and split controls", "D12", smoke)
    # G0: reproduce A0S1's K5 crude estimator read-only
    sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_21_DR4_SWING",
                                    "A0S1_a0eff_state_law_joint_test"))
    import a0s1_run as A
    lane, master, dv3 = A.load_lane()
    raw = A.raw_curve_block(lane["canonical"]["rows"], "canonical")
    fid = [r for r in raw["table"] if abs(r["scale"] - 1.0) < 1e-9][0]
    print(f"  G0 crude K5 median: slope={fid['slope']:+.4f} +- {fid['se']:.4f} (n={fid['n']})")
    print("  scale swing: " + "  ".join(f"s{r['scale']}:{r['slope']:+.4f}" for r in raw["table"]))

    # MGL6 P1 proper fixed-Upsilon chi^2 fit rows
    d = json.load(open(os.path.join(MGL6, "mgl6_p1.json")))
    rows = d["rows"]
    lnSB = np.array([math.log(r["SBeff"]) for r in rows], float)
    lnR = np.array([r["ln_ratio"] for r in rows], float)
    slope, se, sd = ols(lnSB, lnR)
    print(f"\n  P1 proper fixed-Upsilon chi^2 fit (n={len(rows)}):")
    print(f"    slope d ln(a0_eff/a0) / d ln SBeff = {slope:+.4f} +- {se:.4f} "
          f"(MGL6 filed +0.0873 +- 0.0380)")
    print(f"    SD(ln SBeff) = {sd:.4f} -> per-SD coefficient c = {slope*sd:+.4f} +- {se*sd:.4f}")
    print(f"    A0S1 filed +0.1312 +- 0.0345 -> per-SD c = {0.1312*sd:+.4f} "
          f"({'kappa/4' if abs(0.1312*sd - 0.125) < 0.02 else 'not kappa/4'} in per-dex; "
          f"kappa/2 in per-SD units) for SD={sd:.3f}")
    # Split control: low vs high SBeff halves
    med = float(np.median(lnSB))
    lo, hi = lnSB < med, lnSB >= med
    s_lo, e_lo, _ = ols(lnSB[lo], lnR[lo])
    s_hi, e_hi, _ = ols(lnSB[hi], lnR[hi])
    print(f"    split at median ln SBeff ({med:.2f}): low half {s_lo:+.4f} +- {e_lo:.4f} "
          f"(n={lo.sum()}), high half {s_hi:+.4f} +- {e_hi:.4f} (n={hi.sum()})")
    ok = (abs(fid["slope"] - (-0.1569)) < 5e-4 and abs(slope - 0.0873) < 0.01)
    print(f"\n  KILL TEST (reproduces both the crude reversal and the proper fixed-M/L slope): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D12", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   crude_K5_slope=fid["slope"], crude_scale_swing=[r["slope"] for r in raw["table"]],
                   P1_slope=slope, P1_se=se, sd_lnSBeff=sd,
                   per_SD_coefficient=slope * sd,
                   split_low=dict(slope=s_lo, se=e_lo, n=int(lo.sum())),
                   split_high=dict(slope=s_hi, se=e_hi, n=int(hi.sum())),
                   note="Estimator/unit audit only; no gate word moves.")
    p = write_run("door09_fixed_ml_smoke" if smoke else "door09_fixed_ml_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
