#!/usr/bin/env python3
"""QW5_DIFF_TRIAGE — F4 checker (read-only).

Recomputes the QW4_LENSING_HALF K4(v) block from the owner lane's own committed
`qw4_lensing_lib.py` (imported, never modified), prints the six rows (footing v in
{canonical, alt} x R in {30,100,300} kpc) at full double precision, the radius scan,
the reported/rerun ratio, the radius and the uniform M_b that would reproduce the
REPORT's 8.680050e-11, and the exact capture/REPORT strings.

Run:  python3 triage_f4_k4v.py
Writes nothing. All paths printed repo-relative. No absolute repo path in output.
"""
import importlib.util
import math
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]                      # .../qwen_4_push/AGENTS_2026_12_12/QW5_DIFF_TRIAGE -> repo root
LANE = REPO / "qwen_4_push" / "AGENTS_2026_12_11" / "QW4_LENSING_HALF"

spec = importlib.util.spec_from_file_location("qw4_lensing_lib", LANE / "qw4_lensing_lib.py")
if spec is None or spec.loader is None:
    raise RuntimeError("cannot load the owner lane's qw4_lensing_lib.py")
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

MB = 1.0e11                                  # H9 / qw4_lensing_num.py MB
REPORT_TARGET_4G = 8.680050e-11
REPORT_TARGET_DS = 1.55649834e8
ROWS = (30.0, 100.0, 300.0)


def esd(foot, Rk, n=192):
    rM = L.r_M(MB, foot)
    rho = lambda r: L.rho_lawhalo(MB, foot, r)
    R = np.array([Rk * L.KPC])
    ds = float(L.DeltaSigma(rho, R, 1e6 * rM, core_M=MB * L.MSUN, n=n)[0])
    return ds, 4.0 * L.G_SI * ds, ds / L.MSUN * L.KPC ** 2


def main():
    print("F4 — QW4_LENSING_HALF K4(v), M_b = 1e11, committed lib imported read-only")
    print("footing    R(kpc)   4G DeltaSigma (m/s^2)      DeltaSigma (Msun/kpc^2)")
    a30 = None
    dsms30 = None
    for f in L.FOOTINGS:
        for Rk in ROWS:
            ds, acc, dsms = esd(f, Rk)
            if f == "canonical" and Rk == 30.0:
                a30, dsms30 = acc, dsms
            print("%-9s  %6.1f   %.16e   %.9f" % (f, Rk, acc, dsms))
    ratio = REPORT_TARGET_4G / a30
    print("\nreported/rerun ratio (4G) = %.12f" % ratio)
    print("reported/rerun ratio (DeltaSigma) = %.12f" % (REPORT_TARGET_DS / dsms30))

    print("\nradius scan, canonical footing:")
    for Rk in (5, 10, 15, 16, 17, 18, 19, 20, 25, 30, 40, 50, 100, 300):
        _, acc, _ = esd("canonical", float(Rk))
        print("  R=%5.0f kpc  4G=%.9e" % (Rk, acc))

    def f_of(Rk):
        return esd("canonical", Rk)[1] - REPORT_TARGET_4G
    lo, hi = 18.0, 21.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f_of(lo) * f_of(mid) <= 0.0:
            hi = mid
        else:
            lo = mid
    Rstar = 0.5 * (lo + hi)
    print("\nR reproducing the reported 8.680050e-11 = %.6f kpc" % Rstar)
    print("uniform M_b reproducing it = %.9e Msun (reported as a %.6f rescale)" % (MB * ratio, ratio))

    # Exact strings in the committed artifacts
    out_line = None
    for line in (LANE / "qw4_lensing_num.out").read_text().splitlines():
        if re.search(r"canonical R=30\s+kpc", line) and "4G DeltaSigma" in line:
            out_line = line
    rep_line = None
    for line in (LANE / "REPORT.md").read_text().splitlines():
        if line.startswith("| canonical | 4GDeltaSigma"):
            rep_line = line
    print("\ncommitted capture line:")
    print("  " + (out_line or "NOT FOUND").strip())
    print("REPORT line:")
    print("  " + (rep_line or "NOT FOUND").strip())
    assert out_line and "4.910690e-11" in out_line
    assert rep_line and "8.680050e-11" in rep_line
    print("\nCHECK: capture prints 4.910690e-11; REPORT prints 8.680050e-11; ratio %.6f -> REAL." % ratio)


if __name__ == "__main__":
    main()
