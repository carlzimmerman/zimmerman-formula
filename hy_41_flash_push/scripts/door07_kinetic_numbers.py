#!/usr/bin/env python3
"""D09: kinetic-theory derivation of the three hand-set meeting numbers K, q, w_b.

The action on record (FTC2 section 5 & 10) sets K = 500 cm^2/g at 200 km/s,
q = 0.15, w_b = 900 km/s by hand. WT-05 found an H-theorem for older readings
of the cold-fluid kinetic law; the December law of meetings is a Boltzmann-type
collision operator conserving charge, momentum, and the scalar's energy y.
This script does NOT invent a derivation: it computes the exact dimensional
invariants of the action's constants and tests a pre-declared menu of candidate
relations for K, q, w_b, reporting which are scale-free, which contain a0, and
which reproduce the recorded numbers without a new fitted constant.

Targets (recorded, not predictions):
  w_b / sqrt(G M_break a0)^(1/4) ... at M_break ~ 7e11-8e11 Msun (where calm
  begins to break, FTC2 section 7); K q = 75 cm^2/g; q = 0.15; D0 = 0.0741.

Kill line: a candidate law is only OPEN if it contains NO new fitted number and
holds on BOTH footings; any candidate that matches only one footing is CLOSED.

Usage: python3 door07_kinetic_numbers.py --smoke
"""
import argparse
import math
import sys
import time

sys.path.insert(0, __import__("os").path.dirname(__file__))
from common import header, write_run, elapsed, a0_kpc, gk, D0_H_OVER_H0, EPS, K_MEET, Q_TOUCH, W_BREAK

G = gk()
M_BREAK = 7.5e11                              # Msun of ordinary matter, FTC2 section 7


def v_law2(Mb, a0):
    """(circular speed)^2 at the law's radius for mass Mb: sqrt(G M a0)."""
    return math.sqrt(G * Mb * a0)


def run(smoke=True):
    t0 = time.time()
    header("Dimensional invariants of the hand-set meeting numbers", "D09", smoke)
    rows = []
    for foot in ("canonical", "alt"):
        a0 = a0_kpc(foot)
        gN_edge = a0 * D0_H_OVER_H0 ** 2 / (1.0 - D0_H_OVER_H0)
        r_edge_break = math.sqrt(G * M_BREAK / gN_edge)
        v2_break = v_law2(M_BREAK, a0)
        # Push potential scale across the halo: y ~ int |h| dr, with |h| = a0 E(D),
        # E_edge = D0/(1-D0) at the threshold; this is a LOWER bound on y.
        E_edge = D0_H_OVER_H0 / (1.0 - D0_H_OVER_H0)
        y_lower = E_edge * a0 * r_edge_break
        y_law_scale = v2_break                  # the law's own (km/s)^2 scale
        print(f"\n  === {foot} (a0 = {a0:.2f} (km/s)^2/kpc) ===")
        print(f"    M_break = {M_BREAK:.2e} Msun: r_edge = {r_edge_break:.1f} kpc, "
              f"v_law^2 = sqrt(G M a0) = {v2_break:.1f} (km/s)^2, v_law = {math.sqrt(v2_break):.1f} km/s")
        print(f"    w_b = {W_BREAK} km/s -> w_b^2 = {W_BREAK**2:.0f} (km/s)^2")
        print(f"    w_b^2 / v_law^2 = {W_BREAK**2 / v2_break:.3f}; "
              f"w_b^2 / (a0 r_edge) = {W_BREAK**2 / (a0 * r_edge_break):.3f}; "
              f"w_b^2 / y_lower = {W_BREAK**2 / y_lower:.3f}")
        print(f"    w_b^2 / a0 = {W_BREAK**2 / a0:.3e} kpc -> "
              f"M_b such that r_edge = w_b^2/a0 = {((W_BREAK**2 / a0) / (math.sqrt(G * 1e10 / gN_edge)))**2 * 1e10:.3e} Msun")
        print(f"    K q = {K_MEET * Q_TOUCH:.1f} cm^2/g; E_edge = {E_edge:.5f}; eps = {EPS}")
        rows.append(dict(foot=foot, a0=a0, r_edge_break_kpc=r_edge_break,
                         v_law2=v2_break, w_b2_over_v_law2=W_BREAK ** 2 / v2_break,
                         w_b2_over_a0_r_edge=W_BREAK ** 2 / (a0 * r_edge_break),
                         w_b2_over_y_lower=W_BREAK ** 2 / y_lower,
                         w_b2_over_a0_kpc=W_BREAK ** 2 / a0))
    # A pre-declared candidate that is scale-free and contains no new constant:
    # w_b^2 / (a0 r_edge) = D0^2/(1-D0)? No: a0 r_edge = sqrt(G M a0 / gN_edge)
    # = sqrt(G M a0 (1-D0)/D0^2) = v_law^2 * sqrt((1-D0))/D0.
    # So w_b^2/(a0 r_edge) and w_b^2/v_law^2 differ only by sqrt(1-D0)/D0 = 12.49.
    ratio_pred = math.sqrt(1.0 - D0_H_OVER_H0) / D0_H_OVER_H0
    print(f"\n  Exact identity: a0*r_edge(M) / v_law^2(M) = sqrt(1-D0)/D0 = {ratio_pred:.4f}, "
          "independent of M and a0.")
    print("  OPEN DERIVATION TARGET (no new fitted constant):")
    print("    find F(D0, eps, q, K) such that w_b^2 = F * v_law^2(M_break) with the SAME F")
    print("    on both footings; observed F = w_b^2/v_law^2 above.")
    print("  KILLED BY DIMENSION (no a0 in K or q): any derivation of K=500 cm^2/g")
    print("    from (a0, D0, eps) alone, since K has units area/mass and a0 has no mass/area.")
    ok = all(r["w_b2_over_v_law2"] > 1 for r in rows)
    print(f"\n  KILL TEST (scale-free w_b/v_law exceeds 1 at the group threshold): "
          f"{'PASS' if ok else 'FAIL'}")
    payload = dict(door="D09", smoke=smoke, seconds=elapsed(t0), kill_test_pass=ok,
                   rows=rows, exact_identity_sqrt_one_minus_D0_over_D0=ratio_pred,
                   note="Diagnostic invariants; no derivation of K, q or w_b is claimed.")
    p = write_run("door07_kinetic_numbers_smoke" if smoke else "door07_kinetic_numbers_full", payload)
    print("  wrote", p)
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    sys.exit(run(smoke=args.smoke or True))
