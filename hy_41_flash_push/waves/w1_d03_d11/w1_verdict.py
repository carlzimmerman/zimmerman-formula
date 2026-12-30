#!/usr/bin/env python3
"""Assemble the D03 + D11 lane verdict from the two run files, mechanically.

No verdict is typed by hand: verdict() reads only the boolean kill tests written by
w1_d03_thindisc_obstacle.py and w1_d11_light_and_ring.py, which were themselves computed
against the kill lines frozen in FROZEN_CRITERIA.md before the graded runs.

Usage:  python3 -B -W ignore w1_verdict.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common_w1 import write_json, header

RUNS = os.path.join(HERE, "runs")


def verdict(k):
    """FROZEN_CRITERIA.md section 6: geometry verdict from K1 and K5."""
    if not k.get("K1_obstacle_exists", False):
        return "OBSTACLE FAILS"
    if k.get("K5_ring", False):
        return "OBSTACLE HOLDS, RING HOLDS"
    return "OBSTACLE HOLDS, RING WRONG"


def obs_verdict(k):
    return ("edge matches WLS1's lone-galaxy light" if k.get("K7_WLS1") else
            "edge does not match WLS1's lone-galaxy light") + "; " + \
           ("and mends G11a's printed light" if k.get("K8_part7") else
            "but does NOT mend G11a's printed light")


def main():
    header("lane verdict, assembled from the frozen kill tests", "D03+D11", True)
    a = json.load(open(os.path.join(RUNS, "w1_d03_thindisc_obstacle.json")))
    b = json.load(open(os.path.join(RUNS, "w1_d11_light_and_ring.json")))
    k = dict(a["kills"])
    k.update(b["kills"])
    rows = []
    for name, key in (("K1 free boundary exists (2-D, finite radius)", "K1_obstacle_exists"),
                      ("K2 boundary sharp at eps=0.003", "K2_sharp"),
                      ("K3 mass fraction robust to eps=0.003", "K3_eps_robust"),
                      ("K4 mass fraction robust to smoothing E(D)", "K4_smoothing_robust"),
                      ("K5 a ring carries the cold mass (A_ring>=0.30)", "K5_ring"),
                      ("K6 r_edge ~ M_b^1/2", "K6_sqrtM"),
                      ("K7 D03 edge matches WLS1 far/near light", "K7_WLS1"),
                      ("K8 D03 edge mends EVP1 part 7 (chi2<=73.68)", "K8_part7"),
                      ("K9 exact cusp beats R2 delta-shell", "K9_exact_beats_shell")):
        rows.append((name, bool(k.get(key)), key))
    print("  " + "-" * 74)
    for name, ok, key in rows:
        print(f"  {name:52s} {'PASS' if ok else 'FAIL'}")
    v = verdict(k)
    o = obs_verdict(k)
    print("  " + "-" * 74)
    print(f"  GEOMETRY VERDICT: {v}")
    print(f"  OBSERVATION:      {o}")
    print(f"  numbers behind them: K3 shift {k['K3_shift']:+.4f}, K4 shift {k['K4_shift_at_0.75']:+.4f},"
          f" J2 {k['K2_J2_measured']:.3f}, A_ring {min(k['K5_A_ring']):.4f},"
          f" sqrtM {k['K6_exponents']}")
    for foot in ("canonical", "alt"):
        g = b["light"][foot]
        print(f"  [{foot}] Q(law)={g['M1_law']['Q_far_over_near']:.3f}, "
              f"Q(edge)={g['M4_edge_eps3']['Q_far_over_near']:.3f}, "
              f"Q(R2 shell)={g['M5_R2_delta_shell']['Q_far_over_near']:.3f}, "
              f"chi2(edge)={g['M4_edge_eps3']['part7_chi2']:.1f}, "
              f"chi2(R2 shell)={g['M5_R2_delta_shell']['part7_chi2']:.1f}")
    p = write_json("w1_verdict", dict(kills=k, geometry_verdict=v, observation=o,
                                      table=[(n, bool(ok), key) for n, ok, key in rows]))
    print("  wrote", p)
    return 0


if __name__ == "__main__":
    sys.exit(main())
