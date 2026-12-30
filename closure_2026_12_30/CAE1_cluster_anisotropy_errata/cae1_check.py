#!/usr/bin/env python3
"""CAE1: the arithmetic of the version 2 errata of the cluster anisotropy note, and a check that the errata block
prints the same numbers.

Inputs are literals copied from published tables:
  LEE  = H. Lee (2026), DOI 10.5281/zenodo.24962904, Tables 2, 3 and 4: the shift of xi = <v^2>^2 / (G M a0) in
         modified inertia against modified gravity on the same orbits, in per cent.
  OWN  = the numbers of version 1 of the note and of lane C1 of real_research/RUN_NEXT_DOORS_RESULTS_2026-07.md.
At a measured <v^2> the inferred mass goes as 1/xi, so the mass ratio is 1 / (1 + shift).

Usage: python3 cae1_check.py            exit 0 only if every check passes
       python3 cae1_check.py --mutate   one input is changed on purpose; exit 0 only if a check then FAILS
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KERNELS = ["p1", "p2", "p4", "exp"]
LEE = {  # per cent
    ("plummer", 0.0): {"p1": -4.69, "p2": 0.40, "p4": 2.23, "exp": 1.29},      # Table 3
    ("plummer", 0.5): {"p1": -6.91, "p2": 0.60, "p4": 3.37, "exp": 1.94},      # Table 3
    ("plummer", 1.0): {"p1": -13.13, "p2": 1.20, "p4": 6.92, "exp": 3.93},     # Tables 2 and 3
    ("hernquist", 1.0): {"p1": -33.79, "p2": 2.93, "p4": 15.77, "exp": 10.18},  # Table 2 and abstract
}
GAMMA_P2 = {0.25: -9.40, 0.50: -17.24, 1.00: -28.24}                            # Table 4, Plummer, p = 2
OWN = {"iso": 2.15, "v1_low": 2.8, "v1_high": 3.0, "july": 2.37}
bad = []


def check(name, ok, note=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("  " + note if note else ""))
    if not ok:
        bad.append(name)


def mass(shift_percent):
    return 1.0 / (1.0 + shift_percent / 100.0)


def pct(ratio):
    return 100.0 * (ratio - 1.0)


def main():
    mutate = "--mutate" in sys.argv
    lee = {k: dict(v) for k, v in LEE.items()}
    if mutate:
        lee[("hernquist", 1.0)]["p4"] = 1.577        # the planted fault: a slipped decimal point
        print("MUTATED: Hernquist p = 4 shift set to +1.577 per cent")

    # 1. the sign pattern
    for key, row in lee.items():
        check(f"{key}: p = 1 needs more mass, the other three less",
              row["p1"] < 0 and all(row[k] > 0 for k in ("p2", "p4", "exp")))
    check("the two-variable form brings p = 2 back to more mass", all(v < 0 for v in GAMMA_P2.values()))

    # 2. the sizes quoted in the block
    m = {k: {q: mass(s) for q, s in row.items()} for k, row in lee.items()}
    saving = {k: max(-pct(v) for v in row.values()) for k, row in m.items()}
    big = max(saving, key=saving.get)
    print("mass ratios, radial orbits only:",
          {k[0]: {q: round(v, 4) for q, v in row.items()} for k, row in m.items() if k[1] == 1.0})
    check("largest saving of mass is Hernquist, radial only, about 14 per cent",
          big == ("hernquist", 1.0) and 13.0 < saving[big] < 15.0, f"{saving[big]:.2f}")
    s05 = saving[("plummer", 0.5)]
    check("largest saving at beta = +0.5 on Plummer is about 3 per cent", 2.5 < s05 < 3.5, f"{s05:.2f}")
    p1 = pct(m[("plummer", 0.5)]["p1"])
    check("p = 1 at beta = +0.5 on Plummer is +7.4 per cent", abs(p1 - 7.4) < 0.05, f"{p1:.2f}")
    tilt = {q: pct(m[("plummer", 0.5)][q] / m[("plummer", 0.0)][q]) for q in KERNELS}
    want = {"p1": 2.4, "p2": -0.2, "p4": -1.1, "exp": -0.6}
    check("tilt of the mass from beta = 0 to +0.5: +2.4, -0.2, -1.1, -0.6 per cent",
          all(abs(tilt[q] - want[q]) < 0.05 for q in KERNELS), str({q: round(v, 2) for q, v in tilt.items()}))
    check("a residual of a factor two is far beyond the largest saving", 2.0 * (1 - saving[big] / 100.0) > 1.7)

    # 3. this work's own numbers
    lo, hi = pct(OWN["v1_low"] / OWN["iso"]), pct(OWN["v1_high"] / OWN["iso"])
    check("version 1's rise is +30 to +40 per cent", abs(lo - 30) < 1 and abs(hi - 40) < 1, f"{lo:.1f} to {hi:.1f}")
    j = pct(OWN["july"] / OWN["iso"])
    check("the July evaluation is +10 per cent", abs(j - 10) < 0.5, f"{j:.1f}")
    r1 = (OWN["v1_low"] - OWN["iso"]) / (OWN["july"] - OWN["iso"])
    r2 = (OWN["v1_high"] - OWN["iso"]) / (OWN["july"] - OWN["iso"])
    check("it is three to four times shallower", 2.9 < r1 < 3.1 and 3.8 < r2 < 4.0, f"{r1:.2f} to {r2:.2f}")
    check("modified gravity: G M a0 = (9/4) <v^2>^2, and 81/4 for a dispersion along one axis",
          abs(1 / (4 / 9) - 9 / 4) < 1e-12 and abs(9 * 9 / 4 - 81 / 4) < 1e-12)

    # 4. the block prints these inputs
    block = open(os.path.join(HERE, "CAE1_BLOCK.md"), encoding="utf-8").read().replace("\u2212", "-")
    for key, row in LEE.items():
        for q, s in row.items():
            check(f"the block prints {key} {q}", f"{s:+.2f}%".replace("+-", "-") in block
                  or f"{s:.2f}%" in block, f"{s:+.2f}")
    for s in (GAMMA_P2[0.25], GAMMA_P2[1.00]):
        check(f"the block prints the two-variable value {s}", f"{s:.2f}%" in block)
    for word in ("+30% to +40%", "+10%", "+7.4%", "about 14%", "about 3%", "+2.4%", "-0.2%", "-1.1%", "-0.6%", "9/4",
                 "10.5281/zenodo.24962904", "10.5281/zenodo.21104820"):
        check(f"the block carries '{word}'", word in block)
    check("no placeholder but the date is left in the block", not re.search(r"TODO|XXX|\{(?!WHEN\})", block))

    if mutate:
        print("MUTATION CAUGHT" if bad else "MUTATION NOT CAUGHT")
        return 0 if bad else 1
    print("ALL CHECKS PASS" if not bad else f"{len(bad)} CHECK(S) FAILED")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
