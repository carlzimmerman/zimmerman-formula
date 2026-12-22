#!/usr/bin/env python3
"""WIN1: recompute every star count printed in WINS_AND_PUBLISHING.md from files in the repository. No network.

Gaia ids are read as text, never as numbers. WIN1_MUTATE=1 adds 1 mas to every host parallax; the counts must then fail.
"""
import csv
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
B262 = ROOT / "closure_2026_12_18/WBC14_wbc13_verification"
B98 = ROOT / "closure_2026_12_18/WBC16_wbc15_verification"
SHIFT = 1.0 if os.environ.get("WIN1_MUTATE") == "1" else 0.0
fails = 0


def rows(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def check(name, got, want):
    global fails
    fails += got != want
    print("PASS" if got == want else "FAIL", name, got, "" if got == want else f"expected {want}")


def rule(pc, ec, ph, eh):
    """The parallax rule of the published 262 list (its ADDENDUM_B_PARALLAX.md)."""
    ph += SHIFT
    z = abs(pc - ph) / math.sqrt(ec ** 2 + eh ** 2 + 0.05 ** 2)
    return ph / eh >= 10 and ph >= 4.5 and pc / ec >= 5 and z < 3


num = lambda x: float(x) if x not in ("", "null", None) else None

# 1. the two published lists
dup = {r["dr4_source_id"] for r in rows(HERE / "win1_duplicates_14.csv")}
a, b = rows(B262 / "WBC14_new_v1_1.csv"), rows(B98 / "WBC16_new.csv")
check("published", (len(a), len(b)), (262, 98))
check("already catalogued", tuple(sum(r["third_sid"] in dup for r in x) for x in (a, b)), (3, 11))
check("corrected", tuple(sum(r["third_sid"] not in dup for r in x) for x in (a, b)), (259, 87))
check("rounded DR3 ids in the 98 list", sum("e+" in r["dr3_source_id"] for r in b), 97)

# 2. the velocity test of the published companions, without the 14
rv = [r for r in rows(ROOT / "closure_2026_12_20/WBC17_rv_3d_check/WBC17_rv.csv") if r["third_sid"] not in dup]
tested = [r["cls"] for r in rv if not r["cls"].startswith("NO_RV")]
check("velocity test: tested, not consistent", (len(tested), tested.count("NOT_BOUND_3D")), (49, 1))

# 3. control: the rule must return the published verdict for all 304 stars of version 1.0
old = rows(B262 / "WBC14_parallax.csv")
same = sum(rule(*(float(r[k]) for k in ("plx_C", "err_C", "plx_host", "err_host"))) == (r["PASS"] == "True") for r in old)
check("control: published verdicts returned", (same, len(old)), (304, 304))

# 4. the companions that were never published
G = {r["source_id"]: r for r in rows(HERE / "win1_gaia_dr4_values.csv")}
cand, ok, both, agree = rows(HERE / "win1_candidates_185.csv"), 0, 0, 0
for r in cand:
    c, host = G[r["third_sid"]], [G[r[k]] for k in ("sid_A", "sid_B")]
    h = [(num(x["parallax"]), num(x["parallax_error"])) for x in host]
    h = [x for x in h if x[0] is not None and x[1]]
    w = sum(1 / e ** 2 for _, e in h)
    if not rule(num(c["parallax"]), num(c["parallax_error"]), sum(p / e ** 2 for p, e in h) / w, w ** -0.5):
        continue
    ok += 1
    v, e = num(c["radial_velocity"]), num(c["radial_velocity_error"])
    hv = [(num(x["radial_velocity"]), num(x["radial_velocity_error"])) for x in host]
    hv = [x for x in hv if x[0] is not None and x[1]]
    if v is None or not e or not hv:
        continue
    both += 1
    agree += abs(v - sum(x[0] for x in hv) / len(hv)) < 3 * math.hypot(e, max(x[1] for x in hv)) + 1
check("unpublished: checked, pass the parallax rule", (len(cand), ok), (185, 179))
check("of those with velocities: tested, agree within 3 sigma + 1 km/s", (both, agree), (67, 64))
print("mutated" if SHIFT else "normal", "run:", "all pass" if not fails else f"{fails} fail")
sys.exit(1 if fails else 0)
