"""BHR1 addendum A1: merge Q1a (nss_masses, m2_lower > 3) with Q1b (gaia_source + nss_two_body_orbit by id) into
<raw>/q1_candidates.csv, matching the orbit row on solution_id when present (departure D-A1-2: the one-join query was
aborted server-side). No network.   BHR1_RAW=<raw dir> python3 -I bhr1_a1_merge.py"""
import csv, os
from pathlib import Path
R = Path(os.environ["BHR1_RAW"])
ma = list(csv.DictReader(open(R / "q1a_masses.csv")))
ob = {}
for p in sorted(R.glob("q1b_*.csv")):
    for r in csv.DictReader(open(p)): ob.setdefault(r["source_id"], []).append(r)
out = []
for m in ma:
    cands = ob.get(m["source_id"], [])
    best = [r for r in cands if r["o_solution_id"] == m["solution_id"]] or [r for r in cands if r["semi_major_axis"]] or cands
    if not best: continue
    row = dict(best[0]); row.update(m)
    if not row["m2"]: row["m2"] = row["m2_lower"]; row["m2_is_lower_bound"] = "1"
    else: row["m2_is_lower_bound"] = "0"
    out.append(row)
keys = list(out[0].keys())
with open(R / "q1_candidates.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(out)
print(len(ma), "mass rows ->", len(out), "merged")
