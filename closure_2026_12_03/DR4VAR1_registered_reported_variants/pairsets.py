#!/usr/bin/env python3
"""DR4VAR1: pair-set differences of each variant catalogue against the registered one (by unordered source_id pair).
'added' / 'lost' counts; the stage-G velocity-error Monte Carlo is re-drawn whenever the pair array changes
(Amendment 18 (f)), so part of every difference is that re-draw, not the variant's cut. Writes pairsets.json.
usage (repo root): python3 -I -B closure_2026_12_03/DR4VAR1_registered_reported_variants/pairsets.py TAG [TAG ...]"""
import csv, json, sys
from pathlib import Path

L = Path("closure_2026_12_03/DR4VAR1_registered_reported_variants")
REG = Path("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")


def pairs(p):
    with open(p) as fh:
        return {tuple(sorted((int(r["source_id1"]), int(r["source_id2"])))): float(r["sep_kAU"]) for r in csv.DictReader(fh)}


reg = pairs(REG)
out = {}
for tag in sys.argv[1:]:
    v = pairs(L / "out" / f"{tag}.csv")
    add, lost = set(v) - set(reg), set(reg) - set(v)
    out[tag] = dict(n=len(v), added=len(add), lost=len(lost), common=len(set(v) & set(reg)),
                    added_beyond_30kAU=sum(v[k] > 30 for k in add))
    print(tag, out[tag])
prev = json.loads((L / "pairsets.json").read_text()) if (L / "pairsets.json").exists() else {}
prev.update(out)
(L / "pairsets.json").write_text(json.dumps(prev, indent=1) + "\n")
