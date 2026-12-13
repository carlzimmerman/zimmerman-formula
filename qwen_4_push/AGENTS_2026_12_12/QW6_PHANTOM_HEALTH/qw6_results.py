#!/usr/bin/env python3
"""QW6_PHANTOM_HEALTH — merge the Lean captures into the lane's results JSON.

Reads the four captures written by build_qw6.py (qw6_build.out, qw6_axioms.out, qw6_twins.out,
qw6_anchors.out) and adds a "lean" block to QW6_PHANTOM_HEALTH_results.json.  Every number in the
block is parsed from a capture; nothing is typed by hand.

Run: python3 -B qw6_results.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
J = os.path.normpath(os.path.join(HERE, "QW6_PHANTOM_HEALTH_results.json"))


def lines(name):
    with open(os.path.normpath(os.path.join(HERE, name))) as f:
        return f.read().splitlines()


build = lines("qw6_build.out")
ax = lines("qw6_axioms.out")
tw = lines("qw6_twins.out")
an = lines("qw6_anchors.out")

mod = re.compile(r'^(\S+) exit (\d+) (\d+)s errors (\d+) sorry-warnings (\d+) source (\S+)$')
rec, lane = [], []
inlane = False
for ln in build:
    if ln.startswith('## lane modules'):
        inlane = True
        continue
    if ln.startswith('## record modules'):
        inlane = False
        continue
    m = mod.match(ln)
    if m:
        row = {"module": m.group(1), "exit": int(m.group(2)), "seconds": int(m.group(3)),
               "errors": int(m.group(4)), "sorry_warnings": int(m.group(5)), "source": m.group(6)}
        (lane if inlane else rec).append(row)

audit = [l for l in ax if l.startswith('AUDIT ')]
audit_line = audit[0] if audit else "AUDIT MISSING"
n_thm = int(re.search(r'theorems (\d+)', audit_line).group(1)) if audit else 0
n_bad = int(re.search(r'non-standard (\d+)', audit_line).group(1)) if audit else -1
axioms = [l for l in ax if re.search(r' : \[', l)]
allstd = all(l.rstrip().endswith('[propext, Classical.choice, Quot.sound]') for l in axioms)

twins = [{"name": m.group(1), "exit": int(m.group(2)),
          "verdict": "FAILS AS REQUIRED" if 'FAILS AS REQUIRED' in l else "DOES NOT FAIL AS REQUIRED"}
         for l in tw for m in [re.match(r'twin (\S+) exit (\d+) -> (\S+)', l)] if m]
ctrls = [{"name": m.group(1), "exit": int(m.group(2)),
          "verdict": "COMPILES AS REQUIRED" if 'COMPILES AS REQUIRED' in l else "DOES NOT COMPILE"}
         for l in tw for m in [re.match(r'control (\S+) exit (\d+) -> (\S+)', l)] if m]

anchor_ok = any('before = after: True' in l for l in an)
n_anchor = sum(1 for l in an if re.match(r'^[0-9a-f]{64}  ', l))
peak = [l for l in build if l.startswith('# peak child resident memory')]

res = json.load(open(J))
res["lean"] = {
    "record_modules": rec,
    "lane_modules": lane,
    "n_record_modules": len(rec),
    "n_lane_modules": len(lane),
    "audit_line": audit_line,
    "theorems": n_thm,
    "non_standard_axioms": n_bad,
    "every_theorem_standard_axioms": allstd,
    "theorems_list": [l.split(' : ')[0] for l in axioms],
    "twins": twins,
    "controls": ctrls,
    "anchors": {"record_sources": n_anchor, "unchanged": anchor_ok},
    "peak_child_rss": peak[0] if peak else "not recorded",
    "build_ok": any(l.startswith('QW6_PHANTOM_HEALTH BUILD OK') for l in build),
}
json.dump(res, open(J, "w"), indent=1, sort_keys=True)

print("lane modules:", len(lane), "| record modules:", len(rec))
print("audit:", audit_line, "| every theorem standard:", allstd)
print("twins failing:", sum(1 for t in twins if t["verdict"] == "FAILS AS REQUIRED"), "/", len(twins))
print("controls compiling:", sum(1 for c in ctrls if c["verdict"] == "COMPILES AS REQUIRED"), "/", len(ctrls))
print("anchors:", n_anchor, "record sources, unchanged:", anchor_ok)
print("peak child RSS:", peak[0] if peak else "not recorded")
print("build ok:", res["lean"]["build_ok"])
print()
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
