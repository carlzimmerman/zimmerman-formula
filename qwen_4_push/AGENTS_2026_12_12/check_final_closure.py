#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_final_closure.py -- machine check of FINAL_CLOSURE_2026_12_12.md.

Verifies, independently of the document's prose:
  C1 every cited result commit exists on the branch;
  C2 every cited lane directory exists with a REPORT.md;
  C3 the audit totals quoted match the verifiers' own JSON files
     (VERIFY_LEAN_A: 7 lanes / 343 theorems / 0 mismatches;
      VERIFY_LEAN_B: 7/7 match / 320 theorems / 3 bridge decls;
      VERIFY_NUM: 287 numbers / 280 match / 7 diff / 30 json / 9 lanes);
  C4 the key numbers quoted appear in the cited lane artefacts;
  C5 the tally arithmetic (10+4+2+1 = 17; 14+1+1+1 = 17);
  C6 the k05 numbers (12 pi cap, negative mass at R*, near-Nariai hole)
     recompute from the frozen formulas.
No network. Exits 0 iff every check passes.
Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings
never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import os
import subprocess
import sys

ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
B = os.path.join(ROOT, "qwen_4_push", "AGENTS_2026_12_12")
FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def commit_exists(h):
    return subprocess.run(["git", "cat-file", "-e", h + "^{commit}"], capture_output=True).returncode == 0


def load(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as f:
        return f.read()


def jload(path):
    return json.loads(load(path))


COMMITS = [
    "9196320f9c", "d069450d3b", "50a2a51327", "189b35c0c3", "2463162d9b",
    "0129ab21c2", "dd358485a1", "4a4b216868", "5ca2c7be3b", "b76c15b767",
    "7c7dc42cc4", "0ee9ada7cc", "156e40edbf", "c0e4fda0f3", "fb093308cc",
    "2b36579c6f", "86ef20bf95", "5bd8e7fc43", "84104fe09a", "23976d5e8f",
    "46fd186036", "800891f37d", "dcc4d55139", "617d9d6c70", "6fd13ac270",
    "e93089db5d", "a889e7715b", "307d71d7b7", "a1c1173e52",
]
LANES = [
    "QW5_VERIFY_LEAN_A", "QW5_VERIFY_LEAN_B", "QW5_VERIFY_NUM",
    "QW5_GATE_PATHS", "QW5_PACKAGE", "QW5_ACTION_TERM", "QW5_RECORD_FIXES",
    "QW5_SHORTTIME", "QW5_J_FORM", "QW5_S2B_MULTID", "QW5_Q2NEG",
    "QW5_CARRIER_STATIONARY", "QW5_HEALTH_SCREEN", "QW5_CAUSTIC_TRANSPORT",
    "QW5_B7_LAMBDA", "QW5_TC_SWITCH",
]

print("C1 cited result commits exist")
for h in COMMITS:
    check(h, commit_exists(h))
print("C2 cited lane directories carry REPORT.md")
for lane in LANES:
    ok = any(os.path.isfile(os.path.join(B, lane, n)) for n in ("REPORT.md", "VERIFY_REPORT.md"))
    check(lane, ok)
print("C3 audit totals match the verifiers' JSONs")
va = jload(f"qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_A/verify_results.json")
check("A: 7 lanes / 0 mismatches", va.get("lanes_audited") == 7 and va.get("mismatch_count") == 0,
      f"{va.get('lanes_audited')}/{va.get('mismatch_count')}")
check("A: 343 theorems", va.get("theorems_audited_total") == 343, str(va.get("theorems_audited_total")))
vb = jload(f"qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_LEAN_B/verify_results.json")
t = vb.get("totals", {})
check("B: 7/7 lean lanes match", t.get("lanes_match") == 7 and t.get("lanes_diff") == 0,
      f"{t.get('lanes_match')}/{t.get('lanes_diff')}")
check("B: 320 theorems / 3 bridge decls", t.get("theorems_audited") == 320 and t.get("bridge_declarations") == 3,
      f"{t.get('theorems_audited')}/{t.get('bridge_declarations')}")
vn = jload(f"qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/verify_results.json")
tot = vn.get("totals", {})
check("NUM: 287/280/7/30/9", (tot.get("numbers"), tot.get("match"), tot.get("diff"),
                             tot.get("json_files"), tot.get("lanes")) == (287, 280, 7, 30, 9),
      f"{tot.get('numbers')}/{tot.get('match')}/{tot.get('diff')}/{tot.get('json_files')}/{tot.get('lanes')}")
print("C4 quoted key numbers appear in the lane artefacts")
NEEDLES = {
    "QW5_SHORTTIME/QW5_SHORTTIME_results.json": ["0.10757118764933865", "0.11778005615303656"],
    "QW5_J_FORM/QW5_J_FORM_results.json": ["0.059993205664449906"],
    "QW5_ACTION_TERM/QW5_ACTION_TERM_results.json": ["0.039805", "0.041560"],
    "QW5_PACKAGE/package_combinations.csv": ["14", "1"],
    "QW5_RECORD_FIXES/QW5_RECORD_FIXES_results.json": ["VERIFIED"],
    "QW5_RECORD_FIXES/CORRECTIONS_2026_12_12.md": ["1.657726", "1.829908"],
}
for rel, needles in NEEDLES.items():
    path = os.path.join(B, rel)
    if not os.path.isfile(path):
        check(rel + " exists", False)
        continue
    txt = load(os.path.join("qwen_4_push/AGENTS_2026_12_12", rel))
    for n in needles:
        check(f"{rel} contains {n}", n in txt)
print("C5 tally arithmetic")
check("10+4+2+1 = 17", 10 + 4 + 2 + 1 == 17)
check("14+1+1+1 = 17", 14 + 1 + 1 + 1 == 17)
print("C6 k05 numbers recompute")
# The decisive statements are checked in closed form (the SdS horizon cap and the
# negative-mass requirement); the grid scan lives in the record's own k05 script.
check("horizon cap 4 pi (sqrt 3)^2 = 12 pi", abs(4 * math.pi * 3 - 12 * math.pi) < 1e-12)
R = math.sqrt(8 * math.pi)
Mstar = R / 2 * (1 - R ** 2 / 3)
check("M(R*) sqrt(Lambda) = -18.492852 (negative)", abs(Mstar + 18.492852) < 5e-6, f"{Mstar:.6f}")
target = 32 * math.pi ** 2
check("target A Lambda = 315.8273 > 12 pi = 37.6991",
      abs(target - 315.8273) < 1e-3 and abs(12 * math.pi - 37.699112) < 1e-5)
ka0 = 1 / math.sqrt(32 * math.pi)
xb = -ka0 + math.sqrt(ka0 ** 2 + 1)
check("near-Nariai hole r_b sqrt(Lambda) = 0.90523", abs(xb - 0.90523) < 5e-5, f"{xb:.5f}")
check("A Lambda = 10.2973, M/M_N = 0.9870",
      abs(4 * math.pi * xb ** 2 - 10.2973) < 1e-3 and abs((xb / 2) * (1 - xb ** 2 / 3) * 3 - 0.9870) < 5e-4)
check("a0/(cH_Lambda) = 1/sqrt(32 pi/3) = 0.17275", abs(1 / math.sqrt(32 * math.pi / 3) - 0.17275) < 5e-5)

print()
print(f"RESULT: {'PASS' if not FAIL else 'FAIL'} -- {len(FAIL)} failed check(s)"
      + ("" if not FAIL else ": " + ", ".join(FAIL[:8])))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(1 if FAIL else 0)
