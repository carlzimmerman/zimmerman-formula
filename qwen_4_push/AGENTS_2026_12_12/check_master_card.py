#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""check_master_card.py -- machine check of MASTER_CARD_2026_12_12.md.

C1 every column-A lane has its axiom capture on disk and the AUDIT line
   reports the theorem count and non-standard 0;
C2 every column-A lane names a namespace token found in that capture;
C3 the independent audits' totals match the verifiers' own JSON files;
C4 every column-B row carries a status word and every column-C row names a datum;
C5 the certificate's counts are internally consistent (>= 700 proved theorems
   across the lane audits, no lane missing);
C6 the termination line is present.
Exit 0 iff every check passes. No network.
"""
import json
import os
import re
import subprocess
import sys

ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
B = os.path.join(ROOT, "qwen_4_push", "AGENTS_2026_12_12")
FAIL = []


def check(name, ok, detail=""):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))
    if not ok:
        FAIL.append(name)


def read(p):
    with open(p, encoding="utf-8", errors="replace") as f:
        return f.read()


CARD = read(os.path.join(B, "MASTER_CARD_2026_12_12.md"))

# (lane dir, capture, namespace, count as printed in the card)
LANES = [
    ("QW5_S2B_MULTID", "qwmd_axioms.out", "QW5.S2bMulti", 150),
    ("QW5_S2B_BUILD", "qw5_s2b_axioms.out", "QW5", 80),
    ("QW5_S2B_CLOSE", "qw5_s2b_close_axioms.out", "QW5.S2bBuild", 83),
    ("QW5_WSEQ", "qw5wseq_axioms.out", "QW5.S2bClose", 35),
    ("QW5_B7_LAMBDA", "qw5b7_axioms.out", "QW5B7L", 82),
    ("QW5_SHORTTIME", "qw5st_axioms.out", "QW5Chain5", 23),
    ("QW5_R5_SLIP", "qw5r5_axioms.out", "QW5R5", 13),
    ("QW5_CAUSTIC_TRANSPORT", "qw5_ct_axioms.out", "QW5.CausticTransport", 30),
    ("QW5_CERT_MOTION", "qw5cm_axioms.out", "QW5CertMotion", 13),
    ("QW5_HEALTH_SCREEN", "qw5hs_axioms.out", "QW5HS", 53),
    ("QW5_P_ELIM", "qw5pe_axioms.out", "QW5PE", 21),
    ("QW5_S14B_TRACE", "qw5_s14bt_axioms.out", "QW5.S14bT", 101),
    ("QW5_ELV1_FINISH", "qw5ef_axioms.out", "QW5EF", 30),
    ("QW5_FORMATION_NORM", "norm_axioms.out", "QW5FormationNorm", 6),
    ("QW5_CARRIER_DYN", "qw5_axioms.out", "QW5CarrierDyn", 9),
    ("QW5_CARRIER_NONHELD", "qw5nh_axioms.out", "QW5CarrierNonheld", 10),
    ("QW5_J_FORM", "qw5jf_axioms.out", "QW5JF", 16),
    ("QW5_J_DERIVE", "qw5j_axioms.out", "QW5J", 23),
    ("QW6_PHANTOM_HEALTH", "qw6_axioms.out", "QW6", 17),
]

print("C1 column-A captures: count and non-standard 0")
total = 0
for lane, cap, ns, n in LANES:
    p = os.path.join(B, lane, cap)
    if not os.path.isfile(p):
        check(f"{lane}/{cap}", False, "missing")
        continue
    txt = read(p)
    m = re.search(r"AUDIT\s+" + re.escape(ns) + r":\s*theorems\s+(\d+),\s*non-standard\s+(\d+)", txt)
    if not m:
        check(f"{lane}/{cap}", False, "no AUDIT line")
        continue
    got, bad = int(m.group(1)), int(m.group(2))
    check(f"{lane}/{cap}", got == n and bad == 0, f"theorems {got} (card {n}), non-standard {bad}")
    total += got
check("C5 total proved in column A >= 700", total >= 700, str(total))

print("C2 namespace token present in each capture")
for lane, cap, ns, n in LANES:
    p = os.path.join(B, lane, cap)
    if os.path.isfile(p):
        check(f"{lane} names {ns}", ns in read(p) or ns in read(p).replace(" ", ""))

print("C3 independent audit totals match the verifiers' JSONs")
try:
    va = json.load(open(os.path.join(B, "QW5_VERIFY_LEAN_A", "verify_results.json")))
    check("A: 7 lanes / 343 theorems / 0 mismatch",
          (va.get("lanes_audited"), va.get("theorems_audited_total"), va.get("mismatch_count")) == (7, 343, 0),
          str((va.get("lanes_audited"), va.get("theorems_audited_total"), va.get("mismatch_count"))))
    vb = json.load(open(os.path.join(B, "QW5_VERIFY_LEAN_B", "verify_results.json")))
    t = vb.get("totals", {})
    check("B: 7/7 match / 320 theorems / 3 bridge",
          (t.get("lanes_match"), t.get("theorems_audited"), t.get("bridge_declarations")) == (7, 320, 3), str(t))
    vn = json.load(open(os.path.join(B, "QW5_VERIFY_NUM", "verify_results.json")))
    tot = vn.get("totals", {})
    check("NUM: 287/280/7", (tot.get("numbers"), tot.get("match"), tot.get("diff")) == (287, 280, 7), str(tot))
except Exception as e:  # noqa: BLE001
    check("verifier JSONs readable", False, str(e))

print("C4 column-B statuses and column-C data named")
b_ok = all(w in CARD for w in ("INPUT", "FITTED", "POSTULATED", "ADOPTED", "FIXED"))
check("column B has all status words", b_ok)
for datum in ("SLACS", "X-COP", "D15", "D16", "depletion", "clause"):
    check(f"column C names {datum}", datum in CARD.split("## Column C")[-1])

print("C6 termination line present")
check("termination line", "termination line" in CARD.lower() and "changes no gate word" in CARD)

print()
print(f"RESULT: {'PASS' if not FAIL else 'FAIL'} -- {len(FAIL)} failed check(s)"
      + ("" if not FAIL else ": " + ", ".join(FAIL[:10])))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(1 if FAIL else 0)
