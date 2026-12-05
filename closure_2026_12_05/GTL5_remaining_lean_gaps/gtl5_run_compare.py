#!/usr/bin/env python3
"""GTL5 item 2, check (i) of FROZEN_CRITERIA.md section 3: the canonical lines printed by this lane's resumed run of
RGK1's frozen rgk1_one1.py equal RGK1's committed rgk1_one1.out canonical lines character for character; and the
copies run here were byte-identical to the pin. Writes gtl5_run_compare.out and gtl5_run_facts.json (the run's own
lines used by the Lean file, read by gtl5_sources.py with their sha256).

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_run_compare.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

PIN = "16c4c513617bf6edf68961d8c529e1cccdecbcfe"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
RGK = "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/"
COPIES = ["rgk1_one1.py", "rgk1_layout_eval.py", "rgk1_layout.npz", "rgk1_layout.json", "rgk1_one1_frozen_record.py"]

errs, L = [], []
pin_out = subprocess.check_output(["git", "show", "%s:%s" % (PIN, RGK + "rgk1_one1.out")], cwd=ROOT).decode().split("\n")
new_out = open(os.path.join(HERE, "work", "rgk1_one1.out")).read().split("\n")   # DEPARTURES D2
for f in COPIES:
    a = hashlib.sha256(open(os.path.join(HERE, "work" if f.endswith("frozen_record.py") else "", f), "rb").read()).hexdigest()
    b = hashlib.sha256(subprocess.check_output(["git", "show", "%s:%s" % (PIN, RGK + f)], cwd=ROOT)).hexdigest()
    L.append("copy %-22s %s  pin %s  %s" % (f, a[:16], b[:16], "EQUAL" if a == b else "DIFFERS"))
    if a != b:
        errs.append("copy %s differs from the pin" % f)
canon_pin = [l for l in pin_out if l.startswith("canonical|") or l.startswith("KA-N [canonical]") or l.startswith("[canonical]")]
canon_new = [l for l in new_out if l.startswith("canonical|") or l.startswith("KA-N [canonical]") or l.startswith("[canonical]")]
L.append("canonical lines: committed %d, this run %d" % (len(canon_pin), len(canon_new)))
for i, (a, b) in enumerate(zip(canon_pin, canon_new)):
    same = a == b
    L.append("  %s %s" % ("SAME" if same else "DIFF", b[:110]))
    if not same:
        errs.append("canonical line %d differs:\n    committed: %s\n    this run : %s" % (i, a, b))
if len(canon_pin) != len(canon_new):
    errs.append("canonical line counts differ")
alt = [l for l in new_out if l.startswith("alt|") or l.startswith("KA-N [alt]") or l.startswith("[alt]")]
L.append("alt lines printed by this run (frozen run, completed):")
L += ["  " + l for l in alt]
facts = []
for i, l in enumerate(new_out, 1):
    m = re.match(r"KA-N \[(canonical|alt)\]: (\d+) of 300 outside the frozen line", l)
    if m:
        f = m.group(1)
        facts.append(["run.%s.kan.out" % f[0], m.group(2), "count", f, "RUNO", i, m.group(0)])
    m = re.match(r"\[(canonical|alt)\] FROZEN READING of row 13: ([A-Z ]+?)(?: \(|$)", l)
    if m:
        f = m.group(1)
        facts.append(["run.%s.word" % f[0], m.group(2).strip(), "word", f, "RUNO", i,
                      "[%s] FROZEN READING of row 13: %s" % (f, m.group(2).strip())])
    m = re.match(r"alt\|(Ec3_ownonly|ONE1_layout)\s+gate .*; KA (PASS|FAIL)$", l)
    if m:
        facts.append(["run.a.ka.%s" % m.group(1), m.group(2), "word", "alt", "RUNO", i, "; KA " + m.group(2)])
# the long output of the resumed run: alt KA-O1 and KA-O2 lines (reported, not used in Lean)
LONG = open(os.path.join(HERE, "rgk1_one1.out")).read().split("\n")
L.append("resumed run's own output (rgk1_one1.out), alt known answers:")
L += ["  " + l.strip()[:150] for l in LONG if "KA-O" in l and LONG.index(l) > [j for j, x in enumerate(LONG) if x.startswith("[alt] X")][0]]
json.dump(facts, open(os.path.join(HERE, "gtl5_run_facts.json"), "w"), indent=1)
L.append("run facts written: %d" % len(facts))
L += ["ERROR " + e for e in errs]
L.append("RUN COMPARE PASSES" if not errs else "RUN COMPARE FAILS")
hdr = ["GTL5 item 2: RGK1's frozen row-13 run, completed on alt (rgk1_one1.py resumed unchanged from its checkpoint).",
       "A certificate checks the step from the quoted numbers to the word, not the numbers. Adopts nothing.", ""]
open(os.path.join(HERE, "gtl5_run_compare.out"), "w").write("\n".join(hdr + L) + "\n")
print("\n".join(hdr + L))
sys.exit(1 if errs else 0)
