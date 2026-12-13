#!/usr/bin/env python3
"""CONTROL CT3 — the record ledger replay (P3 of the committed record script).  Must
exit 0: the committed QW5_G0B_SURFACE `P7_rows` close at `Delta Q = q_in - q_out` to
`<= 1e-12` relative.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
r = subprocess.run([sys.executable, "-B", os.path.join(LANE, "qw5_ct_record.py")],
                   capture_output=True, text=True, cwd=LANE)
ok = (r.returncode == 0) and bool(re.search(r"P3 PASS", r.stdout))
print(f"CT3 qw5_ct_record.py exit {r.returncode}; P3 PASS present: {bool(re.search(r'P3 PASS', r.stdout))}")
print(f"CT3 {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
