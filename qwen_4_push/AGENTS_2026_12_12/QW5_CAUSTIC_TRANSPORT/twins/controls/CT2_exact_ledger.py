#!/usr/bin/env python3
"""CONTROL CT2 — the exact rational ledger (P2 of the committed theory script).  Must
exit 0: `Delta Q = q_in - q_out` exactly in Fraction arithmetic on every draw.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
r = subprocess.run([sys.executable, "-B", os.path.join(LANE, "qw5_ct_theory.py")],
                   capture_output=True, text=True, cwd=LANE)
ok = (r.returncode == 0) and bool(re.search(r"P2 PASS", r.stdout))
print(f"CT2 qw5_ct_theory.py exit {r.returncode}; P2 PASS present: {bool(re.search(r'P2 PASS', r.stdout))}")
print(f"CT2 {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
