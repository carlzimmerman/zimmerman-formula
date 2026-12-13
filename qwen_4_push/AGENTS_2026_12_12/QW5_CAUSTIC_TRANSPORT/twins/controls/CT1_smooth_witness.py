#!/usr/bin/env python3
"""CONTROL CT1 — the smooth witness (P9 of the lane's committed theory script).  Must
exit 0: off the caustic the Reynolds identity holds and its shell discretisation
converges.  The control re-runs the committed implementation, not a copy.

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
ok = (r.returncode == 0) and bool(re.search(r"P9 PASS", r.stdout))
print(f"CT1 qw5_ct_theory.py exit {r.returncode}; P9 PASS present: {bool(re.search(r'P9 PASS', r.stdout))}")
print(f"CT1 {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
