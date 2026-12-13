#!/usr/bin/env python3
"""CONTROL CT4 — QW4's K4 identity reproduced with this lane's own D8 implementation (P8
of the committed record script).  Must exit 0: corrected `I/Delta Q in [0.75,1.25]` on
all six committed CSD1 S-cos runs, the slipped form <= 0.65.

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
ok = (r.returncode == 0) and bool(re.search(r"P8 PASS", r.stdout))
print(f"CT4 qw5_ct_record.py exit {r.returncode}; P8 PASS present: {bool(re.search(r'P8 PASS', r.stdout))}")
print(f"CT4 {'PASS' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
