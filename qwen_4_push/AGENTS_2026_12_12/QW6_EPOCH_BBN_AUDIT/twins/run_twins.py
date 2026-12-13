#!/usr/bin/env python3
"""Run the three twins; each must exit non-zero and print FAILS AS REQUIRED."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "twins.out")
TWINS = ["T1_signflip.py", "T2_drop_a6.py", "T3_p0.py"]
lines = ["TWIN RUNNER QW6_EPOCH_BBN_AUDIT — each twin must fail on content"]
ok = True
for name in TWINS:
    path = os.path.join(HERE, name)
    proc = subprocess.run([sys.executable, "-B", path], capture_output=True, text=True)
    marker = "FAILS AS REQUIRED" in proc.stdout
    good = proc.returncode != 0 and marker
    ok = ok and good
    lines.append(f"  {name}: exit={proc.returncode} marker={'YES' if marker else 'NO'} "
                 f"-> {'FAILS AS REQUIRED' if good else 'CRITERIA FAILURE'}")
    tail = [ln for ln in proc.stdout.splitlines() if "frozen criterion violated" in ln]
    if tail:
        lines.append(f"    {tail[0]}")
lines.append(f"TWIN SUMMARY: {'3/3 FAIL AS REQUIRED' if ok else 'FAIL'}")
lines.append("termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
