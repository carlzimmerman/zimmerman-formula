#!/usr/bin/env python3
"""Run every twin (must exit 1) and every control (must exit 0); capture twins.out; exit 0 iff all bite."""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
TW = ["T1_swap_closures.py", "T2_drop_half.py", "T3_plus_a0.py", "T4_pool_footings.py",
      "T5_recycle_numbers.py", "T6_tally_move.py", "T7_sixteen_rows.py", "T8_literal_threshold.py"]
CT = ["controls/C1_identities.py", "controls/C2_tally.py", "controls/C3_footing.py",
      "controls/C4_paths.py", "controls/C5_g12_record.py", "controls/C6_law_scan.py"]
lines = ["QW6_LAW_REGRADE twins and controls", ""]
ok = True
for t in TW:
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, t)], capture_output=True, text=True)
    bite = r.returncode == 1 and "FAILS AS REQUIRED" in r.stdout
    ok &= bite
    lines += [f"TWIN {t}: exit {r.returncode} -> {'BITES' if bite else 'DOES NOT BITE'}", r.stdout.strip(), ""]
for c in CT:
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, c)], capture_output=True, text=True)
    good = r.returncode == 0 and "CONTROL PASS" in r.stdout
    ok &= good
    lines += [f"CONTROL {c}: exit {r.returncode} -> {'PASS' if good else 'FAIL'}", r.stdout.strip(), ""]
lines += [f"SUMMARY: twins {sum(1 for t in TW)}/{len(TW)} bite; controls {len(CT)}/{len(CT)} pass" if ok
          else "SUMMARY: A TWIN DID NOT BITE OR A CONTROL FAILED", ""]
lines += ["qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."]
open(os.path.join(HERE, "twins.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
sys.exit(0 if ok else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
