#!/usr/bin/env python3
"""QW5_G0B_SURFACE / qw5_surf_twins.py

Runs every twin (must FAIL on content, exit 1) and every control (must pass, exit 0) and
writes `qw5_surf_twins.out`. A twin that passes means the criteria were wrong: the report
must say so in DEPARTURES.md.

    python3 -B qw5_surf_twins.py  -> twins 4/4 fail as required, controls 5/5 pass; exit 0

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
TW = os.path.join(HERE, "twins")
CT = os.path.join(TW, "controls")
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
               "pooled; adopts nothing; changes no gate word.")

TWINS = ["T1_surface_masquerade.py", "T2_phantom_not_once.py", "T3_label_force.py",
         "T4_fold_sign_flip.py"]
CTRLS = ["C1_null_reproduction.py", "C1b_ms_reproduction.py", "C2_analytic_fold.py",
         "C3_identity_reductions.py", "C4_benchmark_reader.py"]
OUT = []


def P(s):
    print(s, flush=True)
    OUT.append(s)


tw_ok, ct_ok = 0, 0
for name in TWINS:
    p = subprocess.run([sys.executable, "-B", os.path.join(TW, name)], capture_output=True, text=True)
    tail = [ln for ln in p.stdout.strip().splitlines() if ln.startswith(("T", " ")) or "twin" in ln.lower()]
    P(f"== TWIN {name}: exit {p.returncode} -> {'FAILED AS REQUIRED' if p.returncode == 1 else 'PASSED (criteria wrong?)'}")
    for ln in tail[-3:]:
        P(f"   {ln}")
    if p.stderr.strip():
        P(f"   stderr: {p.stderr.strip()[:400]}")
    tw_ok += 1 if p.returncode == 1 else 0
for name in CTRLS:
    p = subprocess.run([sys.executable, "-B", os.path.join(CT, name)], capture_output=True, text=True)
    tail = [ln for ln in p.stdout.strip().splitlines() if ln.startswith("C")]
    P(f"== CONTROL {name}: exit {p.returncode} -> {'PASS' if p.returncode == 0 else 'FAIL'}")
    for ln in tail[-2:]:
        P(f"   {ln}")
    if p.stderr.strip():
        P(f"   stderr: {p.stderr.strip()[:400]}")
    ct_ok += 1 if p.returncode == 0 else 0
P("")
P(f"twins failing as required: {tw_ok}/{len(TWINS)}; controls passing: {ct_ok}/{len(CTRLS)}")
P(TERMINATION)
open(os.path.join(HERE, "qw5_surf_twins.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if (tw_ok == len(TWINS) and ct_ok == len(CTRLS)) else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
