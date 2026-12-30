#!/usr/bin/env python3
"""Build and judge the Lean core of deepseek_41_flash_1214_push.

Usage: python3 deepseek_41_flash_1214_push/lean/build_lean.py

It reads the already-built Mathlib of fable_independent_2026/lean_2026
(Lean v4.34.0-rc2), compiles DeepSeek1214.lean from scratch, compiles
check_axioms.lean, and requires:
  * exit 0 and no 'sorry' in every compile step;
  * every printed theorem on exactly the three standard axioms
    [propext, Classical.choice, Quot.sound];
  * leanchecker to accept the module.
Writes only inside deepseek_41_flash_1214_push/lean/build/.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
KIT = REPO / "fable_independent_2026" / "lean_2026"
BUILD = HERE / "build"
BUILD.mkdir(exist_ok=True)

LEAN = subprocess.run(["elan", "which", "lean"], cwd=KIT, capture_output=True,
                      text=True, check=True).stdout.strip()
LEANCHECKER = str(Path(LEAN).with_name("leanchecker"))
LIBS = sorted(str(p) for p in KIT.glob(".lake/packages/*/.lake/build/lib/lean"))
LIBS.append(str(KIT / ".lake/build/lib/lean"))
ENV = {**os.environ, "LEAN_PATH": ":".join([str(BUILD)] + LIBS),
       "LEAN_NUM_THREADS": "2"}

AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
ok = True

# 1. the core
src = HERE / "DeepSeek1214.lean"
text = src.read_text()
sorries = len(re.findall(r"\bsorry\b", text))
r = subprocess.run([LEAN, "-R", str(HERE), "-o", str(BUILD / "DeepSeek1214.olean"),
                    str(src)], env=ENV, stdout=subprocess.PIPE,
                   stderr=subprocess.STDOUT, text=True)
print(f"compile DeepSeek1214.lean: exit {r.returncode}, 'sorry' in source {sorries}")
if r.returncode != 0 or sorries:
    print(r.stdout[-3000:])
    ok = False

# 2. axioms
r2 = subprocess.run([LEAN, str(HERE / "check_axioms.lean")], env=ENV,
                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
lines = [l.strip() for l in r2.stdout.splitlines() if "depends on axioms" in l]
(BUILD / "axioms.out").write_text("\n".join(lines) + "\n")
good = sum(l.endswith(AX) for l in lines)
print(f"axioms: {len(lines)} theorems printed, {good} on the three standard axioms")
if r2.returncode != 0 or not lines or len(lines) != good:
    print(r2.stdout[-3000:])
    ok = False
print("\n".join(lines))

# 3. kernel re-check
r3 = subprocess.run([LEANCHECKER, "DeepSeek1214"], env=ENV, stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT, text=True)
print(f"leanchecker DeepSeek1214: exit {r3.returncode}")
if r3.returncode != 0:
    print(r3.stdout[-3000:])
    ok = False

print(("ACCEPTED: certified core" if ok else "REJECTED: certified core"))
sys.exit(0 if ok else 1)
