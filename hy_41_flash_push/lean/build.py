#!/usr/bin/env python3
"""Compile the hy_41_flash_push first-principles Lean chain from source into an
isolated temp folder, check standard axioms and zero holes, and run MUTATE twins.

Reads the Mathlib pin at fable_independent_2026/lean_2026 without writing into it.
Usage: python3 -B hy_41_flash_push/lean/build.py [whole|mutate]
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
KIT = REPO / "fable_independent_2026" / "lean_2026"
LEAN = subprocess.run(["elan", "which", "lean"], cwd=KIT, capture_output=True,
                      text=True, check=True).stdout.strip()
LIBS = sorted(str(p) for p in KIT.glob(".lake/packages/*/.lake/build/lib/lean"))
AXIOMS = "depends on axioms: [propext, Classical.choice, Quot.sound]"
SRC = sorted(HERE.glob("FP*.lean"))
NAMES = {f.stem: f for f in SRC}
NEEDS = {n: [i for i in re.findall(r"^import (FP\S+)", f.read_text(), re.M)
             if i in NAMES] for n, f in NAMES.items()}


def compile_one(name, outdir, extra_env=None):
    cmd = [LEAN, "-R", str(HERE), "-o", str(outdir / (name + ".olean")), str(NAMES[name])]
    env = {**os.environ, "LEAN_PATH": ":".join([str(outdir)] + LIBS),
           "LEAN_NUM_THREADS": "2"}
    if extra_env:
        env.update(extra_env)
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return r.returncode, r.stdout + r.stderr


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "whole"
    out = Path(tempfile.mkdtemp(prefix="fp_lean_"))
    ok = True
    for n in NAMES:
        if n.endswith("_MUTATE"):
            continue
        rc, txt = compile_one(n, out)
        holes = txt.count("sorry")
        print(f"{n:24s} exit={rc} holes={holes}", flush=True)
        if rc != 0 or holes:
            ok = False
            print(txt[-3000:])
            break
        for line in txt.splitlines():
            if "depends on axioms:" in line and not line.endswith(AXIOMS):
                print("  BAD AXIOMS:", line)
                ok = False
    if ok and mode in ("whole", "mutate"):
        mut = [n for n in NAMES if n.endswith("_MUTATE")]
        if not mut:
            print("no MUTATE file found")
        for n in mut:
            rc, txt = compile_one(n, out)
            errs = len(re.findall(r"error", txt))
            print(f"{n:24s} exit={rc} errors={errs} (must be non-zero)")
            if rc == 0:
                ok = False
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
