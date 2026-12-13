#!/usr/bin/env python3
"""CONTROL C6 -- every lane script compiles (python -m py_compile, exit 0).

Walks the lane folder for *.py (scripts/, twins/, twins/controls/) and compiles each to a
throwaway cache directory. Exit 0 iff every file compiles.

Run from the repository root:
    python3 -B .../twins/controls/C6_compile.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import os
import py_compile
import sys
import tempfile

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    files = []
    for root, _, names in os.walk(LANE):
        if "_scratch" in root or "__pycache__" in root:
            continue
        for n in sorted(names):
            if n.endswith(".py"):
                files.append(os.path.join(root, n))
    files.sort()
    bad = 0
    with tempfile.TemporaryDirectory() as td:
        for f in files:
            out = os.path.join(td, os.path.basename(f) + ".pyc")
            try:
                py_compile.compile(f, cfile=out, doraise=True)
                print("COMPILES  %s" % os.path.relpath(f, LANE))
            except Exception as exc:
                print("FAIL      %s : %r" % (os.path.relpath(f, LANE), exc))
                bad += 1
    print()
    print("C6: %d files, %d failed" % (len(files), bad))
    print("C6 %s" % ("PASS" if bad == 0 else "FAIL"))
    print(TERM)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
