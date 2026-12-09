#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
puzzle_lean_check.py -- compile PUZZLE.lean and PUZZLE_MUTATE.lean and certify the
certificate.

Checks, in this order:
  1. the clean file compiles (exit 0);
  2. its output has no `sorryAx` and no `error`;
  3. every `depends on axioms:` line is a subset of
     {propext, Classical.choice, Quot.sound};
  4. all nine expected theorem names appear in the `#print axioms` output;
  5. the source holds no `sorry` token in a proof term;
  6. the mutant file FAILS to compile (exit != 0), i.e. the certificate bites.

The compile is over cached Mathlib and can take several minutes per file; run it in
the background if the parent's window is short.  Exit 0 iff every check passes.

No network.
"""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
LEAN_PROJ = os.path.join(REPO, "fable_independent_2026", "lean_2026")
LEAN = os.environ.get("LEAN_BIN", "lean")
CLEAN = os.path.join(HERE, "PUZZLE.lean")
MUT = os.path.join(HERE, "PUZZLE_MUTATE.lean")

EXPECTED = [
    "bandpass_pos", "bandpass_lt_one", "bandpass_sym", "bandpass_single_crossing",
    "no_bandpass_fits_WB_Pal4_105", "no_bandpass_fits_WB_105_SPARC",
    "charge_ratio_deriv_zero", "comoving_charge_conserved", "charge_is_first_integral",
]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

def lean_path():
    dirs = []
    for rel in [".lake/build/lib/lean"]:
        d = os.path.join(LEAN_PROJ, rel)
        if os.path.isdir(d):
            dirs.append(os.path.abspath(d))
    pk = os.path.join(LEAN_PROJ, ".lake", "packages")
    if os.path.isdir(pk):
        for name in sorted(os.listdir(pk)):
            d = os.path.join(pk, name, ".lake", "build", "lib", "lean")
            if os.path.isdir(d):
                dirs.append(os.path.abspath(d))
    return os.pathsep.join(dirs)

def run(path):
    env = dict(os.environ)
    env["LEAN_PATH"] = lean_path()
    p = subprocess.run([LEAN, path], cwd=LEAN_PROJ, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout

def parse_axioms(out):
    lines = {}
    for ln in out.splitlines():
        if "depends on axioms:" in ln:
            name = ln.split("'")[1] if "'" in ln else ln.split()[0]
            body = ln.split("depends on axioms:", 1)[1].strip()
            body = body.strip("[]").strip()
            ax = {a.strip() for a in body.split(",") if a.strip()}
            lines[name] = ax
    return lines

def main():
    ok = True
    print("=" * 78)
    print("PUZZLE Lean check")
    print("=" * 78)
    print(f"lean project: {LEAN_PROJ}")
    print(f"LEAN_PATH entries: {len(lean_path().split(os.pathsep))}")
    print()

    # source sorry audit (proof terms; the files have no prose 'sorry')
    for f in (CLEAN, MUT):
        src = open(f, encoding="utf-8").read()
        n = src.count("sorry")
        print(f"source sorry tokens in {os.path.basename(f)}: {n}")
        if f == CLEAN and n != 0:
            ok = False

    print("\n[1] clean file", os.path.basename(CLEAN))
    rc, out = run(CLEAN)
    print(f"    exit {rc}; output lines {len(out.splitlines())}")
    if rc != 0:
        ok = False
        print("    FAIL: clean file did not compile")
    if "sorryAx" in out:
        ok = False
        print("    FAIL: sorryAx in the output")
    if "error(" in out or "error:" in out:
        ok = False
        print("    FAIL: an error line is present")
    ax = parse_axioms(out)
    for name, s in ax.items():
        bad = s - ALLOWED
        print(f"    {name}: {sorted(s)}" + (f"  BAD {sorted(bad)}" if bad else ""))
        if bad:
            ok = False
    missing = [n for n in EXPECTED if n not in ax]
    if missing:
        ok = False
        print(f"    FAIL: missing axiom lines for {missing}")
    if len(ax) != len(EXPECTED):
        print(f"    note: {len(ax)} axiom lines for {len(EXPECTED)} expected theorems")

    print("\n[2] mutant file", os.path.basename(MUT))
    rcm, outm = run(MUT)
    print(f"    exit {rcm} (expected != 0)")
    if rcm == 0:
        ok = False
        print("    FAIL: the mutant compiled; the certificate does not bite")
    else:
        first = ""
        for ln in outm.splitlines():
            if "error" in ln:
                first = ln.strip()
                break
        print(f"    first error: {first[:200]}")

    print()
    if ok:
        print("PUZZLE LEAN CHECK: PASS (clean exit 0, axioms subset, mutant exit != 0).")
        return 0
    print("PUZZLE LEAN CHECK: FAIL")
    return 1

if __name__ == "__main__":
    sys.exit(main())
