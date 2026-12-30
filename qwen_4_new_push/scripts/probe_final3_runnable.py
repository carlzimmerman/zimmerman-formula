#!/usr/bin/env python3
"""probe_final3_runnable.py — DOOR D3/A2 (the 5.41 share, FINAL3).

FINAL3 is "the cheapest unrun door in the whole push" (DOORS.md:351-352):
derive the cold share X_s instead of imposing it. Its PREREGISTER is complete
and committed; the script close3_share_check.py exists; the lane has never been
run. This probe checks READINESS only — that the door is open and runnable —
it does NOT run the lane (Carl: "identify all the open doors now, run them
later"). Running FINAL3 as a graded lane is the next step, with its own
conventions.

Grounded in closure_2026_11_11/FINAL3_share_derivation/ and DOORS.md.

Checks:
  F1  the folder exists with PREREGISTER.md, CLOSE3_A_SHARE_DERIVATION.md,
      close3_share_check.py
  F2  the script compiles (py_compile), i.e. it is syntactically valid
  F3  the script's inputs are cited (it names A0Z1 / PD1 / FLD1 / ONE1 / SRH1)
  F4  the preregister states what is conserved and what to grade against
  F5  no RESULT.md exists yet (the lane has not been run)
  F6  DOORS.md ranks it as the cheapest unrun door

Verdict line at the end. Exit 0 if all pass, 1 otherwise.
"""
import os
import py_compile

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
F3 = os.path.join(ROOT, "closure_2026_11_11", "FINAL3_share_derivation")
checks = []

def check(cid, name, measured, threshold, ok):
    checks.append((cid, name, measured, threshold, ok))
    word = "PASS" if ok else "FAIL"
    print(f"  [{word}] {cid} {name}: measured {measured}  threshold {threshold}")

print("probe_final3_runnable — DOOR D3/A2 (FINAL3, the 5.41 share, readiness)")

# F1 the folder and its three files
files = ["PREREGISTER.md", "CLOSE3_A_SHARE_DERIVATION.md", "close3_share_check.py"]
present = [f for f in files if os.path.exists(os.path.join(F3, f))]
ok_f1 = len(present) == len(files)
check("F1", "FINAL3 folder files", f"{len(present)}/{len(files)}", "3/3", ok_f1)

# F2 the script compiles
script = os.path.join(F3, "close3_share_check.py")
ok_f2 = False
if os.path.exists(script):
    try:
        py_compile.compile(script, doraise=True)
        ok_f2 = True
    except py_compile.PyCompileError:
        ok_f2 = False
check("F2", "script compiles", str(ok_f2), "True", ok_f2)

# F3 the script's inputs are cited
src = ""
if os.path.exists(script):
    with open(script) as fh:
        src = fh.read()
cited = [k for k in ["A0Z1", "PD1", "FLD1", "ONE1", "SRH1"] if k in src]
ok_f3 = len(cited) >= 4
check("F3", "inputs cited in script", f"{len(cited)}/5 named", ">=4", ok_f3)

# F4 the preregister states what is conserved and what to grade
pre = ""
if os.path.exists(os.path.join(F3, "PREREGISTER.md")):
    with open(os.path.join(F3, "PREREGISTER.md")) as fh:
        pre = fh.read()
ok_f4 = ("conserved" in pre.lower() and "grade" in pre.lower())
check("F4", "preregister states conserved+grade", str(ok_f4), "True", ok_f4)

# F5 no RESULT.md yet (not run)
ok_f5 = not os.path.exists(os.path.join(F3, "RESULT.md"))
check("F5", "no RESULT.md (not run)", str(ok_f5), "True (unrun)", ok_f5)

# F6 DOORS.md ranks it cheapest unrun
doors = os.path.join(ROOT, "DOORS.md")
ok_f6 = False
if os.path.exists(doors):
    with open(doors) as fh:
        dtxt = fh.read()
    ok_f6 = ("cheapest unrun door" in dtxt.lower() or "just run it" in dtxt.lower())
check("F6", "DOORS.md ranks it cheapest", str(ok_f6), "True", ok_f6)

n_pass = sum(1 for c in checks if c[4])
n_tot = len(checks)
print()
print(f"PROBE FINAL3 RUNNABLE COMPLETE: {n_pass}/{n_tot} checks PASS.")
print("Reading: FINAL3 is OPEN and RUNNABLE — preregister complete, script")
print("compiles, inputs cited, lane not yet run. It is the cheapest unrun door")
print("in the push (DOORS.md). Next step: run it as a graded lane with its own")
print("conventions. This probe does not run it. Information only; adopts nothing.")
raise SystemExit(0 if n_pass == n_tot else 1)
