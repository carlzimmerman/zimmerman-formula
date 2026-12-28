#!/usr/bin/env python3
"""Compiles HFA1 from source into a new empty folder and judges it. Usage: python3 -I build.py whole|changed [folder with the Lean packages]
Needs elan and a built Mathlib at the pin of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Reads that folder, writes nothing into it.
whole:   both files; no hole; the axioms of the theorem `all`. Lean's separate checker (leanchecker) is NOT run here.
changed: in a copy, the frozen statement H5 is changed (on the mirror answer the weight is put BELOW the push) and the same proofs are offered. The theorem h5 must be refused, and no other."""
import os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
here = Path(__file__).resolve().parent
part = sys.argv[1]
kit = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else (here / "../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean"))
AX = "'HFA1.all' depends on axioms: [propext, Classical.choice, Quot.sound]"
NAMES = ("HFA1_Statement", "HFA1_Main")

def compile_in(src, out):
    got = {}
    for n in NAMES:
        r = subprocess.run(["nice", "-n", "5", lean, "-R", str(src), "-o", str(out / (n + ".olean")), str(src / (n + ".lean"))], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                           env={**os.environ, "LEAN_PATH": ":".join([str(out)] + libs), "LEAN_NUM_THREADS": "2"})
        got[n] = (r.returncode, r.stdout)
    return got

def refused(src, text):
    """names of the theorems in which the errors stand"""
    lines, out = (src / "HFA1_Main.lean").read_text().splitlines(), set()
    for n in re.findall(r"HFA1_Main\.lean:(\d+):\d+: error", text):
        heads = [m.group(1) for l in lines[:int(n)] if (m := re.match(r"(?:theorem|lemma) (\S+)", l))]
        out.add(heads[-1] if heads else "?")
    return out

top = Path(tempfile.mkdtemp()); out = top / "o"; out.mkdir()
if part == "whole":
    got = compile_in(here, out); ok = True
    for n in NAMES:
        holes = got[n][1].count("sorry"); print(f"{n}: exit {got[n][0]}, holes {holes}"); ok &= got[n][0] == 0 and holes == 0
    ax = [l for l in got["HFA1_Main"][1].splitlines() if "axioms" in l]
    print("\n".join(ax)); ok &= ax == [AX]
    targets = re.findall(r"^def ([HA]\d+) : Prop", (here / "HFA1_Statement.lean").read_text(), re.M)
    print(f"statements in the frozen file: {' '.join(targets)}; `all` proves H1 to H10 and that A1, A2 are false")
    print("WHOLE:", "PROVED, no hole, only Lean's three usual axioms" if ok else "NOT PROVED")
elif part == "changed":
    src = top / "src"; src.mkdir()
    for n in NAMES: shutil.copy(here / (n + ".lean"), src / (n + ".lean"))
    f = src / "HFA1_Statement.lean"; t = f.read_text(); old = "∧ s < Qmir a0 s ∧"; assert t.count(old) == 1
    f.write_text(t.replace(old, "∧ Qmir a0 s < s ∧"))
    got = compile_in(src, out); bad = refused(src, got["HFA1_Main"][1])
    print(f"changed H5 (weight below push on the mirror): HFA1_Statement exit {got['HFA1_Statement'][0]}, HFA1_Main exit {got['HFA1_Main'][0]}, refused: {' '.join(sorted(bad)) or 'none'}")
    print("CHANGED:", "REFUSED as it must be, h5 and no other" if got["HFA1_Statement"][0] == 0 and got["HFA1_Main"][0] != 0 and bad == {"h5"} else "NOT AS IT MUST BE")
shutil.rmtree(top)
