#!/usr/bin/env python3
"""python3 -I lowest_lean.py -> lowest_lean.out: checks OWH10_Lowest.lean with the pinned Lean and Mathlib; then offers it with each of three statements made false, which must be refused"""
import os, re, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
here = Path(__file__).resolve().parent
kit = (here / "../../fable_independent_2026/lean_2026").resolve()
lean = subprocess.run(["elan", "which", "lean"], cwd=kit, capture_output=True, text=True, check=True).stdout.strip()
libs = ":".join(sorted(str(p) for p in kit.glob(".lake/packages/*/.lake/build/lib/lean")))
s = (here / "OWH10_Lowest.lean").read_text()
FALSE = [("two hold more", "vol G g a + vol G g b < vol G g (a + b) := by", "vol G g (a + b) < vol G g a + vol G g b := by"), ("ripples from order 1 on lose", "(hl : 2 ≤ l) : ripple l < 0", "(hl : 1 ≤ l) : ripple l < 0"), ("never more than three", "V ≤ 4 * vol G g N := by", "V ≤ 3 * vol G g N := by")]
texts = [("as written", s)] + [(n, s.replace(a, b)) for n, a, b in FALSE]
assert all(s.count(a) == 1 for _, a, _ in FALSE)
def check(t):
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "A.lean"; f.write_text(t[1])
        r = subprocess.run([lean, str(f)], capture_output=True, text=True, env={**os.environ, "LEAN_PATH": libs, "LEAN_NUM_THREADS": "2"})
    return t[0], r.returncode, re.sub(r"\S*/A\.lean", "A.lean", r.stdout + r.stderr)
with ThreadPoolExecutor(2) as ex: R = list(ex.map(check, texts))
o = []
for n, c, m in R:
    e = len(re.findall(r": error", m)); a = len(re.findall(r"depends on axioms: \[propext,\s+Classical\.choice,\s+Quot\.sound\]", m))
    o.append(f"{n}: exit {c}, errors {e}" + (f", theorems on Lean's three standard axioms alone {a} of 4, lines with sorry {m.count('sorry')}" if n == "as written" else ""))
    if n == "as written" and c: o.append(m)
good = R[0][1] == 0 and "sorry" not in R[0][2] and all(c != 0 for _, c, _ in R[1:]) and "4 of 4" in o[0]
o.append("ACCEPTED" if good else "NOT ACCEPTED")
o.append("Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
(here / "lowest_lean.out").write_text("\n".join(o) + "\n"); print("\n".join(o))
