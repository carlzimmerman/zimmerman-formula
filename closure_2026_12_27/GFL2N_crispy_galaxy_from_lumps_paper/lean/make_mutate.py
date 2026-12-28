#!/usr/bin/env python3
"""Writes GFL2N_MUTATE.lean from GFL2N.lean: every theorem's statement altered (a factor, a direction, true made false); each must be refused.  python3 -I make_mutate.py"""
import re
from pathlib import Path
here = Path(__file__).resolve().parent; s = (here / "GFL2N.lean").read_text()
s = s.replace("namespace GFL2N", "namespace GFL2N_MUTATE").replace("end GFL2N", "end GFL2N_MUTATE")
s = "\n".join(l for l in s.split("\n") if not l.startswith("#print axioms"))
alter = [("(a0 + lawPull a0 gN) = gN := by", "(a0 + lawPull a0 gN) = 2 * gN := by"), ("(h : g ^ 2 / (a0 + g) = gN) : g = lawPull a0 gN := by", "(h : g ^ 2 / (a0 + g) = gN) : g = 2 * lawPull a0 gN := by"),
         ("(hg : 0 < gN) : gN < lawPull a0 gN := by", "(hg : 0 < gN) : lawPull a0 gN < gN := by")]
for a, b in alter:
    assert s.count(a) == 1, a; s = s.replace(a, b)
n = len(re.findall(r"= true := by decide", s)); s = s.replace("= true := by decide", "= false := by decide")
(here / "GFL2N_MUTATE.lean").write_text(s); print(f"altered {len(alter) + n} theorems")
