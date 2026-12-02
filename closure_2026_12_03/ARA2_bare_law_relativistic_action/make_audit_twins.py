#!/usr/bin/env python3
"""ARA2 audit twins: a wrong number and a forbidden claim planted in copies of the paper's TeX; the audit must fail
on each. The Gaia DR4 wide-binary fit carried NO registered label when this was written."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TW = os.path.join(HERE, "twins")
tex = open(os.path.join(HERE, "paper", "ARA2_paper.tex"), encoding="utf-8").read()
cases = {
    "AT1_wrong_number": (tex.replace("6.13", "5.13"), ["U2", "U3"]),
    "AT2_forbidden_claim": (tex.replace("does not say that the data support the theory it describes.",
                                        "does not say that the data support the theory it describes. The data confirm it."), ["U5"]),
    "AT3_page_one_sentence_removed": (tex.replace("The registered label is UNDECIDED on both footings", "The registered label reads in favour"), ["U4"]),
}
lines, allok = ["ARA2 audit twins. The Gaia DR4 wide-binary fit carried NO registered label when this was written.", ""], True
for name, (t, want) in cases.items():
    assert t != tex, name
    p = os.path.join(TW, name + ".tex")
    open(p, "w", encoding="utf-8").write(t)
    r = subprocess.run([sys.executable, os.path.join(HERE, "ara2_audit.py"), "--tex", p], capture_output=True, text=True)
    open(os.path.join(TW, name + ".out"), "w").write(r.stdout)
    caught = r.returncode != 0 and all(f"[FAIL] {w}" in r.stdout for w in want)
    allok &= caught
    lines.append(f"  [{'PASS' if caught else 'FAIL'}] {name}: audit fails on {want}" + ("" if caught else "  -> NOT caught"))
lines += ["", "RESULT: " + ("every audit twin is caught" if allok else "FAIL")]
open(os.path.join(TW, "audit_twins_summary.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
sys.exit(0 if allok else 1)
