#!/usr/bin/env python3
"""QW22 diagnostic, PRINTED NOT GRADED (DEPARTURES D2): the frozen word is NO-DATA (1,643 < 2,000 groups with
N >= 10). This re-uses qw22.py's measurement and fit unchanged, with the floor lowered to 1,000 for printing
only, for the real residuals and both twins. Canonical footing (the footings differ by a constant).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "qw22.py")).read()
src = src.replace("if m.sum() < 2000:", "if m.sum() < 1000:")
src = src[:src.index('if MODE == "k2a": lane')]
lines = []
for mode in ("real", "k2a", "k2b"):
    sys.argv = ["qw22.py"] + ([f"--{mode}"] if mode != "real" else [])
    NS = {"__file__": os.path.join(HERE, "qw22.py"), "__name__": "qw22_diag"}
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(src, "qw22.py[diag]", "exec"), NS)
    for l in buf.getvalue().splitlines():
        if l.startswith("groups") or "K1" in l: lines.append(f"[{mode}] {l}"); print(lines[-1])
        if "canonical" in l and "===" in l: pass
lines.append("PRINTED NOT GRADED. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw22_diag.out"), "w").write("\n".join(lines) + "\n")
