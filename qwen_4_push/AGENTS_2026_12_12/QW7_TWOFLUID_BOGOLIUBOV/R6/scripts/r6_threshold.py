#!/usr/bin/env python3
"""R6 sensitivity (printed, not gated): f_qp,cosmic(z=3) across v_c = 250..380 and the crossing of 1e-2."""
import os, sys, runpy, io, contextlib
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); R6 = os.path.dirname(HERE)
with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path(os.path.join(HERE, "r6_bbn_lya.py"), run_name="r6lib")
L = []
prev = None
for vc in range(250, 381, 5):
    h, s, M = g["fqp"](3.0, float(vc))
    L.append(f"v_c {vc}: f_qp(z=3) = {h:.4e}")
    if prev and prev[1] >= 1e-2 > h: L.append(f"  crossing of 1e-2 between {prev[0]} and {vc} km/s")
    prev = (vc, h)
L.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
print("\n".join(L)); open(os.path.join(R6, "r6_threshold.out"), "w").write("\n".join(L) + "\n")
