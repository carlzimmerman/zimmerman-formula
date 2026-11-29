#!/usr/bin/env python3
"""RSC1, POST HOC detail (reported only; no class changes): which RB2 systems have their half-light radius beyond their own
R_3, the Jacobi-radius margins of DF2 and DF4 in rb2.json, and the size of a host-mass change in the Jacobi radius.
  python3 -I -B rsc1_posthoc.py -> rsc1_posthoc.out
Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}; a = sys.argv; sys.argv = [a[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
sys.argv = a; surf_kpc = NS["surf_kpc"]; OUT = []
def P(s): print(s); OUT.append(s)
rb2 = json.load(open(os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json")))["footings"]
for ft in ("canonical", "alt"):
    big = [(p["name"], p["cls"], p["logMstar"], round(p["r12_pc"] / 1e3, 3), round(p["r12_pc"] / 1e3 / surf_kpc(ft, 0.0, p["logMstar"], 7), 3)) for p in rb2[ft]["per_system"]]
    over = sorted([b for b in big if b[4] > 0.8], key=lambda b: -b[4])
    P(f"[{ft}] RB2 systems with r_1/2 / own R_3 above 0.8 (name, class, log M*, r_1/2 kpc, ratio): {over}")
    P(f"[{ft}] DF2 / DF4 Jacobi radius over r_1/2 in rb2.json: {rb2[ft]['df']['DF2']['rJ_over_r12']:.3f} / {rb2[ft]['df']['DF4']['rJ_over_r12']:.3f}; reach: {rb2[ft]['df']['DF2']['reach']} / {rb2[ft]['df']['DF4']['reach']}")
for d in (0.02, 0.0534, 0.0561): P(f"a host-mass change of {d} dex moves the Jacobi radius (r_J goes as M_host^(-1/3)) by {d / 3:.4f} dex, a factor {10 ** (d / 3):.4f}")
P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
open(os.path.join(HERE, "rsc1_posthoc.out"), "w").write("\n".join(OUT) + "\n")
