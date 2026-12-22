#!/usr/bin/env python3
"""SYN3: SHO30's stored growth numbers, its own functions, with the floor W = 2e-3 (sho30.py:176 and :178) kept and lowered. Matter only, as SHO30; radiation is NWT26R's step.
python3 -B syn3_growth.py -> syn3_growth.out"""
import contextlib, io, os, sys
from scipy.optimize import brentq
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(os.path.dirname(os.path.dirname(HERE)), "SHO_shutoff_swing", "SHO30_healthy_model_a", "sho30.py")
src = open(S).read(); i = src.index('if not MUT:\n    s0 = growth('); sys.argv = [S]; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
def ns(floor):
    q = src[:i]; assert q.count("Wx = 2e-3") == 1 and q.count("float(Wmean(y)), 2e-3)") == 1; q = q.replace("Wx = 2e-3", f"Wx = {floor}").replace("float(Wmean(y)), 2e-3)", f"float(Wmean(y)), {floor})"); g = {"__file__": S, "__name__": "ro"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(q, S, "exec"), g)
    return g
for fl in ("2e-3", "2e-5"):
    g = ns(fl); G = g["growth"]; o = G("canonical", 9.2e-4, .05, law=False); m = 10 ** brentq(lambda l: G("canonical", 10 ** l, .05, law=False)[1 / 3] - 1.02, -5, -1.5, xtol=.01)
    P(f"floor {fl}: law off, lambda 9.2e-4, k 0.05: growth +{100 * o[1 / 3] - 100:.2f} / +{100 * o[1.0] - 100:.2f} per cent (z = 2 / today); 2 per cent at z = 2 allows lambda <= {m:.1e}")
    for f in ("canonical", "alt"): P(f"    {f}: law on in the web, 2 per cent at z = 2 allows lambda <= {10 ** brentq(lambda l: G(f, 10 ** l, .05)[1 / 3] - 1.02, -9, -3, xtol=.02):.1e} (galaxies need 9.2e-4)")
open(os.path.join(HERE, "syn3_growth.out"), "w").write("\n".join(OUT) + "\n")
