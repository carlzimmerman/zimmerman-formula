#!/usr/bin/env python3
"""OSK1 step 1, second route (DEPARTURES D1): golden-section over the FULL frozen range [0.25, 8] for transfer TA, per
footing, with osk1_fit.py's harness and patch exec'd unchanged up to its checks. Compared with osk1_fit.py's m-hat
(golden inside the grid bracket of the scan minimum); they must agree to 1e-3 in m.
  nice -n 17 python3 -I -B osk1_fit_full.py canonical | alt   -> osk1_fit_full_<footing>.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, "osk1_fit.py")
src = open(SRC).read(); cut = src.index("# ---------------- KA2")
FOOT = sys.argv[1]; G = {"__file__": SRC, "__name__": "osk1_fit_lib"}
_a = sys.argv; sys.argv = [SRC, FOOT]; exec(compile(src[:cut], SRC, "exec"), G); sys.argv = _a
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
FJ = json.load(open(os.path.join(HERE, f"osk1_fit_{FOOT}.json"))); mh0 = FJ["fit"][f"A|{FOOT}"]["m_hat"]
n = [0]
def f(m):
    n[0] += 1; return G["chi2_of"](FOOT, "A", m)
gr = (math.sqrt(5) - 1) / 2; a, b = 0.25, 8.0; c = b - gr * (b - a); d = a + gr * (b - a); fc, fd = f(c), f(d)
while b - a > 1e-4:
    if fc < fd: b, d, fd = d, c, fc; c = b - gr * (b - a); fc = f(c)
    else: a, c, fc = c, d, fd; d = a + gr * (b - a); fd = f(d)
mh = (a + b) / 2; ok = abs(mh - mh0) <= 1e-3
P(f"OSK1 second route [{FOOT}] TA: golden over [0.25, 8] gives m-hat {mh:.5f} ({n[0]} evaluations) vs osk1_fit.py {mh0:.5f}: |d| {abs(mh - mh0):.1e} -> {'AGREE' if ok else 'DIFFER'}  [{time.time() - T0:.0f} s]")
json.dump(dict(lane="OSK1", step="1 second route", footing=FOOT, m_hat_full=mh, m_hat_bracket=mh0, agree=bool(ok), evals=n[0]),
          open(os.path.join(HERE, f"osk1_fit_full_{FOOT}.json"), "w"), indent=1)
open(os.path.join(HERE, f"osk1_fit_full_{FOOT}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
