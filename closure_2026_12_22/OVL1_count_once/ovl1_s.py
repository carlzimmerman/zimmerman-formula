"""The threshold s of the second equation, read from the command line:  <script> ... threshold [x=FACTOR]   (nothing given: s = 0, the first equation).
s = (1 - sqrt(1 - f))^2, f = 1/6.41 the cosmic share of ordinary matter: the least threshold that keeps the cosmic mix on Newton's law at every pull (FROZEN_CRITERIA_THRESHOLD.md; proved in OVL1.lean). FACTOR is for sensitivity and for MUTATE only."""
import sys, math
FB = 1 / 6.41; S0 = (1 - math.sqrt(1 - FB)) ** 2; _k = next((float(v[2:]) for v in sys.argv[1:] if v.startswith("x=")), 1.0)
S = S0 * _k if "threshold" in sys.argv[1:] else 0.0; TAG = "" if S == 0 else "_threshold" + ("" if _k == 1 else f"_x{_k:g}")
