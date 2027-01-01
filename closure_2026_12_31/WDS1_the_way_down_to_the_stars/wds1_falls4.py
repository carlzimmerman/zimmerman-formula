#!/usr/bin/env python3
"""WDS1, added later (DEPARTURES.md, 17): is it the way-down line that makes the middle heavy when 0.15 falls into 0.85 at 1e11 Msun? Draws 2 and 3 of wds1_falls3.py without the line. wds1_falls2.py's program, unchanged.
python3 -B wds1_falls4.py run [WORKERS] | grade"""
import os, sys
arg = sys.argv[1:] or [""]; sys.argv = ["x"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode = True
import wds1_falls2 as F
from concurrent.futures import ThreadPoolExecutor
S = F.jobs()["1e11_small_heal"].replace(" way=1", ""); J = {"1e11_small_heal_noline_draw%d" % d: S.replace("seed=1", "seed=%d" % d) for d in (2, 3)}
if arg[0] == "run":
    with ThreadPoolExecutor(int(arg[1]) if len(arg) > 1 else 2) as ex: list(ex.map(F.B.one, J.items()))
elif arg[0] == "grade":
    print("WDS1, the fall of 0.15 into 0.85 at 1e11 Msun with the way-down line and without it: worst miss of ten radii, dex (line 0.10). Alt. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    M = {}
    for w, n in [("with", "1e11_small_heal"), ("with", "1e11_small_heal_draw2"), ("with", "1e11_small_heal_draw3"), ("without", "1e11_small_heal_noline")]+[("without", n) for n in J]:
        if not os.path.exists(os.path.join(F.B.RUNS, n+".txt")) or F.B.read(n) is None: print("  %-7s %-30s not in" % (w, n)); continue
        r = F.B.read(n); M.setdefault(w, []).append(r["worst"]); print("  %-7s %-30s %+.4f at %.0f kpc; %.3f; %.4f; %s" % (w, n, r["worst"], r["at"], r["share"], r["stray"], "INSIDE" if r["ok"] and r["share"] <= .05 and r["stray"] < .05 else "OUTSIDE"))
    for w, x in M.items(): print("  mean %s the line, %d draws: %+.4f" % (w, len(x), sum(x)/len(x)))
else: sys.exit(__doc__)
