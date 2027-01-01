#!/usr/bin/env python3
"""WDS1, added later (DEPARTURES.md, 15): the one fall that lies on the line (1e11 Msun, 0.15 into 0.85) in two more draws, and in draw 1 without the way-down line but with the same program. wds1_falls2.py's program, unchanged.
python3 -B wds1_falls3.py run [WORKERS] | grade"""
import os, sys
arg = sys.argv[1:] or [""]; sys.argv = ["x"]; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode = True
import wds1_falls2 as F
from concurrent.futures import ThreadPoolExecutor
S = F.jobs()["1e11_small_heal"]; J = {"1e11_small_heal_draw2": S.replace("seed=1", "seed=2"), "1e11_small_heal_draw3": S.replace("seed=1", "seed=3"), "1e11_small_heal_noline": S.replace(" way=1", "")}
if arg[0] == "run":
    with ThreadPoolExecutor(int(arg[1]) if len(arg) > 1 else 3) as ex: list(ex.map(F.B.one, J.items()))
elif arg[0] == "grade":
    print("WDS1, the fall of 0.15 into 0.85 at 1e11 Msun: worst miss of ten radii, dex (line 0.10); smaller kind at the end (0.05); energy strays (0.05). Alt. No vote. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    for n in ["1e11_small_heal"]+list(J):
        if not os.path.exists(os.path.join(F.B.RUNS, n+".txt")): print("  %-24s not in" % n); continue
        r = F.B.read(n); print("  %-24s %+.4f at %.0f kpc; %.3f; %.4f; %s" % (n, r["worst"], r["at"], r["share"], r["stray"], "INSIDE" if r["ok"] and r["share"] <= .05 and r["stray"] < .05 else "OUTSIDE"))
else: sys.exit(__doc__)
