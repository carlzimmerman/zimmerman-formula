#!/usr/bin/env python3
"""GTR1 addendum 2: rerun check K4 with the wall fix, and show one graded run unchanged by it.
python3 -I -B gtr1_addendum2.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import gtr1 as g
from gtr1_core import G, MP_G, KB, MU, KPC_CM, GYR_S
from multiprocessing import Pool
JOBS = [(("K4", "P1", 0.0), dict(eps=0.0, pull="P1", nocool=True)), (("K4", "P2", 0.0), dict(eps=0.0, pull="P2", nocool=True)),
        (("main", "P1", 0.1), dict(eps=0.1, pull="P1"))]
if __name__ == "__main__":
    with Pool(3) as pl: out = dict(pl.map(g.one, JOBS))
    old = json.load(open(os.path.join(HERE, "gtr1_runs.json")))
    L = ["GTR1 addendum 2: check K4 rerun with the wall fix"]; ok = []
    for p in ("P1", "P2"):
        s = out[("K4", p, 0.0)]; Tv = MU * MP_G * (G * s["Mvir_tot"] / s["Rvir"]) / (2 * KB) * (KPC_CM / GYR_S) ** 2
        good = 0.5 <= s["T_in_mw"] / Tv <= 2.0; ok.append(good)
        L.append("  %s  K4 (%s): no winds, no cooling: hot gas inside at %.2e K, virial %.2e K (ratio %.2f); hot gas inside %.1fe9, galaxy %.1fe9"
                 % ("PASS" if good else "FAIL", p, s["T_in_mw"], Tv, s["T_in_mw"] / Tv, s["hot_in"] / 1e9, s["galaxy"] / 1e9))
    s = out[("main", "P1", 0.1)]; o = old["main|P1|0.1"] if "main|P1|0.1" in old else None
    same = o is not None and s["galaxy"] == o["galaxy"] and s["nsteps"] == o["nsteps"]; ok.append(same)
    L.append("  %s  graded run P1 eps 0.1 unchanged by the fix: galaxy %.10e against %.10e, steps %d against %d"
             % ("PASS" if same else "FAIL", s["galaxy"], o["galaxy"] if o else float("nan"), s["nsteps"], o["nsteps"] if o else -1))
    L.append("addendum 2 checks: %d of %d pass" % (sum(ok), len(ok)))
    L.append("GTR1 addendum 2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    print("\n".join(L)); open(os.path.join(HERE, "gtr1_addendum2.out"), "w").write("\n".join(L) + "\n")
