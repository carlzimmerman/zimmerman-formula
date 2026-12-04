#!/usr/bin/env python3
"""ARA7 driver smoke test (before the full 3,712-draw run): the engine's own run() on a stratified subset of the grammar
(kernels simple mu and mu_10; every coupling; one screen of each family; clock off and on; content none), outputs written
to ./smoke/ so the committed kernel-only table is untouched. Tests that the never-run driver completes, and times it.
  OMP_NUM_THREADS=1 nice -n 17 python3 -B ara7_driver_smoke.py   -> smoke/ara7_draws.csv, smoke/ara7_engine.out
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = [os.path.join(HERE, "ara7_engine.py"), "run"]
sys.path.insert(0, HERE)
import ara7_engine as E
E.HERE = os.path.join(HERE, "smoke")
full = E.draws(); pick = []
fam = lambda sid: sid.split()[0] + (" pc" if sid.endswith("pc") and sid.startswith("L0") else "")
seen = set()
for d in full:
    if d["kernel"] not in ("simple", "mu_10") or d["content"] != "none":
        continue
    key = (d["kernel"], d["coupling"], fam(d["screen"]["sid"]), d["clock"], d["ell"])
    if key in seen:
        continue
    seen.add(key); pick.append(d)
E.draws = lambda: pick
t0 = time.time(); E.P(f"SMOKE: {len(pick)} of {len(full)} draws"); rc = E.run(); E.P(f"SMOKE done rc {rc} in {time.time() - t0:.0f} s")
open(os.path.join(E.HERE, "ara7_engine.out"), "w").write("\n".join(E.OUTP) + "\n"); sys.exit(rc)
