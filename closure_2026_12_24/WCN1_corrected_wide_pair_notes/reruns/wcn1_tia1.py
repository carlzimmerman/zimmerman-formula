#!/usr/bin/env python3
"""DR4TIA1's skies with the cut on fast pairs. python3 -B wcn1_tia1.py POP k0 k1 [new]   (new = fresh seeds, a check). Information only."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import wcn1_cut as W
sys.path.insert(0, W.TIA1)
import tia1_lib as L
pop, k0, k1, new = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), "new" in sys.argv
mods = W.install(L, os.path.join(W.BIG, "tia1_new" if new else "tia1")); L.SEED0 += 500000 * new
sf = json.load(open(os.path.join(W.TIA1, "tia1_calib.json")))["sf_dr4"]; S = L.load_sample(); pool = L.load_pool(); t = time.time()
for k in range(k0, k1): L.do_sky(pop, k, S, pool, mods, sf); print(pop, k, round(time.time() - t), flush=True)
