#!/usr/bin/env python3
"""DR4RVV1's forecast with the cut on fast pairs, on its own seeds. python3 -B wcn1_rvv1.py HYP k0 k1. Information only."""
import sys; sys.dont_write_bytecode = True
import json, os, time
import wcn1_cut as W
sys.path.insert(0, W.RVV1)
import rvv1_forecast as F
L = F.L; mods = W.install(L, os.path.join(W.BIG, "rvv1")); F.R.WORK = L.WORK
sf = json.load(open(os.path.join(W.TIA1, "tia1_calib.json")))["sf_dr4"]; S = F.R.load_sample_rv(); pool = L.load_pool(); t = time.time()
for k in range(int(sys.argv[2]), int(sys.argv[3])): F.one_sky(sys.argv[1], k, S, pool, mods, sf); print(sys.argv[1], k, round(time.time() - t), flush=True)
