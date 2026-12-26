"""CIRN: shares by angle in the simulated skies, for the figures, from CIR1's stored pair tables (no new reading of the real sky). TNG300 with centres' speeds by their cores (CIR1's cir1_core_way.py).
python3 -W ignore -B cirn_curves.py -> cirn_curves.json, cirn_curves.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L_ = os.path.join(H, "..", "CIR1_do_companions_circle"); sys.path.insert(0, L_)
import numpy as np
from cir1_lib import *
import cir1_sky as K
S = K.S; W6 = ((0, 15), (15, 30), (30, 60), (60, 120), (120, 150), (150, 180)); B6 = ((0, 30), (30, 60), (60, 90), (90, 120), (120, 150), (150, 180)); J = {}
def stack(v): T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(len(v)), [len(q) for q in v]); return T
def put(nm, T, hit, bins): J[nm] = [[float(x) for x in share(T[:, 0], None, hit, (T[:, 1] >= a) & (T[:, 1] < b), nb=200)] for a, b in bins]; print("%-28s" % nm, " | ".join("%d-%d %.3f +- %.3f (%d)" % (a, b, *q) for (a, b), q in zip(bins, J[nm])), flush=True)
for k in ("z 0.18", "z 0.27"):
    c = [np.load(os.path.join(S, "core_%d.npz" % a)) for a in range(3)]; T = stack([q[k + "|core|W"] for q in c]); put("wide, TNG300 cores " + k, T, T[:, 2] < 0, W6); T = stack([q[k + "|core|B"] for q in c]); put("groups, TNG300 cores " + k, T, T[:, 2] * T[:, 3] > 0, B6)
c = [np.load(os.path.join(S, "sky_um_%d.npz" % a)) for a in range(3)]; T = stack([q["B_main"] for q in c]); put("groups, UniverseMachine", T, T[:, 2] * T[:, 3] > 0, B6); T = stack([q["wide"] for q in c]); T = T[T[:, 6] == 0]; put("wide, UniverseMachine", T, T[:, 2] < 0, W6)
json.dump(J, open(os.path.join(H, "cirn_curves.json"), "w")); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
