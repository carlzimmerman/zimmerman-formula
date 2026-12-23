"""CKP1 ROOM: two small readings of files already made. (1) Smallest R1 with at most 5 per cent of SPARC's last points beyond it. (2) Light of the main halos on the two pieces of sky and by colour. python3 -B room_small.py"""
import os, sys, json; HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x"]; import contextlib, io
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): import room_clusters as RC
L = []; g = np.geomspace(20, 200, 400)
for f in RC.A0:
    for u in ("FIXED", "SCALED"): b = np.array([(RC.GA[:, 1] > RC.spf(RC.GA[:, 0], RC.GA[:, 1], f, R, u)[1]).mean() for R in g]); o = np.array([(RC.spf(RC.GA[:, 0], RC.GA[:, 1], f, R, u)[0] < .95).mean() for R in g]); L.append(f"{f} {u}: at most 5 per cent of last points beyond R1 from {g[np.flatnonzero(b > .05)[-1] + 1]:.0f} kpc at 5e10 Msun; halo cut there and more than 5 per cent off in at most 5 per cent: from {g[np.flatnonzero(o > .05)[-1] + 1]:.0f} kpc")
Q = json.load(open(HERE + "/room_light_extra.json"))["rows"]
for f in Q:
    for n in Q[f]: d = Q[f][n]; L.append(f"{f}, {n}: S of light, ordinary {d['ORD']['S']:.2f}; law core FIXED with its best slope, " + ", ".join(f"{R} kpc {min(v['S'] for k, v in d['R'].items() if k.startswith(f'FIXED|{R}|')):.2f}" for R in (50, 100, 170, 300)))
print("\n".join(L)); open(HERE + "/room_small.out", "w").write("\n".join(L) + "\nTermination line: CKP1 ROOM; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
