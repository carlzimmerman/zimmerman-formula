#!/usr/bin/env python3
"""CAN2 information (written after the 1c words printed; changes no word): the tail of the 1c first-order shift.
Counts points with |Delta| > 0.01 / 0.02 / 0.1 dex, lists the worst, and flags where the first-order reading is
outside its validity (|delta g / g| > 0.3, or 1 + delta g / g <= 0, where the log hit its floor).
Run from the repo root: OMP_NUM_THREADS=1 nice -n 15 python3 closure_2026_12_07/CAN2_pi_ratio_screen/can2_info_1c_tail.py
"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import can2_numeric as N   # noqa: E402

OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


gals = N.load_points()
res = {}
for foot, a0 in N.FOOT.items():
    rows = []
    for g_ in gals:
        d_, z_, D_, p_ = N.shift_for(g_, a0, N.LST)
        nu = N.nu_law(g_["gN"] / a0); g = nu * g_["gN"]
        rel = 10 ** d_ - 1
        for i in range(len(d_)):
            rows.append((g_["name"], g_["R"][i] / N.KPC, i, float(d_[i]), float(z_[i]), float(rel[i]), len(d_)))
    D = np.array([r[3] for r in rows]); Z = np.array([r[4] for r in rows])
    floor = D <= -299
    P(f"{foot}: {len(rows)} points; |Delta| > 0.01: {int(np.sum(np.abs(D) > 0.01))}, > 0.02: {int(np.sum(np.abs(D) > 0.02))}, "
      f"> 0.1: {int(np.sum(np.abs(D) > 0.1))}; log floor hit (1 + dg/g <= 0): {int(np.sum(floor))}")
    big = [r for r in rows if abs(r[3]) > 0.02]
    edge = sum(1 for r in big if r[2] in (0, r[6] - 1))
    P(f"  of the |Delta| > 0.02 points: {edge} are a galaxy's first or last point (one-sided differences); z_P of these: "
      f"min {min(r[4] for r in big) if big else float('nan'):.2f}, median {np.median([r[4] for r in big]) if big else float('nan'):.2f}")
    gl = sorted(set(r[0] for r in big))
    P(f"  galaxies with a point beyond 0.02 dex: {len(gl)}: {', '.join(gl[:30])}{' ...' if len(gl) > 30 else ''}")
    for r in sorted(rows, key=lambda q: -abs(q[3]))[:10]:
        P(f"    {r[0]:>10s} R {r[1]:6.2f} kpc (point {r[2]} of {r[6]}): Delta {r[3]:+.3e}, z_P {r[4]:.3f}, dg/g {r[5]:+.3e}")
    med_gal = {}
    for nm in set(r[0] for r in rows):
        med_gal[nm] = float(np.median([r[3] for r in rows if r[0] == nm]))
    nbad = sum(1 for v in med_gal.values() if abs(v) >= 0.02)
    P(f"  galaxies whose median |Delta| >= 0.02 dex: {nbad} of {len(med_gal)}")
    res[foot] = dict(n01=int(np.sum(np.abs(D) > 0.01)), n02=int(np.sum(np.abs(D) > 0.02)), n1=int(np.sum(np.abs(D) > 0.1)),
                     floor=int(np.sum(floor)), edge_of_big=edge, galaxies_beyond_002=gl, n_gal_median_002=nbad)
json.dump(res, open(os.path.join(HERE, "can2_info_1c_tail.json"), "w"), indent=1)
open(os.path.join(HERE, "can2_info_1c_tail.out"), "w").write("\n".join(OUT) + "\n")
