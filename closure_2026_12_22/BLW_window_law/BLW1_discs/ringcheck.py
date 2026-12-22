#!/usr/bin/env python3
"""BLW1: is the ball's lower rms with flat-ring gas real, or UGC02953's runaway gas again?  ringcheck.py --rings"""
import sparc_solve as S
from blwlib import *
import spd1 as SP
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
assert S.VAR == "rings"; Q8 = S.Q8; GAL = Q8.load_sparc(); n = len(GAL); A, B = (np.load(os.path.join(HERE, f)) for f in ("sparc_T.npz", "sparc_T_rings.npz")); off = np.concatenate([[0], np.cumsum(A["count"])]); sp = lambda Z, j: [Z["ball_T"][0, j][:, off[i]:off[i + 1]] for i in range(n)]
r = np.array([(m[2][0].M if m[2][0] is not None else 0) / (1.33e9 * q["meta"]["MHI"]) for q in GAL for m in [S.model(q)]]); bad = [i for i in range(n) if r[i] > 5]; P("flat rings, gas over 1.33 M_HI above 5: " + (", ".join(f"{GAL[i]['name']} {r[i]:.3g}" for i in bad) or "none") + f"; median {np.median(r):.3f}")
iu = [i for i in range(n) if GAL[i]["name"] == "UGC02953"][0]
for j, (f, a0) in enumerate(FOOT.items()):
    a, b = sp(A, j), sp(B, j); g = lambda T, k=range(n): (lambda r: f"rms {r['S_ex']['rms']:.4f} U {r['S_ex']['U_median']:.2f} tilt {r['t_ex']:+.3f}")(SP.grade_set(GAL, T, a0, k, False, np.random.default_rng(SP.SEED))); c = list(b)
    for i in set(bad) | {iu}: c[i] = a[i]
    wo = [i for i in range(n) if i != iu]; P(f"[{f}] UGC02953 T at U 0.6: linear gas median {np.median(a[iu][2]):+.4f} ({a[iu][2].min():+.3f} to {a[iu][2].max():+.3f}), rings {np.median(b[iu][2]):+.4f} ({b[iu][2].min():+.3f} to {b[iu][2].max():+.3f}), zeros {int((b[iu] == 0).sum())}")
    P(f"[{f}] linear gas {g(a)} | flat rings {g(b)} | flat rings, runaway galaxies and UGC02953 on linear gas {g(c)} | left out: linear {g(a, wo)}, rings {g(b, wo)}")
open(os.path.join(HERE, "ringcheck.out"), "w").write("\n".join(OUT) + "\n")
