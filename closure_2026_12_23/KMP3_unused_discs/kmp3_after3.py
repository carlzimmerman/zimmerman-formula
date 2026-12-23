#!/usr/bin/env python3
"""KMP3, AFTER THE FACT: how far off would distances have to be to make the slope? Two sessions gave 0.053 and 0.105 dex per unit of y. python3 -B -W ignore kmp3_after3.py   (canonical)
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
from kmp3_lib import *
a0 = A0["canonical"]; log = Log("kmp3_after3.out"); big = L.Big(); T = discs(); P = [Tab(T[t], a0, big) for t in NAMES]; r0 = joint(P); w = np.array([1 / o["err"] ** 2 for o in r0[:-1]]); w /= w.sum(); q0 = r0[-1]["q"]; log("AFTER THE FACT. slope as read " + line(r0))
law = sum(wi * np.average((L.forecast(p.d, "F", a0, p.d.lms.values + .02, p.d.lmhi.values + .02, move=False)[0] - L.forecast(p.d, "F", a0, move=False)[0]) / p.S) for wi, p in zip(w, P)); log(f"the law alone: a distance 0.01 dex too long lowers the reading by {law:.4f}; all of the slope needs {-q0 / law * .01:.3f} dex per unit of y")
def moved(dl, recount):
    o = []
    for p in P:
        d = p.d.copy(); f = dl * p.y; d["D"] *= 10 ** f; d["lms"] += 2 * f; d["lmhi"] += 2 * f; d["mb"], d["x"] = L.mbx(d.lms, d.lmhi); k = ((d.mb >= 9) & (d.mb <= 11.5)).values; t = Tab(d[k], a0, big)
        if not recount: t.y = p.y[k]
        o.append(t)
    return joint(o)[-1]["q"] - q0
for rc, lab in ((False, "crowding number kept"), (True, "crowding counted again at the moved place")):
    for dl in (.02, .05): g = moved(dl, rc); log(f"whole fit made again, {lab}, distances stretched by {dl} dex per unit of y: slope moves by {g:+.4f}; all of it needs {q0 / g * dl:.3f} dex, {100 * (10 ** (q0 / g * dl) - 1):.0f} per cent")
log.close()
