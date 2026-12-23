#!/usr/bin/env python3
"""HEQ4 known answers 4 and A1's checks, from stored runs. python3 -B heq4_conv.py -> heq4_conv.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from heq4_run import *

OUT, BAD = [], 0


def P(s=""):
    OUT.append(str(s))
    print(s)


def row(k, tag, y0=Y0):
    z = np.load(os.path.join(EXT, name(*k, tag) + ".npz"))
    R, rr = float(z["Rs"]), z["rr"]
    v = verdict(z["S"], rr, R, k[1], k[0])
    r = np.array([x for x in (R / 8, R / 4, R / 2) if x >= 2])
    return v, np.interp(r, rr, z["S"].mean(0)[3]), z


P("4. Six voting runs: twice the shells, half the step, 0.001 and 0.01 for 0.003")
for k in CJ:
    v0, g0, _ = row(k, "_base")
    s = []
    for t in ("_twice", "_halfstep", "_eps001", "_eps01"):
        v, g, _ = row(k, t)
        d = abs(g / g0 - 1).max()
        ok = v[1] == v0[1] and v[2] == v0[2] and d < .05
        BAD += not ok
        s.append(f"{t[1:]} {'same word' if v[1:3] == v0[1:3] else 'WORD CHANGES'}, pull moves {d:.3f}{'' if ok else ' MISSED'}")
    P(f"  {name(*k)}: forms {v0[1]}, law {v0[2]}; " + "; ".join(s))
P("A1. Realistic supply: sticking (twice the shells, half the step), passing (twice the sheets)")
for k in [("canonical", 1e10, "HUBBLE", 0), ("alt", 1e11, "RISING", 5), ("canonical", 1e9, "RISING", 7), ("alt", 1e10, "HUBBLE", 11)]:
    v0, g0, _ = row(k, "_R")
    s = []
    for t in ("_R2", "_Rh"):
        v, g, _ = row(k, t)
        d = abs(g / g0 - 1).max()
        ok = v[1:3] == v0[1:3]
        BAD += not ok
        s.append(f"{t} {'same word' if ok else 'WORD CHANGES'}, pull moves {d:.3f}")

    def settle(t):
        _, _, z = row(k, t)
        R, rr = float(z["Rs"]), z["rr"]
        r = np.array([x for x in (R / 8, R / 4, R / 2, R) if x >= 2])
        lp = np.array([np.interp(r, rr, np.log10(q[3] / (A0[k[0]] * law(gb(k[1], rr) / A0[k[0]])))) for q in z["S"]])
        d, w = np.log10(np.mean(10 ** lp, 0)), lp.max(0) - lp.min(0)
        return bool((abs(d) <= .1).all() and (w <= .1).all()), d, w.max()
    a, b = settle("_RM"), settle("_RM2")
    BAD += a[0] != b[0]
    P(f"  {name(*k)}: " + "; ".join(s) + f"; passing: settles {a[0]} / {b[0]} with twice the sheets{'' if a[0] == b[0] else ' WORD CHANGES'}, D {np.round(a[1], 3)} / {np.round(b[1], 3)}, swing {a[2]:.3f} / {b[2]:.3f}")
P("A1. Turnaround of shells without push against their target")
for z in (6., 2., .5):
    s, t = grown("canonical", 1e10, lambda t: 1e12, REAL[3], spread=0)
    s.Tw[:] = 0
    X, a = REAL[3][0], REAL[3][1]
    i = int(np.searchsorted(s.q, X * 1e10 * math.exp(-a * z)))
    want = t_of_z(-math.log(s.q[i] / (X * 1e10)) / a) / 2
    for tt in np.linspace(t, 1.3 * want, 6000)[1:]:
        s.go(t, tt)
        t = tt
        if s.v[i] <= 0:
            break
    ok = abs(t / want - 1) < .01
    BAD += not ok
    P(f"  {'PASS' if ok else 'FAIL'} shell meant to collapse at redshift {z:g}: turns at {t * TU:.3f} Gyr, target {want * TU:.3f}")
P(f"missed: {BAD or 'none'}")
open(os.path.join(HERE, "heq4_conv.out"), "w").write("\n".join(OUT) + "\n")
