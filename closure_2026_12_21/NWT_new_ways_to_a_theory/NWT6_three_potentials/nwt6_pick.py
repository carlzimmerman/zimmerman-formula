#!/usr/bin/env python3
"""NWT6 step B: windows of C^2 (sigma = +1) in which |Q2| meets the line, for the two-number shape beta = C / (1 + (a/a1)^2) (p = 1, m = 2)
and two others, at each field and footing; and the window common to all six. Q2 is linear in C^2, no estimator call here."""
from nwt6_lib import *
g = Grid(nr=600, nth=64, lmax=32); OUT = []
def P(s): print(s); OUT.append(s)
for law in (FORMB, ROUTEA):
    B0 = {(f, x): (law.ye(x * 1e-10 / A0[f]),) for f in A0 for x in FIELDS}; Q0 = {k: q2_si(g, solve(g, law, v[0]), k[0])[0] for k, v in B0.items()}
    for p, m in ((1.0, 2.0), (0.75, 2.0), (0.75, 1.0)):
        P(f"\nlaw {law.name}, p {p}, m {m}: C^2 windows with |Q2| <= line")
        for a1 in (1., 2., 3., 4., 5., 6., 10., 20., 100., 1e9):
            w = {}
            for k, v in B0.items():
                d = q2_si(g, solve(g, law, v[0], Beta(1, a1, p, m, 1)), k[0])[0] - Q0[k]; w[k] = tuple(sorted(((-PARK - Q0[k]) / d, (PARK - Q0[k]) / d)))
            lo, hi = max(x[0] for x in w.values()), min(x[1] for x in w.values())
            P(f"  a1 {a1:5.4g}: " + "  ".join(f"{k[0][:3]} {k[1]} {x[0]:.2f}-{x[1]:.2f}" for k, x in w.items()) + (f" | COMMON {lo:.3f}-{hi:.3f}" if lo < hi else " | none common") + "".join(f" | {f[:3]} {max(x[0] for k, x in w.items() if k[0] == f):.3f}-{min(x[1] for k, x in w.items() if k[0] == f):.3f}" for f in A0))
open(os.path.join(HERE, "nwt6_pick.out"), "w").write("\n".join(OUT) + "\n")
