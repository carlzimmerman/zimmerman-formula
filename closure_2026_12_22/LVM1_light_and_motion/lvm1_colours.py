#!/usr/bin/env python3
"""LVM1 after the word, post hoc (asked by the blind reader): do red and blue agree before they are joined? python3 -W ignore -B lvm1_colours.py -> lvm1_colours.out. Sets no word."""
from lvm1_grade import *
s = Light(); P("LVM1 after the word, post hoc: red against blue. Sets no word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
for ft in FT:
    for nm, k in (("all", s.z > 0), ("z below 0.16", s.z < .16), ("z above 0.16", s.z >= .16)):
        a, v = both(s, ft, keep=k); e = [np.hypot(*x[1:3]) for x in a]; q = []
        for x, c, n in zip(a, (True, False), ("red", "blue")): sel = LT["lone"] & k & (s.red == c); w = s.weights(sel, "lone", c); D0, D1 = s.models(ft, sel, w, MO[f"lone|main|{n}"][0, FT.index(ft)]); r = x[3] - D0 - x[0] * (D1 - D0); q.append(float(r @ np.linalg.inv(x[5]) @ r))
        P(f"[{ft}] {nm}: red {a[0][0]:.2f} +- {e[0]:.2f}, blue {a[1][0]:.2f} +- {e[1]:.2f}, apart by {(a[1][0] - a[0][0]) / np.hypot(*e):+.1f} errors; joint {v[0]:.2f} +- {v[1]:.2f}; fit over three rings, chi-square for 2: red {q[0]:.1f}, blue {q[1]:.1f}")
open(os.path.join(HERE_, "lvm1_colours.out"), "w").write("\n".join(OUT) + "\n")
