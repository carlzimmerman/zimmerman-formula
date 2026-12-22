#!/usr/bin/env python3
"""LVM1 after the word, post hoc: are the hosts on both sides alike? The speeds come only from hosts that have a companion, the light from all. nice -n 10 python3 -W ignore -B lvm1_after.py -> lvm1_after.out, .json. Sets no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from lvm1_grade import *; import rbs1_core as rc; from scipy.spatial import cKDTree
c = rc.catalogue(); z, M, ms, u, DA, h = c["z"], c["M"], c["meas"], c["u"], c["DA"], LT["h"]; de = np.degrees(np.arcsin(u[:, 2])); sp = np.flatnonzero(ms & (z > .03) & (z < .27) & (np.abs(de) < 9)); T = cKDTree(u[sp]); n1 = np.zeros(len(h), int)
for t, (k, v) in enumerate(zip(h, T.query_ball_point(u[h], .3 / DA[h], workers=4))): n = sp[np.array(v, int)]; n = n[n != k]; R = np.sqrt(((u[n] - u[k]) ** 2).sum(1)) * DA[k]; n1[t] = np.sum((R > .03) & (np.abs(299792.458 * (z[n] - z[k]) / (1 + z[k])) < 2000) & (M[n] - M[k] >= 1))
s = Light(); R = {}; P("LVM1 after the word, post hoc: f for hosts with and without a measured companion (at least 1 mag fainter, 30 to 300 kpc, 2000 km/s), z 0.05 to 0.25. Sets no word")
for smp in ("lone", "brightest"):
    for ft in FT:
        for nm, k in (("all", n1 >= 0), ("with a companion", n1 > 0), ("without", n1 == 0)):
            a, v = both(s, ft, smp=smp, keep=k); b = LT["lone"] if smp == "lone" else np.ones(len(h), bool); R[f"{smp}|{ft}|{nm}"] = [*v]; P(f"[{ft}] {smp}, {nm}: hosts red {(b & k & s.red).sum():,}, blue {(b & k & ~s.red).sum():,}; f {v[0]:.2f} +- {v[1]:.2f} (red {a[0][0]:.2f} +- {np.hypot(*a[0][1:3]):.2f}, blue {a[1][0]:.2f} +- {np.hypot(*a[1][1:3]):.2f})")
    k = LT["lone"] if smp == "lone" else np.ones(len(h), bool); w = lambda sel, q: s.weights(sel, smp, q)
    for q, cn in ((True, "red"), (False, "blue")): A, B = k & (s.red == q) & (n1 > 0), k & (s.red == q) & (n1 == 0); P(f"   {smp} {cn}: N from light, canonical, with a companion " + "{:.2f} [{:.2f}, {:.2f}]".format(*s.N("canonical", A, w(A, q))) + ", without " + "{:.2f} [{:.2f}, {:.2f}]".format(*s.N("canonical", B, w(B, q))) + f"; median z {np.median(s.z[A]):.3f}, {np.median(s.z[B]):.3f}")
json.dump(R, open(os.path.join(HERE_, "lvm1_after.json"), "w"), indent=1); open(os.path.join(HERE_, "lvm1_after.out"), "w").write("\n".join(OUT) + "\n")
