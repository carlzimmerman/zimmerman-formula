#!/usr/bin/env python3
"""SLC1, after the fact, no vote: the rule's numbers if the galaxy's mass inside 10, 30, 100 and 300 kpc were that of the second program (LBL3, written blind, without the two faults of the first).
A SCALING, not a run: in each snapshot of the first program (_way) the mass between two of these spheres is multiplied by one number, so that mass over lone galaxy on the spheres is the second program's at the same moment, orbit and draw.
Where the bits lie between the spheres, and which of them are loose, stays as in the first program.    nice -n 10 python3 -I slc1_scale.py     writes rule_lbl3.json; then slc1.py lbl3
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = sys.argv[:1]
import slc1_rule as S
X = np.array([10., 30., 100., 300.]); J = lambda f: json.load(open(os.path.join(S.DATA, f)))["out"]; at = lambda q, t: np.array(min(q, key=lambda z: abs(z["t"]-t))["all"])[1:]
ru = json.load(open(os.path.join(HERE, "rule.json"))); K = []
for g in ("3e10", "1e11"):
    for d in (1, 2):
        la, lb = J(f"lbl3/runs/way_{g}_alone_N10000_d{d}.json"), J(f"lbl1/runs/P_{g}_alone_d1_orig.json" if d == 1 else f"wds1/runs/P_{g}_alone_d2_orig.json")
        for o in ("round500", "o1000_150"):
            a, b = J(f"lbl3/runs/way_{g}_{o}_N10000_d{d}.json"), J(f"wds1/runs/P_{g}_{o}_d{d}_way.json")
            for t in range(1, 6):
                z = np.load(os.path.join(S.DATA, f"wds1/runs/P_{g}_{o}_d{d}_way_t{t}.npz")); r = np.linalg.norm(z["x"].astype(float), axis=1); m = z["m"].astype(float); have = np.array([m[r < x].sum() for x in X])
                want = at(lb, t)*at(a, t)/at(la, t); assert np.allclose(have, at(b, t), rtol=.02), (g, o, d, t, have, at(b, t))
                f = np.diff(np.r_[0, want])/np.diff(np.r_[0, have]); assert (f > 0).all(), (g, o, d, t, f); k = np.minimum(np.searchsorted(X, r), 3); w = m*np.where(r < 300, f[k], 1.)
                v = ru["runs"][f"way {g} {o} d{d} t{t}"]; old = np.array(v["ds"])-np.array(v["smooth"]); v["ds"] = S.ds(S.shells(r, w)).tolist(); new = np.array(v["ds"])-np.array(v["smooth"]); i = lambda y: np.interp(np.log([30., 100.]), np.log(S.R), y); K.append((g, o, d, t, i(new)/i(old)))
ru["name"] = "lbl3"; json.dump(ru, open(os.path.join(HERE, "rule_lbl3.json"), "w"))
print("Light bent, scaled over as it was, at 30 and 100 kpc, mean of the moments 1 to 5 billion years and of two draws")
for g in ("3e10", "1e11"):
    for o in ("round500", "o1000_150"): q = np.mean([k[4] for k in K if k[:2] == (g, o)], axis=0); print(f"  {g} {o:9s} {q[0]:.2f} {q[1]:.2f}")
