#!/usr/bin/env python3
"""SWI3, AFTER THE FACT, changes no word: does the fit bend discs towards edge-on by itself?   python3 -B swi3_after.py SEED THICK
Made-up WALLABY cubes whose bends are zero on the mean; THICK = height of the gas layer over the last radius (0.04 in the control). Also the real bends and what they do to the lean.
Information only. Adopts nothing; kappa = 1/2 FITTED."""
import sys, json, glob
sys.dont_write_bytecode = True
import swi3 as W, swi3_cube as Q, numpy as np
rng = np.random.default_rng(3000 + int(sys.argv[1])); th = float(sys.argv[2])
src = open(Q.__file__).read().replace("* 0.04 * re", "* %g * re" % th); ns = {"__name__": "cube", "__file__": Q.__file__}; exec(compile(src, "cube", "exec"), ns)
G = [g for g in W.ours() if g["src"] == "WALLABY"]; o = []
for g in G:
    W.field(g); inc = min(g["inc"], 84); t = float(np.clip(5 * rng.normal(), -20, min(88 - inc, 20))); i = inc + 2 * rng.normal()
    a = W.fit(g, ns["cube"](g, rng, 0.0, i, t, float(np.clip(7 * rng.normal(), -20, 20)))); o.append((t, a["q"][4], a["q"][8], a["q"][2] - i))
o = np.array(o); R = {}
for p in glob.glob(W.os.path.join(W.HERE, "swi3_run_*.json")): R.update(json.load(open(p)))
b = np.array([R[g["n"]]["0"]["tilt"] for g in G])
print("thick %.2f: made-up bends put in %+.1f on the mean, found %+.1f (%d of %d towards edge-on), edge number %+.3f, inner tilt off by %+.1f | real maps: found %+.1f, %d of %d" % (th, o[:, 0].mean(), o[:, 1].mean(), (o[:, 1] > 0).sum(), len(o), np.median(o[:, 2]), o[:, 3].mean(), b.mean(), (b > 0).sum(), len(b)))
