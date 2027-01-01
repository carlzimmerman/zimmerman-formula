#!/usr/bin/env python3
"""WDS1, added after set P's outcome was known (DEPARTURES.md, 5): the same law and the same program with set J, the calm charge that remembers its shape. No vote, same lines.
python3 -B wds1_J.py run GAL ORB DRAW OUT.json      |      python3 -B wds1_J.py grade"""
import json, math, os, sys
a = sys.argv[:]; sys.argv = ["x"]; import numpy as np, wds1 as W
if a[1:2] == ["run"]:
    r = W.L.run("J", a[2], a[3], 10000, int(a[4]), rule="place_t", grid=dict(lm=6, ns=256, nth=16), snap=a[5][:-5]); r["rule"] = "place_t, shapes to l = 6, and the way down to the stars"
    json.dump(r, open(a[5]+".tmp", "w")); os.replace(a[5]+".tmp", a[5])
elif a[1:2] == ["grade"]:
    J = lambda f: json.load(open(os.path.join(W.DATA, f)))["out"]; X = lambda f: os.path.exists(os.path.join(W.DATA, f)); m = lambda o, i: np.mean([u["all"][i] for u in o[-5:]])
    print("WDS1, set J: mass over the lone galaxy (RULES.md's, same draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt. No vote, added later. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
    for g, o in W.GAL+(("3e10", "alone"), ("1e11", "alone")):
        for d in (1, 2):
            b = f"tor1/runs/J_{g}_alone_d{d}_orig.json"
            for n, f in (("way down", f"wds1/runs/J_{g}_{o}_d{d}_way.json"), ("RULES.md", f"tor1/runs/J_{g}_{o}_d{d}_orig.json"), ("RULES.md, paid (TOR1)", f"tor1/runs/J_{g}_{o}_d{d}_paid.json")):
                if not (X(f) and X(b)): continue
                r, q = J(f), J(b); z = [math.log10(m(r, i)/m(q, i)) for i in range(5)]; e = r[-1]
                print(f"  {g} {o:9s} draw {d} {n:22s} "+" ".join(f"{v:+.3f}" for v in z)+f" | {e['share'][0]:.3f} {e['share'][1]:.3f} {e['share'][2]:.3f} | guard {e.get('guard_n')} | {'inside' if -.035 <= z[0] <= .045 else 'OUTSIDE'}")
else: sys.exit(__doc__)
