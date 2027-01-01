"""SFW1, grade of the cluster runs. Lines of FROZEN_CRITERIA.md, no vote. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED."""
import json, math, os, numpy as np
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data"); J = lambda f: json.load(open(os.path.join(E, f)))["out"]
m = lambda o, i: np.mean([u["all"][i] for u in o[-5:]]); M = {}
print("SFW1: mass over the lone galaxy (RULES.md's, draw 1), dex, mean of the last five outputs, inside 4/3 Re, 10, 30, 100, 300 kpc | end: galaxy's, cluster's, broken. Line: -0.035 to +0.045 on 4/3 Re, every orbit. Alt, set P, no vote")
for g, o in (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150"), ("1e11", "alone")):
    a = J(f"lbl1/runs/P_{g}_alone_d1_orig.json")
    for n, f in (("stars' frame, l = 6", f"sfw1/runs/P_{g}_{o}_d1_stars.json"), ("push's frame, l = 6", f"lbl1/runs_l6/L6_{g}_{o}_d1_place_t.json"), ("RULES.md", f"lbl1/runs/P_{g}_{o}_d1_orig.json")):
        if not os.path.exists(os.path.join(E, f)): continue
        r = J(f); q = [math.log10(m(r, i)/m(a, i)) for i in range(5)]; M.setdefault(n, {})[g+o] = q[0]
        print(f"  {g} {o:9s} {n:20s} "+" ".join(f"{z:+.3f}" for z in q)+" | "+" ".join(f"{z:.3f}" for z in r[-1]["share"])+f" | {'inside' if -.035 <= q[0] <= .045 else 'OUTSIDE'}")
for n, d in M.items(): z = [v for k, v in d.items() if "alone" not in k]; print(f"  mean of the {len(z)} orbits, {n}: {np.mean(z):+.4f}")
