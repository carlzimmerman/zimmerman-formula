"""WDS1, beside the grade: what the mass inside 4/3 Re is made of, and the same reading without the bits that carry the cluster's label. python3 -B wds1_inner.py"""
import json, math, os, numpy as np
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data"); J = lambda f: json.load(open(os.path.join(E, f)))["out"]
print("Mass inside 4/3 Re, 1e9 Msun, mean of the last five outputs: stars, galaxy's calm, cluster's label, broken | dex over the lone galaxy: all; without the cluster's label | at 10 kpc: all; without. Alt, set P. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED")
for d in (1, 2):
    for g, o in (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150")):
        for n, f in (("way down", f"wds1/runs/P_{g}_{o}_d{d}_way.json"), ("way down, l = 10", f"wds1/runs/P_{g}_{o}_d{d}_way_l10.json"), ("way down, only calm pays", f"wds1/runs/P_{g}_{o}_d{d}_waystrict.json"), ("RULES.md", f"lbl1/runs/P_{g}_{o}_d{d}_orig.json")):
            a = f"lbl1/runs/P_{g}_alone_d{d}_orig.json"; a = a if os.path.exists(os.path.join(E, a)) else f"wds1/runs/P_{g}_alone_d{d}_orig.json"
            if not (os.path.exists(os.path.join(E, f)) and os.path.exists(os.path.join(E, a))): continue
            r, b = J(f)[-5:], J(a)[-5:]; m = lambda q, k, i: np.mean([u[k][i] for u in q]); s = {k: m(r, k, 0)/1e9 for k in ("stars", "G", "C", "X")}; w = lambda i, no: math.log10((m(r, "all", i)-(m(r, "C", i) if no else 0))/m(b, "all", i))
            print(f"  {g} {o:9s} draw {d} {n:25s} {s['stars']:6.2f} {s['G']:6.2f} {s['C']:6.2f} {s['X']:6.2f} | {w(0, 0):+.3f}; {w(0, 1):+.3f} | {w(1, 0):+.3f}; {w(1, 1):+.3f}")
