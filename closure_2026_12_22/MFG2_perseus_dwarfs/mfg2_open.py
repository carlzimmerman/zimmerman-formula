#!/usr/bin/env python3
"""MFG2: reads the sealed columns once (python3 -I mfg2_open.py DIR, after mfg2_queries.sh DIR open) and writes mfg2_data.json: R = [radius, upper error, lower error] in kpc for the clean sample,
counts = [clusters inside 1.5 effective radii (Marleau et al. 2025), error, sources inside a third of the radius] for the 105 galaxies. Stops if the unit looks wrong. Adopts nothing."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1]; f = lambda s: float(s) if s.strip() else float("nan"); rd = lambda p: {r[0].strip(): r for r in [l.rstrip("\n").split("\t") for l in open(os.path.join(D, p)) if l.strip() and not l.startswith("#")][3:]}
G = json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]; A, B = rd("pers_radius.tsv"), rd("mar_counts.tsv"); R = {g["id"]: [f(x) for x in A[g["id"]][1:4]] for g in G if g["radius"]}; m = np.median([v[0] for v in R.values()])
print(len(R), "radii, median %.2f" % m); assert 0.5 <= m <= 10, "unit of the radius is not kpc: stop"
bad = [k for k, v in R.items() if not (np.isfinite(v[1]) and np.isfinite(v[2]) and abs(v[1]) + abs(v[2]) > 0)]; print("radii without errors:", bad)
json.dump(dict(R={k: [v[0], abs(v[1]), abs(v[2])] for k, v in R.items() if next(g for g in G if g["id"] == k)["cut"] == ""}, counts={g["id"]: [f(x) for x in B[g["id"]][1:4]] for g in G if g["cut2"] == ""}), open(os.path.join(HERE, "mfg2_data.json"), "w"), indent=0)
