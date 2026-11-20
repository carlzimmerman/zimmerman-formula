#!/usr/bin/env python3
"""GPC1 A3 (POST HOC, reported only): deep eFEDS / eRASS1 gas for ESH1's own clusters that lie in the eFEDS field.
Reads gpc1_compare.json and ESH1's esh1_clusters.json (read-only).    python3 -I gpc1_esh1_subset.py   -> gpc1_esh1_subset.out
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
r = json.load(open(os.path.join(HERE, "gpc1_compare.json")))["samples"]["D-eF"]["rows"]
cl = {c["name"]: c for c in json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"]}
L = []
for lab, keep in (("ESH1 rows (any flag)", lambda c: True), ("ESH1 association clusters (the graded 63)", lambda c: c["flag"] == "assoc")):
    s = [x for x in r if x["erass"].replace("1eRASS ", "") in cl and keep(cl[x["erass"].replace("1eRASS ", "")])]
    D = np.array([x["Delta"] for x in s]); rng = np.random.default_rng(19); b = [np.median(D[rng.integers(0, len(D), len(D))]) for _ in range(2000)]
    L.append(f"{lab}: n {len(s)}, median log10(deep / eRASS1) {np.median(D):+.3f} +- {np.std(b):.3f}, sum ratio {np.log10(sum(x['Mgas_deep'] for x in s) / sum(x['Mgas_e'] for x in s)):+.3f}, median CTS500 {np.median([x['CTS500'] for x in s]):.0f}")
print("\n".join(L)); open(os.path.join(HERE, "gpc1_esh1_subset.out"), "w").write("\n".join(L) + "\n")
