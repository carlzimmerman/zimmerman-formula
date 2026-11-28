#!/usr/bin/env python3
"""GS4P1 v1.1: a summary of Reading C (cia1_a1_results.json) and Reading D (cia1_a2_results.json) over all 12 branches of each
flux (2 stellar masses x 3 gas shapes x 2 footings), because the lanes' printed tables show only two of the three shapes.
Computes nothing new: it reads the committed results and prints, per flux and per model, the smallest and largest offset
Delta = log10(V_bar^2 / V_required^2), the number of branches worded "in tension", and the side counts.
    python3 -B gs4p1_v1_1_reading_summary.py
POST HOC readings; the governing result is NO SIDE. kappa = 1/2 FITTED; one disc excludes no model; not theory closed."""
import os, json
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); CI = os.path.join(HERE, "..", "CIA1_gs4_24110_ci21_aperture_search")
out = []
def P(s=""): print(s); out.append(s)
P("GS4P1 v1.1 summary of the two post hoc readings over all 12 branches per flux. The governing result is NO SIDE. kappa = 1/2 FITTED; not theory closed.")
P("Delta = log10(V_bar^2 / V_required^2): positive means the baryons give more speed than the model's requirement. 'T' counts branches worded in tension.")
for name, path, key in (("Reading C", "cia1_a1_results.json", "reading_C"), ("Reading D", "cia1_a2_results.json", "reading_D")):
    rows = json.load(open(os.path.join(CI, path)))[key]
    for tag in dict.fromkeys(e["flux"] for e in rows):
        es = [e for e in rows if e["flux"] == tag]; sides = dict(Counter(e["side"] for e in es))
        P(f"{name} | {tag} | branches {len(es)} | sides {sides}")
        for m in dict.fromkeys(r["model"] for r in es[0]["rows"]):
            v = [(r["Delta"], r["sigma"], r["wording"]) for e in es for r in e["rows"] if r["model"] == m]
            P(f"    {m:14s} Delta from {min(x[0] for x in v):+.2f} to {max(x[0] for x in v):+.2f} dex; Delta/sigma from {min(x[0] / x[1] for x in v):+.2f} to {max(x[0] / x[1] for x in v):+.2f}; T in {sum(x[2].startswith('in tension') for x in v)} of {len(v)}")
open(os.path.join(HERE, "gs4p1_v1_1_reading_summary.out"), "w").write("\n".join(out) + "\n")
