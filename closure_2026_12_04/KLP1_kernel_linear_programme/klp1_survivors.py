#!/usr/bin/env python3
"""KLP1: tabulate every LP optimum that passes G1 and G3 with mapped gamma_v >= TP6 (FROZEN_CRITERIA section 4):
SURVIVOR PENDING AUDIT (a candidate, not a result). Writes klp1_survivors.csv (nu on the node grid) and klp1_survivors.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import klp1_core as C
R = json.load(open(os.path.join(HERE, "klp1_lp.json"))); A = {r["label"].split(" (")[0]: r for r in json.load(open(os.path.join(HERE, "klp1_audit.json")))}
G = C.Grid(); cols, meta = [], {}
for q in ("B", "C"):
    for k, r in R[q].items():
        if r.get("x") is None:
            continue
        foot = k.split("_")[0]
        if r["gamma_mapped"] >= C.TP6[foot]:
            name = f"{q}_{k}"; cols.append((name, 1.0 + np.array(r["x"][:G.n])))
            a = A.get(f"{q} {k}", {})
            meta[name] = dict(label="SURVIVOR PENDING AUDIT", ye=r["ye"], gamma_mapped=r["gamma_mapped"], word=r["word"],
                              audit=dict(Q2_band=a.get("Q2_band"), Q2_KT7=a.get("Q2_KT7"), Q2_CW1_l2=a.get("Q2_CW1_l2"), Q2_AQUAL=a.get("Q2_AQUAL"),
                                         G1=a.get("G1_word"), G3=a.get("G3_word"), G3_ratios=a.get("G3"), gamma_v_pipeline=a.get("gamma_v_pipeline"),
                                         gamma_v_spread=a.get("gamma_v_spread"), G6="NOT RUN", G10a="NOT RUN"))
with open(os.path.join(HERE, "klp1_survivors.csv"), "w") as f:
    f.write("log10_y," + ",".join(n for n, _ in cols) + "\n")
    for j in range(G.n):
        f.write(f"{G.l10[j]:.4f}," + ",".join(f"{c[j]:.10g}" for _, c in cols) + "\n")
json.dump(meta, open(os.path.join(HERE, "klp1_survivors.json"), "w"), indent=1, default=float)
for n, m in meta.items():
    print(n, m["ye"], round(m["gamma_mapped"], 4), m["audit"]["G1"], m["audit"]["G3"], m["audit"]["gamma_v_pipeline"])
