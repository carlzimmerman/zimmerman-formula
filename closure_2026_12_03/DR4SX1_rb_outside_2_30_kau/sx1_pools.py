#!/usr/bin/env python3
"""DR4SX1 post-processing (information only, written after the result): each template's excess over Newton (64-sky mean minus the
H0 mean) pooled over the close, mid and far bins with the data's own weights (1/sigma_b^2 of sx1_results.json), so that the
measured pools and the templates' pools are on the same footing.  Reads sx1_results.json only; no data, no new mock.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "sx1_results.json")))
W = d["words_data"]
sig = np.array(W["sigma"]); w = 1 / sig ** 2
pr = d["predictions"]["all"]
H0 = np.array(pr["H0"]["mean"])
POOLS = {"close 0.3-2": list(range(0, 5)), "mid 2-30": list(range(5, 12)), "far 30-100": list(range(12, 15))}
lines = ["DR4SX1 pooled template excess over Newton + noise + perspective (data weights; information, written after the result)"]
out = {}
for h in ("T_canonical", "T_alt", "H2_canonical", "H2_alt", "COMP", "H0_flat", "H0_f1.3", "H0_noP"):
    S = np.array(pr[h]["mean"]) - H0
    out[h] = {k: float(np.sum(w[ix] * S[ix]) / np.sum(w[ix])) for k, ix in POOLS.items()}
    lines.append(f"  {h:13s} " + "  ".join(f"{k} {v:+.4f}" for k, v in out[h].items()))
lines.append("  measured     " + "  ".join(f"{k} {v[0]:+.4f} +- {v[1]:.4f}" for k, v in
                                           zip(POOLS, (W["close"], W["mid"], W["farpool"]))))
lines.append("kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")
json.dump(out, open(os.path.join(HERE, "sx1_pools.json"), "w"), indent=1)
open(os.path.join(HERE, "sx1_pools.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
