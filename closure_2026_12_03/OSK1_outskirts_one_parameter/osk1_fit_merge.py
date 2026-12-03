#!/usr/bin/env python3
"""OSK1 step 1: join osk1_fit_canonical.* and osk1_fit_alt.* into osk1_fit.json / .out (no number is recomputed). Adopts nothing."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
RES = dict(lane="OSK1", step="1 fit on G11a", criteria="518643e0df", checks={}, scan={}, fit={}, words={}, seconds={}); OUT = []
for f in ("canonical", "alt"):
    J = json.load(open(os.path.join(HERE, f"osk1_fit_{f}.json")))
    for k in ("scan", "fit", "words"): RES[k].update(J[k])
    for k, v in J["checks"].items():
        if isinstance(v, dict) and f in v: RES["checks"].setdefault(k, {})[f] = v[f]
        else: RES["checks"][f"{k}|{f}"] = v
    RES["seconds"][f] = J.get("seconds"); OUT += open(os.path.join(HERE, f"osk1_fit_{f}.out")).read().splitlines()
json.dump(RES, open(os.path.join(HERE, "osk1_fit.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "osk1_fit.out"), "w").write("\n".join(OUT) + "\n")
print("joined:", {k: v for k, v in RES["words"].items()})
