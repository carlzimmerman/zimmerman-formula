#!/usr/bin/env python3
"""P4R1 POST-RESULT information (NOT in the frozen criteria; forms no word): leave-one-out around the justified corner
at L* = 0 -- each corner factor returned to its central level in turn, and pairs of the two strongest.  Execs p4r1.py
(committed) up to its grading section, so tables, likelihoods and checks are identical.  Adopts nothing."""
import os, sys, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "p4r1.py")).read()
cut = src.index("# ------------------------------------------------------------------ grade L* = 0")
ns = {"__file__": os.path.join(HERE, "p4r1.py"), "__name__": "p4r1_slice"}
exec(compile(src[:cut], ns["__file__"], "exec"), ns)
R = json.load(open(os.path.join(HERE, "p4r1.json")))
out = {}; lines = ["P4R1 POST-RESULT leave-one-out around the corner (L* = 0; information only)"]
for f in ns["A0"]:
    corner = R["results"][f]["corner_cfg"]; corner = {k: (float(v) if k in ("fb", "s", "h") else v) for k, v in corner.items()}
    facs = [k for k in corner if corner[k] != ns["CENTRAL"][k]]
    for r in range(0, len(facs) + 1):
        for keep in itertools.combinations(facs, r):
            c = dict(ns["CENTRAL"]); c.update({k: corner[k] for k in keep})
            x = ns["cell"](f, 0.0, c); lab = "+".join(keep) if keep else "central"
            out[f"{f}|{lab}"] = dict(Delta=x["Delta"], p_R=x["p_R"], word=x["word"])
            lines.append(f"[{f:9s}] {lab:22s} Delta {x['Delta']:+7.2f} p_R {x['p_R']:.3f} -> {x['word']}")
            print(lines[-1], flush=True)
json.dump(out, open(os.path.join(HERE, "p4r1_post.json"), "w"), indent=1)
open(os.path.join(HERE, "p4r1_post.out"), "w").write("\n".join(lines) + "\n")
