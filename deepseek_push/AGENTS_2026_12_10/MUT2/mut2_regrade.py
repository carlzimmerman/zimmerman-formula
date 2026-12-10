#!/usr/bin/env python3
"""MUT2 regrade: re-grade a stored member from a fresh process (the criteria's verify-a-win).
usage: python3 -u mut2_regrade.py <genome.json> [--mutate]
"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mut2_core as M
P = M.M1.P
g = json.load(open(sys.argv[1])) if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else M.FORM_B
P(f"MUT2 regrade; kappa = 1/2 and 5.41 FITTED; footings never pooled; no network")
P("member: " + json.dumps(g, sort_keys=True)[:600])
for f in M.FOOT:
    r = M.evaluate(g, f, a0m=(10 * M.A0[f] if "--mutate" in sys.argv else None))
    P(f"[{f}] {r['stage']} {r.get('tally')} N_fit {M.n_fit(g)}")
    if r["stage"] == "card":
        P("  row " + json.dumps(r["row"]))
        P("  dist " + json.dumps({k: (None if v is None else round(float(v), 4)) for k, v in r["dist"].items()}))
        g10 = r["num"].get("G10c", {})
        for lev in ("L1", "L2", "P"):
            x = g10.get(lev, {})
            P(f"  G10c {lev}: {x.get('n_words')}/5 hud {x.get('hud_med'):+.4f} rms {x.get('rms'):.4f}")
    else:
        P("  why " + str(r.get("why")))
