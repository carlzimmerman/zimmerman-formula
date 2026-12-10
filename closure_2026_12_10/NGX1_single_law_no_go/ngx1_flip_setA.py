#!/usr/bin/env python3
"""NGX1 D3 flip applied to Set A (D7): over every graded member passing R1, R4 (RAW2 raw) and R7's four SPARC words,
X_need = max(-0.10 - med R5, -0.10 - med R6, line105 - med R7); X_flip = min.  Writes ngx1_flip_setA.json."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import ngx1_core as C, ngx1_report as Rp
out = {}
for foot in C.FOOT:
    out[foot] = {}
    for var in Rp.VARS:
        mem = Rp.grid_rows(foot, var) + Rp.spline_rows(foot, var)
        ok = [m for m in mem if m["rows"]["R1"]["ok"] and m["rows"]["R4"]["ok"] and Rp.sparc_words_ok(m["rows"])]
        if not ok:
            out[foot][var] = dict(n=0); continue
        b = min(ok, key=lambda m: Rp.x_need(m["rows"]))
        out[foot][var] = dict(n=len(ok), X_flip=Rp.x_need(b["rows"]), member=b["name"], f=b["f"],
                              R5=b["rows"]["R5"]["v"], R6=b["rows"]["R6"]["v"], R7=b["rows"]["R7"]["v"]["hud"],
                              gamma=b["rows"]["R4"]["v"], R1=b["rows"]["R1"]["v"])
        print(foot, var, out[foot][var], flush=True)
C.jdump(os.path.join(HERE, "ngx1_flip_setA.json"), out)
