#!/usr/bin/env python3
"""SKE1 screening table for one switch arm (reads results.jsonl; N_sh 500). Usage: python3 -I -B ske1_peek.py W [k ...]
Prints per (k, F, A): D_k, f_osc, layout, dust inside x_k, gates at log M_b 9.4 | 10.9 (canonical) and whether both FORM."""
import json, sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
W = sys.argv[1]; ks = [int(x) for x in sys.argv[2:]] or [1, 2, 3]
rows = [json.loads(l) for l in open(os.path.join(HERE, "results.jsonl")) if l.strip()]
T = {}
for d in rows:
    if d["nsh"] == 500 and d["W"] == W and d["k"] in ks and d["footing"] == "canonical" and d["logMb"] in (9.4, 10.9):
        T.setdefault((d["k"], d["F"], d["A"]), {})[d["logMb"]] = d
nb = 0
for key in sorted(T, key=lambda q: (q[0], int(q[1][1:]) if q[1][1:].isdigit() else 0, q[2])):
    c = T[key]
    if len(c) < 2: continue
    both = c[9.4]["forms"] and c[10.9]["forms"]; nb += both
    def g(x): return ("S" if x["stops"] else "-") + ("H" if x["holds"] else "-") + ("L" if x["lay_ok"] else "-") + ("" if x["health"] else "!")
    print(f"k{key[0]} {key[1]:>3} A {key[2]:>5g} | " + " | ".join(
        f"{m}: D {c[m]['D_k']:.2f} fo {c[m]['f_osc']:.3f} lay {c[m]['layout_dex']:.3f} dust {c[m]['dust_inside_xk']:.2f} clip {c[m]['clip_frac']:.0e} {g(c[m])}"
        for m in (9.4, 10.9)) + ("   <== FORMS BOTH" if both else ""))
print(f"{W}: {nb} (k, F, A) form both screening cells, of {sum(len(c) == 2 for c in T.values())} complete")
