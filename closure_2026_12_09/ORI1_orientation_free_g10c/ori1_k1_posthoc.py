#!/usr/bin/env python3
"""ORI1 post hoc (D6, information only, not in any word): K1's bias over 30 planted realisations. The frozen K1
tolerance (0.03) is below one realisation's scatter (bootstrap +-0.1), so the bias is read from the mean of many.
Runs ori1.py's definitions up to K1 (no real-data grade).  python3 -B ori1_k1_posthoc.py -> ori1_k1_posthoc.out"""
import os, io, contextlib, numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ori1.py")).read(); cut = src.index('P("\\nK1 planted')
g = {"__file__": os.path.abspath("ori1.py"), "__name__": "k1ph"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "ori1.py", "exec"), g)
out = []
for f in ("canonical", "alt"):
    ds = []
    for k in range(30):
        pl = g["plant"](g["HUD"], f, seed=g["SEED"] + 1000 + k)
        Z = g["zgrid"](pl, [g["vlaw"](r, g["A0"][f]) for r in pl], [r["W"] for r in pl], g["sig_raw"](6.0), g["CFG_C"])
        ds.append(g["solve_s"](Z))
    ds = np.array(ds)
    out.append(f"[{f}] planted Delta_T1 over 30 realisations: mean {ds.mean():+.3f} +- {ds.std(ddof=1)/np.sqrt(len(ds)):.3f} (s.e.), scatter {ds.std(ddof=1):.3f}; seed-1 plant -0.051")
open("ori1_k1_posthoc.out", "w").write("\n".join(out) + "\n"); print("\n".join(out))

# (b) post hoc: the per-object reading (RAW10's chain: K 0.926, q0 0.30, i from q) on the same law-obeying plants
for f in ("canonical", "alt"):
    m = []
    for k in range(30):
        pl = g["plant"](g["HUD"], f, seed=g["SEED"] + 1000 + k)
        m.append(float(np.median(g["delta_raw"](pl, g["A0"][f]))))
    m = np.array(m)
    out.append(f"[{f}] per-object (RAW10 chain) median on the same 30 law-obeying aligned plants: mean {m.mean():+.3f} +- {m.std(ddof=1)/np.sqrt(len(m)):.3f}, scatter {m.std(ddof=1):.3f}")
open("ori1_k1_posthoc.out", "w").write("\n".join(out) + "\n"); print("\n".join(out[-2:]))
