#!/usr/bin/env python3
"""NWT28, added after the numbers (DEPARTURES D3): the raw stack's grader fits a free level per lens bin, so it reads shapes only. This prints the level it needs, and KRR graded the same way.
    nice -n 10 python3 -B nwt28_raw.py -> nwt28_raw.out     Reads nwt28_vec.npz. Information only; adopts nothing; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
t = open(os.path.join(HERE, "..", "NWT7_capped_cold", "nwt7_g11a.py")).read(); exec(compile(t[:t.index("mode = sys.argv[1]")], os.path.abspath(__file__), "exec"))
V = np.load(os.path.join(HERE, "nwt28_vec.npz")); i0 = len(NS0["OUT"]); dk, CK = np.array(NS["dvec"]), np.array(NS["COV"])
for f in FOOTS:
    for nm in ("law alone", "(c) 6.41 M_b = LOWEST", "(a) lowered, 2 sigma", "(a) counting", "NEWTON + (a)"):
        m = V[f"{nm}|{f}"]; a, b, c = g_raw(m), NS0["grade_S"](m, dk, CK), g_krr(m)
        P(f"  [{f:9s}] {nm:24s} raw stack {a['chi2']:6.1f}, level data / model by lens bin " + " ".join(f"{x:.2f}" for x in a["lambda"]) + f" | KRR with its level freed too {b['chi2']:6.1f}, level " + " ".join(f"{x:.2f}" for x in b["lambda"]) + f" | KRR as graded {c['chi2']:7.1f}")
open(os.path.join(HERE, "nwt28_raw.out"), "w").write("\n".join(NS0["OUT"][i0:]) + "\n")
