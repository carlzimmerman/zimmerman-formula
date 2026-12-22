#!/usr/bin/env python3
"""CFF1 layout 2 under the frozen sweeps (KiDS-1000, GDC1 gas, HSC gas -0.092 dex, nodes every 0.4 dex), fast evaluator, with the frozen lines and
with the record's full X-COP line.   python3 cff1_sweep2.py -> cff1_sweep2.out, tmp/sweep2.json    kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import importlib.util, json, os
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
V = {"main inputs": ({}, None), "KiDS-1000 for Legacy": ({"L_base": "K_base", "M_f": "K2_f", "M_h": "K2_h"}, None), "GDC1 calibrated gas": ({"L_base": "C_base", "M_f": "C2_f", "M_h": "C2_h"}, "Gcal"), "HSC gas -0.092 dex": ({}, "Gdeep"), "nodes every 0.4 dex": ({}, None)}
def one(a):
    lab, full = a; ren, gas = V[lab]; sp = importlib.util.spec_from_file_location("rms", os.path.join(HERE, "cff1_rms.py")); R = importlib.util.module_from_spec(sp); sp.loader.exec_module(R); C = R.C; J0 = C.J
    M0 = R.Model3(2) if full else None                                    # the X-COP scatter model is read before the renaming
    def J(*p):
        f = p[-1]
        for x, y in ren.items(): f = f.replace(x, y) if f.startswith(x) else f
        if gas and f.startswith("t2_HSC_"): f = f[:-5] + f"_{gas}.json"
        return J0(*p[:-1], f)
    C.J = J; m = C.Model2(2)
    if full:
        r2 = m.raw; m.lab.append(("X-COP", "rms / 0.05")); m.samp = np.array([x for x, _ in m.lab]); m.corr = np.zeros(len(m.lab)); m.raw = lambda l: np.r_[r2(l), M0.rms(l, M0.m) / 0.05]
    nd = np.arange(12.2, 14.61, 0.4) if lab.startswith("nodes") else None; a_, l = C.S.minimax(m, "A", nodes=nd, starts=10); c_, lc = C.S.minimax(m, "C", nodes=nd, starts=5); return lab, full, a_, c_, list(map(float, l)), float(np.abs(m.score(np.ones(C.NK))).max())
if __name__ == "__main__":
    jobs = [(k, f) for f in (False, True) for k in V]; out = []; O = {}
    with ProcessPoolExecutor(8) as ex: R = list(ex.map(one, jobs))
    for lab, full, a, c, l, r in R:
        s = f"{'full X-COP line' if full else 'frozen lines   '} | {lab:22s} class A t* {a:.2f} {'(a function)' if a <= 2 else '(none)      '}  class C {c:.2f}  record {r:.2f} | lam " + " ".join(f"{x:.2f}" for x in l); print(s); out.append(s); O[f"{lab}|{full}"] = [a, c]
    json.dump(O, open(os.path.join(HERE, "tmp", "sweep2.json"), "w")); open(os.path.join(HERE, "cff1_sweep2.out"), "w").write("CFF1 layout 2 sweeps, fast evaluator (the real graders moved the two main solutions by +0.03 and +0.11)\n" + "\n".join(out) + "\n")
