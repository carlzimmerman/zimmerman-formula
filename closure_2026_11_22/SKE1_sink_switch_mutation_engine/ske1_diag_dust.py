#!/usr/bin/env python3
"""SKE1 POST HOC diagnostic (AMENDMENTS A2 reasoning, not a graded row): does residual dust inside x_k explain the over-fill?
For a stopped run, compare the simulated enclosed charge Q(<r) with (i) the law for the baryons alone and (ii) the static
held balance solved with the baryons PLUS the measured dust profile, s = law(y + delta), Q = s r^2 + D(<r).
Also prints the RAR offset log10(g_obs / g_law(g_bar)) at the same radii. Units G = a0 = M_b = 1.
Usage: python3 -I -B ske1_diag_dust.py  -> ske1_diag_dust.out / .json. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import ske1_shells as S
import ske1_engine as E

def law_s(y): return (-y + np.sqrt(y * y + 4 * y)) / 2

def one(args):
    fo, lM, k, W, F, A = args
    c = E.job(fo, lM, k, W, F, A, 500); c["return_state"] = True
    d = S.run(c); st = c["_state"]
    r = np.array(st["r"]); dq = np.array(st["dq"]); held = np.array(st["held"]); Qc = st["Qc"]; xk = c["x_k"]
    rows = []
    for f in (0.25, 0.5, 0.7, 1.0, 1.5):
        rr = f * xk; y = S.Mb(rr) / rr**2
        Dd = float(np.sum(dq[(~held) & (r < rr)])); Hh = float(np.sum(dq[held & (r < rr)])); Qsim = Qc + Dd + Hh
        Qb = float(S.Qlaw(rr)); Qpred = law_s(y + (Dd + Qc) / rr**2) * rr**2 + Dd + Qc
        g_obs = y + Qsim / rr**2; g_law = y + law_s(y)
        rows.append(dict(f=f, dust=Dd, held=Hh, Q_sim=Qsim, Q_law_baryons=Qb, Q_pred_baryons_plus_dust=Qpred,
                         rar_dex=math.log10(g_obs / g_law)))
    return dict(cfg=[fo, lM, k, W, F, A], D_k=d["D_k"], f_osc=d["f_osc"], forms=d["forms"], rows=rows)

if __name__ == "__main__":
    cases = [("canonical", lM, k, "apo", "F1", 1.0) for lM in (9.4, 10.9) for k in (2, 3)]
    with Pool(4) as p: res = p.map(one, cases)
    L = ["SKE1 POST HOC dust diagnostic (apo, F1, A 1, N_sh 500). Q in M_b; rar_dex = log10 g_obs/g_law(g_bar)."]
    for o in res:
        L.append(f"{o['cfg']}: D_k {o['D_k']:.3f} f_osc {o['f_osc']:.3f} forms {o['forms']}")
        for w in o["rows"]:
            L.append(f"   r = {w['f']:.2f} x_k: dust {w['dust']:.2f} held {w['held']:.2f} | Q_sim {w['Q_sim']:.2f}  law(baryons) {w['Q_law_baryons']:.2f}"
                     f"  law(baryons+dust) {w['Q_pred_baryons_plus_dust']:.2f} | RAR offset {w['rar_dex']:+.3f} dex")
    open(os.path.join(HERE, "ske1_diag_dust.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
    json.dump(res, open(os.path.join(HERE, "ske1_diag_dust.json"), "w"), indent=1)
