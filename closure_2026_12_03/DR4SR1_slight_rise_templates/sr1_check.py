#!/usr/bin/env python3
"""DR4SR1 second path: recompute the headline form-(i) chi2 values (A = 1 and A free, both footings) from the tables in
sr1_results.json alone (Delta, covariance per template, template shapes), with Cholesky whitening and numpy lstsq.
Independent of sr1_fit.py's GLS code.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "sr1_results.json")))
T = J["table"]
D = np.array(T["Delta"])[:12]
MAP = {"canonical": dict(TP6="TP6_canonical", TP0="TP0_canonical", THAT="T_canonical", G018t="G018t", G018r="G018r", S8lo="S8lo",
                         S8hi="S8hi", BL="H2_canonical", COMP="COMP"),
       "alt": dict(TP6="TP6_alt", TP0="TP6_alt", THAT="T_alt", G018t="G018t", G018r="G018r", S8lo="S8lo", S8hi="S8hi",
                   BL="H2_alt", COMP="COMP")}
lines, worst = [], 0.0


def chi2_ls(y, X, C):
    L = np.linalg.cholesky(C)
    yw = np.linalg.solve(L, y)
    Xw = np.linalg.solve(L, X)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    return float(r @ r), beta


for f, m in MAP.items():
    CN = np.array(T["C"]["H0"])
    c2N, bN = chi2_ls(D, np.ones((12, 1)), CN)
    ref = J["fits_all"][f]["N"]["i"]["fixed"]["chi2"]
    worst = max(worst, abs(c2N - ref))
    lines.append(f"{f:9s} N     chi2 {c2N:8.4f} (sr1_fit {ref:8.4f})  b {bN[0]:+.4f}")
    for key, h in m.items():
        C = np.array(T["C"][h]); S = np.array(T["shapes"][h])[:12]
        c2a, _ = chi2_ls(D - S, np.ones((12, 1)), C)
        c2b, be = chi2_ls(D, np.column_stack([np.ones(12), S]), C)
        ra = J["fits_all"][f][key]["i"]["fixed"]["fit"]["chi2"]
        rb = J["fits_all"][f][key]["i"]["free"]["fit"]["chi2"]
        worst = max(worst, abs(c2a - ra), abs(c2b - rb))
        lines.append(f"{f:9s} {key:5s} A=1 chi2 {c2a:8.4f} (sr1_fit {ra:8.4f}); A free chi2 {c2b:8.4f} (sr1_fit {rb:8.4f}) A {be[1]:+.3f}")
lines.append(f"largest difference {worst:.2e} -> {'AGREE to 1e-6' if worst < 1e-6 else 'DISAGREE'}")
print("\n".join(lines))
open(os.path.join(HERE, "sr1_check.out"), "w").write("\n".join(lines) + "\n")
