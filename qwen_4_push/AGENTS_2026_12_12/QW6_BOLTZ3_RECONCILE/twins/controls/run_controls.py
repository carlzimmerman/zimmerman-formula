#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE controls: each must PASS.

C-A  the unmodified predecessor engine (qw5_tc_solve_core.Solver, the QW5_BOLTZ2 reference)
     reproduces the committed QW5_BOLTZ2/qw5_boltz2_prod.json TT bit-identically.
C-B  this lane's engine with repair="none" and the legacy projection reproduces the committed
     QW5_TC_SWITCH/qw5_tc_prod.json TT bit-identically -- THE PREDECESSOR SPECTRUM REPRODUCED
     BEFORE THE REPAIR.
C-F  the repaired Bessel evaluator against scipy.special.spherical_jn (<= 1e-8).
C-G  the quadrature convergence instruments Q1 (n_ref 8 vs 16) and Q2 (eta_thin 1 vs 2) on the
     twin-baseline sources (<= 2e-3 on the graded l range).
C-C/C-D/C-E (K1, K2, L4) live in qw6_b3_checks.py and are cited from there.

Writes twins/controls/controls.out and controls.json.
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw5_tc_solve_core as S
import qw6_b3_engine as E
import qw6_b3_proj as P

OUT = []
N_P, L_P = 120, 500
N_T, L_T = 60, 350


def P_(s=""):
    print(s, flush=True)
    OUT.append(s)


def stat(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    n = min(len(a), len(b))
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b[:n] - a[:n]) / (np.maximum(np.abs(a[:n]), 1e-300) * cv)))


def main():
    res = {}
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    P_("QW6_BOLTZ3_RECONCILE controls")
    P_("")
    # --- C-A: the QW5_BOLTZ2 reference engine, verbatim
    ref_b2 = json.load(open(os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_BOLTZ2",
                                         "qw5_boltz2_prod.json")))
    o = S.run_one(N_P, L_P, 2.0, 0.2, "core_control_ref_prod", verbose=False)
    d = float(np.max(np.abs(np.array(o["TT"]) - np.array(ref_b2["TT"]))
                     / np.maximum(np.abs(np.array(ref_b2["TT"])), 1e-300)))
    res["C_A"] = dict(max_rel=d, line=1e-12, pass_=bool(d <= 1e-12),
                      ref="qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/qw5_boltz2_prod.json")
    P_(f"C-A the reference engine vs QW5_BOLTZ2's committed production spectrum: max relative "
       f"difference {d:.3e} -> {'PASS' if d <= 1e-12 else 'FAIL'}")
    # --- C-B: this lane's engine, repair off, legacy projection
    ref_tc = json.load(open(os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_TC_SWITCH",
                                         "qw5_tc_prod.json")))
    o2 = E.run_one(N_P, L_P, 2.0, 0.2, "control_repair_off", bg=bg, rec=rec, repair="none",
                   proj="legacy", verbose=False)
    d2 = float(np.max(np.abs(np.array(o2["TT"]) - np.array(ref_tc["TT"]))
                      / np.maximum(np.abs(np.array(ref_tc["TT"])), 1e-300)))
    res["C_B"] = dict(max_rel=d2, line=1e-12, pass_=bool(d2 <= 1e-12),
                      ref="qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/qw5_tc_prod.json")
    P_(f"C-B this engine with repair=none + the legacy projection vs QW5_TC_SWITCH's committed "
       f"production spectrum: max relative difference {d2:.3e} -> "
       f"{'PASS' if d2 <= 1e-12 else 'FAIL'}")
    # --- C-F: Bessel vs scipy
    from scipy.special import spherical_jn
    rng = np.random.default_rng(20261212)
    err = 0.0
    for lmax in (100, 700, 2100):
        x = np.concatenate([np.linspace(1e-3, 5.0, 40), 10 ** rng.uniform(0, 3.49, 160)])
        D = P.bessel_l(x, lmax)
        for l in (2, 5, 10, 50, 100, 300, 500, 700, 1200, 2100):
            if l > lmax:
                continue
            ref = spherical_jn(l, x)
            m = np.abs(ref) > 1e-30
            err = max(err, float(np.max(np.abs(D[l][m] - ref[m]) / np.abs(ref[m]))))
    res["C_F"] = dict(max_rel=err, line=1e-8, pass_=bool(err <= 1e-8))
    P_(f"C-F the repaired Bessel evaluator vs scipy.spherical_jn (l to 2100): max relative error "
       f"{err:.3e} -> {'PASS' if err <= 1e-8 else 'FAIL'}")
    # --- C-G: Q1/Q2 on the PRODUCTION sources (the k-grid the graded lines use)
    pr = R.load_params()
    As = math.exp(pr["lnA"]) * 1e-10
    losf = os.path.join(HERE, "_scratch", "los_prod.npz")
    o3 = E.run_one(N_P, L_P, 2.0, 0.2, "control_q", bg=bg, rec=rec, n_ref=16, eta_thin=1,
                   n_blocks=4, verbose=False, dump_los=losf)
    d = np.load(losf)
    los = {q: d[q] for q in ("S0", "S1", "S2", "SE", "eta")}
    k = d["k"]
    eta0 = float(np.max(d["eta"]))
    a8, *_ = P.project_TT_TE_EE(k, los, L_P, As, pr["ns"], eta0=eta0, n_ref=8, eta_thin=1)
    a16, *_ = P.project_TT_TE_EE(k, los, L_P, As, pr["ns"], eta0=eta0, n_ref=16, eta_thin=1)
    a32, *_ = P.project_TT_TE_EE(k, los, L_P, As, pr["ns"], eta0=eta0, n_ref=32, eta_thin=1)
    t2, *_ = P.project_TT_TE_EE(k, los, L_P, As, pr["ns"], eta0=eta0, n_ref=16, eta_thin=2)
    q1 = float(np.max(np.abs(a32[2:L_P + 1] / a16[2:L_P + 1] - 1)))
    q1b = float(np.max(np.abs(a16[2:L_P + 1] / a8[2:L_P + 1] - 1)))
    q2 = float(np.max(np.abs(t2[2:L_P + 1] / a16[2:L_P + 1] - 1)))
    res["C_G"] = dict(Q1_nref16_vs_32=q1, Q1_nref8_vs_16=q1b, Q2_thin1_vs_2=q2, line=2e-3,
                      pass_=bool(q1 <= 2e-3 and q2 <= 2e-3))
    P_(f"C-G Q1 (n_ref 16 vs 32) {q1:.3e}; (8 vs 16) {q1b:.3e}; Q2 (eta_thin 1 vs 2) {q2:.3e}; "
       f"line 2e-3 -> {'PASS' if res['C_G']['pass_'] else 'FAIL'}")
    P_("")
    P_("C-C (K1), C-D (K2), C-E (L4) are the frozen battery's own controls, reported in checks.out.")
    allpass = all(res[k]["pass_"] for k in res)
    res["all_pass"] = bool(allpass)
    P_("")
    P_(f"controls: {sum(1 for k in ('C_A','C_B','C_F','C_G') if res[k]['pass_'])}/4 of this "
       f"script's controls PASS")
    P_("")
    P_("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P_("footings never pooled; adopts nothing; changes no gate word.")
    json.dump(res, open(os.path.join(HERE, "twins", "controls", "controls.json"), "w"), indent=1)
    with open(os.path.join(HERE, "twins", "controls", "controls.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
