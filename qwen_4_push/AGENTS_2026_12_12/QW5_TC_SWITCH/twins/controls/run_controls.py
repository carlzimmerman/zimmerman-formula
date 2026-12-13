#!/usr/bin/env python3
"""QW5_TC_SWITCH controls C-A..C-D (FROZEN_CRITERIA section 6). Each must PASS.

  C-A  the unmodified reference engine (qw5_tc_solve_core.Solver, as committed in QW5_BOLTZ2)
       driven by this lane's harness reproduces the committed QW5_BOLTZ2/qw5_boltz2_prod.json
       TT to <= 1e-12 relative at the production settings (N_k=120, l_max=500, tc=2, dt=0.2).
  C-B  K1 no-op on the improved scheme (the same settings twice), <= 1e-10.
  C-C  K2: the improved RHS against a 4th-order difference of its own trajectory, <= 1e-8.
  C-D  L4: the Lean DRV1 reductions at 1e-12, with the record MUTATE failing as predicted.
Writes twins/controls/controls.out and controls.json.
kappa = 1/2 FITTED; adopts nothing; changes no gate word.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, LANE)
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_solve_core as S
import qw5_tc_scheme as T

REF_JSON = os.path.join(os.path.dirname(LANE), "QW5_BOLTZ2", "qw5_boltz2_prod.json")
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def main():
    res = {}
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)

    # ---- C-A: the reference engine reproduces the committed production spectrum
    o = S.run_one(120, 500, 2.0, 0.2, tag="control_ref_prod", verbose=True)
    with open(REF_JSON) as f:
        ref = json.load(f)
    a = np.array(o["TT"])
    b = np.array(ref["TT"])[:len(a)]
    rel = float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300)))
    P(f"C-A (reference engine vs committed QW5_BOLTZ2/qw5_boltz2_prod.json): "
      f"max relative TT difference {rel:.3e} vs 1e-12 -> {'PASS' if rel <= 1e-12 else 'FAIL'}")
    res["C_A"] = dict(max_rel=rel, thr=1e-12, pass_=bool(rel <= 1e-12))

    # ---- C-B: K1 no-op on the improved scheme
    p1 = T.run_one(60, 350, 2.0, 0.2, "control_k1_a", verbose=False)
    p2 = T.run_one(60, 350, 2.0, 0.2, "control_k1_b", verbose=False)
    k1 = float(np.max(np.abs(np.array(p1["TT"]) - np.array(p2["TT"])) /
                      np.maximum(np.abs(p1["TT"]), 1e-300)))
    P(f"C-B (K1 no-op, improved scheme, same settings twice): {k1:.3e} vs 1e-10 -> "
      f"{'PASS' if k1 <= 1e-10 else 'FAIL'}")
    res["C_B"] = dict(max_rel=k1, thr=1e-10, pass_=bool(k1 <= 1e-10))

    # ---- C-C: K2
    sol = T.SolverTC(bg, rec, 30, 12, 2.0, 0.2, store="auto")
    k = np.array([0.05])
    y = RHS.init_state(k, sol.cos, 30, 12, eta_start=200.0)
    eta = 800.0
    d0 = sol.rhs_packed(eta, k, y, full=True)

    def rk4(yy, h):
        a1 = sol.rhs_packed(eta, k, yy, full=True)
        b1 = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * a1, full=True)
        c1 = sol.rhs_packed(eta + h / 2, k, yy + h / 2 * b1, full=True)
        d1 = sol.rhs_packed(eta + h, k, yy + h * c1, full=True)
        return yy + h / 6.0 * (a1 + 2 * b1 + 2 * c1 + d1)
    scale = float(np.max(np.abs(d0)))
    rels = {}
    for h in (0.005, 0.0025):
        yp1, yp2 = rk4(y, h), rk4(rk4(y, h), h)
        ym1, ym2 = rk4(y, -h), rk4(rk4(y, -h), -h)
        fd = (-yp2 + 8.0 * yp1 - 8.0 * ym1 + ym2) / (12.0 * h)
        rels[str(h)] = float(np.max(np.abs(fd - d0)) / max(scale, 1e-300))
    k2 = min(rels.values())
    P(f"C-C (K2, improved RHS vs 4th-order trajectory): {rels} vs 1e-8 -> "
      f"{'PASS' if k2 <= 1e-8 else 'FAIL'}")
    res["C_C"] = dict(rels=rels, thr=1e-8, pass_=bool(k2 <= 1e-8))

    # ---- C-D: L4
    l4 = RHS.lean_reduction_checks()
    ok = all(l4[k]["pass_"] for k in ("L4a", "L4b", "L4c", "L4d")) and \
        l4["L4e"]["fails_as_predicted"]
    P(f"C-D (L4 reductions): L4a-d at 1e-12, L4e fails as predicted -> "
      f"{'PASS' if ok else 'FAIL'}")
    res["C_D"] = dict(values={k: l4[k]["val"] for k in ("L4a", "L4b", "L4c", "L4d", "L4e")},
                      pass_=bool(ok))
    res["all_pass"] = bool(all(res[k]["pass_"] for k in ("C_A", "C_B", "C_C", "C_D")))
    json.dump(res, open(os.path.join(HERE, "controls.json"), "w"), indent=1)
    P("")
    P(f"all controls pass: {res['all_pass']}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "controls.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
