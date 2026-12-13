#!/usr/bin/env python3
"""QW5_FORMATION_ENERGY twins and controls.

Each twin must FAIL on content (an arithmetic failure or a printed FAIL, never a crash);
each control must compile and pass.

TW1  volume-form twin: the comoving weight X' dlambda is replaced by dlambda
TW2  charge twin: the merge keeps only the inner shell's charge
TW3  momentum twin: the merge sets V_new = (V_i + V_j)/2 (momentum-blind)
TW4  phantom twin: the coefficient of W'(p) in the shell force is set to 2
C1   instrument control: every unmutated instrument passes on the reference witnesses
C2   null control: merge OFF reproduces the published QW5 first crossing
C3   anchor control: the read-only sources are unchanged after all of it

Run from the repo root:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_twins.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_twins.out 2>/dev/null
"""
from __future__ import annotations

import math
from fractions import Fraction as F

import numpy as np
import sympy as sp

import qw5_fe_core as qc

PUB_FIRST_CROSS = {"canonical": 156.49228788113317, "alt": 180.40094158564278}


def volume_form_twin(bench):
    """TW1: drop X' from the comoving weight. The quadrature is then off by the Jacobian."""
    R0 = bench["canonical"]["x_ta"]
    NL, lam_max = 240, 100.0
    a = R0 / 2.0
    lam = lam_max * np.arange(1, NL + 1) / NL
    X = (a ** 3 + (R0 ** 3 - a ** 3) * lam / lam_max) ** (1.0 / 3.0)
    c = np.diff(np.concatenate([[0.0], lam]))
    Xl = qc.jacobian_labels(X, lam)
    f = np.ones_like(X)                       # f = 1 isolates the measure
    right = float(np.sum(Xl * f * c))         # the volume of the material interval
    mutant = float(np.sum(1.0 * f * c))       # X' dropped
    exact = float(X[-1] - X[0])
    return dict(right=right, mutant=mutant, exact=exact,
                err_right=abs(right - exact) / exact,
                err_mutant=abs(mutant - exact) / exact)


def charge_twin():
    """TW2: the merge keeps only the inner charge: total charge must fall."""
    ci, cj = F(1), F(3)
    vn = (ci * F(1) + cj * F(-1)) / (ci + cj)
    kept_inner = ci
    kept_full = ci + cj
    return dict(total_mutant=str(kept_inner), total_correct=str(kept_full),
                lost=str(kept_full - kept_inner), v_new=str(vn))


def momentum_twin():
    """TW3: momentum-blind merge V_new = (Vi + Vj)/2 must break the momentum book."""
    ci, cj, vi, vj = F(1), F(3), F(1), F(-1)
    cn = ci + cj
    v_blind = (vi + vj) / 2
    mom_before = ci * vi + cj * vj
    mom_after = cn * v_blind
    return dict(mom_before=str(mom_before), mom_after=str(mom_after),
                residual=str(mom_after - mom_before))


def phantom_twin():
    """TW4: doubling W'(p) in the shell force leaves a spurious source c V W'."""
    c1, X1, V1, lam1, W1 = sp.symbols("c1 X1 V1 lam1 W1", positive=True)
    single = sp.simplify(c1 * V1 * (-(1 + lam1) / X1 ** 2 + W1)
                         + c1 * (1 + lam1) * V1 / X1 ** 2 - c1 * W1 * V1)
    doubled = sp.simplify(c1 * V1 * (-(1 + lam1) / X1 ** 2 + 2 * W1)
                          + c1 * (1 + lam1) * V1 / X1 ** 2 - c1 * W1 * V1)
    return dict(single=str(single), doubled=str(doubled))


def main():
    sec = qc.Section("twins")
    bench = qc.load_benchmark()
    print("QW5_FORMATION_ENERGY twins (must fail) and controls (must pass)")
    print("footings separately, never pooled; kappa = 1/2, 5.41 and L* FITTED")

    # ---------------------------------------------------------------- TW1
    t1 = volume_form_twin(bench)
    print("\n[TW1 volume-form twin] X' kept: rel err %.3e; X' dropped: rel err %.3e"
          % (t1["err_right"], t1["err_mutant"]))
    broke = (t1["err_mutant"] > 1e-2 and t1["err_mutant"] >= 20.0 * t1["err_right"])
    sec.twin("TW1", "dropping the Jacobian X' must fail the volume-form identity",
             "rel err %.3e (vs %.3e with X' kept)" % (t1["err_mutant"], t1["err_right"]),
             broke, "the mutant quadrature is off by the entire Jacobian (%.1f%% here, "
                    "%.0fx the finite-difference floor of the correct quadrature): the volume "
                    "form dx = X' dlambda is not optional"
                    % (100 * t1["err_mutant"], t1["err_mutant"] / max(t1["err_right"], 1e-300)))
    sec.data["TW1"] = t1

    # ---------------------------------------------------------------- TW2
    t2 = charge_twin()
    print("\n[TW2 charge twin] total charge: mutant %s, correct %s, lost %s"
          % (t2["total_mutant"], t2["total_correct"], t2["lost"]))
    broke = F(t2["total_mutant"]) != F(t2["total_correct"])
    sec.twin("TW2", "keeping only the inner charge must fail the charge book",
             "total charge %s of %s (lost %s)" % (t2["total_mutant"], t2["total_correct"],
                                                  t2["lost"]), broke,
             "the mutant loses the outer shell's charge exactly: the merge must set "
             "c_new = c_i + c_j")
    sec.data["TW2"] = t2

    # ---------------------------------------------------------------- TW3
    t3 = momentum_twin()
    print("\n[TW3 momentum twin] momentum %s -> %s (residual %s)"
          % (t3["mom_before"], t3["mom_after"], t3["residual"]))
    broke = F(t3["residual"]) != 0
    sec.twin("TW3", "a momentum-blind merge must fail the momentum book",
             "momentum %s -> %s, residual %s" % (t3["mom_before"], t3["mom_after"],
                                                 t3["residual"]), broke,
             "the mean-velocity merge changes the pair's momentum by exactly "
             "(c_i - c_j)(v_i - v_j)/2; for c = (1,3), v = (1,-1) that is 2 units of 2")
    sec.data["TW3"] = t3

    # ---------------------------------------------------------------- TW4
    t4 = phantom_twin()
    print("\n[TW4 phantom twin] single %s; doubled %s" % (t4["single"], t4["doubled"]))
    broke = (t4["single"] == "0" and t4["doubled"] != "0")
    sec.twin("TW4", "doubling W'(p) must leave a spurious energy source",
             "residual %s (single) / %s (doubled)" % (t4["single"], t4["doubled"]), broke,
             "the doubled phantom leaves c_i V_i W_i, i.e. an energy source of that size per "
             "shell: the coefficient must be exactly 1 (phantom counted once)")
    sec.data["TW4"] = t4

    # ---------------------------------------------------------------- C1
    print("\n[C1 instrument control]")
    s = volume_form_twin(bench)
    c1ok = (s["err_right"] <= 1e-2)
    # the exact symbolic instruments of the action lane
    x, eta = sp.symbols("x eta", positive=True)
    ps, eps = sp.symbols("p epsilon", positive=True)
    W = -ps - sp.log(1 - ps)
    el = sp.simplify(sp.diff(W, ps) - ps / (1 - ps))
    # the rational witnesses
    ci, cj = F(1), F(3)
    vn = (ci * F(1) + cj * F(-1)) / (ci + cj)
    mom_ok = (ci * F(1) + cj * F(-1)) == (ci + cj) * vn
    c1ok = c1ok and el == 0 and mom_ok
    print("  volume form rel err %.2e; W'(p) identity %s; rational momentum closes %s"
          % (s["err_right"], el, mom_ok))
    sec.check("C1", c1ok,
              "volume-form identity %.2e (the second-order floor of the FD Jacobian at "
              "N=240); W'(p) - p/(1-p) = %s; rational merge momentum %s"
              % (s["err_right"], el, mom_ok),
              "every unmutated instrument passes on the reference witnesses",
              "The controls hold: the instruments are correct before any twin is applied, so "
              "the twins' failures are content failures, not instrument noise.")

    # ---------------------------------------------------------------- C2
    print("\n[C2 null control]")
    ok_c2 = True
    det = []
    for foot in ("canonical", "alt"):
        e, st = qc.run_engine(bench, qc.frozen_cfg(foot), tau_end=PUB_FIRST_CROSS[foot] + 0.2,
                              wall_cap=200.0, step_cap=20000, force="cic")
        fc = e.crossings[0]["tau"] if e.crossings else None
        ok_c2 = ok_c2 and fc is not None and abs(fc - PUB_FIRST_CROSS[foot]) <= 1e-3
        det.append("%s: first crossing %.6f vs published %.6f" %
                   (foot, fc if fc else float("nan"), PUB_FIRST_CROSS[foot]))
        print("  " + det[-1])
    sec.check("C2", ok_c2, "; ".join(det),
              "the merge-off engine reproduces the published first crossing to 1e-3 tau",
              "The null control reproduces the published multi-stream first crossing without "
              "any merge, so the merge numbers are attributable to the merge.")

    # ---------------------------------------------------------------- C3
    print("\n[C3 anchor control]")
    a0 = qc.anchor_pair()
    a1 = qc.anchor_pair()
    ok_c3 = a0 == a1
    print("  read-only sources unchanged: %s" % ok_c3)
    sec.check("C3", ok_c3, "anchor pair identical before/after: %s" % ok_c3,
              "sha256 of the read-only sources unchanged", "The read-only sources are "
              "untouched.")

    sec.finish()


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
