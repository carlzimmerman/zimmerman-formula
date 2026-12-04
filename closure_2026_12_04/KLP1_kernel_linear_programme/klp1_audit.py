#!/usr/bin/env python3
"""KLP1 stage 5: audit of every optimum kernel through the record's own nonlinear codes, no tuning, engine conventions.
Rows per kernel: |Q2| / Park by the exact band evaluation of the KT7 integral (DEPARTURES D3; G1 is read on it), by the engine's KT7 route (q_kt7, copied) and by CW1's l = 2 multipole route near the Sun
(engine tool check T4's second route); G3 by CW1's l = 0 monopole at Mars and Saturn plus the tide; gamma_v by the copied ARA5
pipeline route; |Q2| / Park by ARA2's one-field AQUAL solver (spot check, headline kernels only; ARA2's inner boundary at
0.01 r_M assumes 1 - mu negligible there, so nu - 1 at y = 1e4 is printed beside it). G6 and G10a: NOT RUN (quoted rows in the
engine, no runnable grader for a new kernel).
Run: OMP_NUM_THREADS=1 nice -n 10 python3 -B klp1_audit.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import klp1_core as C  # noqa: E402
import klp1_pipe as PP  # noqa: E402

OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def kernel_from(v):
    G = C.Grid()
    v = np.asarray(v, float)[:G.n]
    nm1 = lambda y: G.eval_table(v, np.asarray(y, float))
    return G, v, nm1


def yNe_robust(nm1, et):
    return brentq(lambda y: y * (1.0 + float(nm1(np.array([y]))[0])) - et, 1e-12, et + 1e-9, xtol=1e-15, rtol=1e-14)


def aqual_q2(nm1, foot):
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_03/ARA2_bare_law_relativistic_action"))
    import q2_aqual_new as A2
    sys.path.pop(0)
    yy = np.logspace(-16, 16, 64001); xx = yy * (1 + nm1(yy))
    xx = np.maximum.accumulate(xx) * (1 + 1e-15 * np.arange(xx.size) / xx.size)     # closure: flat y nu -> tiny slope
    lx, ly = np.log(xx), np.log(yy)
    mu = lambda x: np.exp(np.interp(np.log(np.maximum(np.asarray(x, float), 1e-300)), lx, ly)) / np.maximum(np.asarray(x, float), 1e-300)
    a0 = A2.A0[foot]
    Gd = A2.Grid()
    u, it, du, mu_e, L_e = A2.solve(Gd, mu, C.GEXT / a0)
    qzz, sp = A2.quadrupole(Gd, u)
    return A2.q2_si(abs(qzz), a0) / C.PARK, it, du


def audit(label, v, foot, do_aqual):
    G, v, nm1 = kernel_from(v)
    row = dict(label=label, foot=foot)
    a0s = C.A0_ENG_SUN[foot]; et = C.GEXT / a0s
    yS = yNe_robust(nm1, et)
    row["Q2_KT7"] = abs(C.q_kt7(nm1, yS)) * C.q2_factor(a0s) / C.PARK
    row["Q2_band"] = abs(float(C.resp_q_swap(G, yS) @ v)) * C.q2_factor(a0s) / C.PARK      # D3: exact for the tabulated kernel
    nu = lambda y: 1.0 + nm1(y)
    s = PP.Solver(yS, nu)
    row["Q2_CW1_l2"] = s.q2_route2(0.003) * a0s ** 1.5 / math.sqrt(C.GM_SUN) / C.PARK
    rM = math.sqrt(C.GM_SUN / a0s)
    g3 = {}
    for nm_, R_, B_ in (("Mars", C.R_MARS, C.B_MARS), ("Saturn", C.R_SAT, C.B_SAT)):
        m = abs(s.mono(R_ / rM)) * a0s; t = (2 / 3) * row["Q2_KT7"] * C.PARK * R_
        g3[nm_] = (m / B_, t / B_)
    row["G3"] = g3
    row["G3_word"] = "PASSES" if all(max(a, b) <= 1 for a, b in g3.values()) else "FAILS"
    row["G1_word"] = "PASSES" if row["Q2_band"] <= 1 + 1e-6 else "FAILS"      # read on the exact band evaluation (D3)
    g, sp, each = PP.gamma_v(nu, foot)
    row["gamma_v_pipeline"] = g; row["gamma_v_spread"] = sp; row["gamma_each"] = each
    row["nu_minus_1_at_1e4"] = float(nm1(np.array([1e4]))[0])
    if do_aqual:
        t0 = time.time()
        try:
            q, it, du = aqual_q2(nm1, foot)
            row["Q2_AQUAL"] = q; row["AQUAL_iter"] = it; row["AQUAL_change"] = du
        except Exception as ex:      # noqa: BLE001
            row["Q2_AQUAL"] = None; row["AQUAL_error"] = repr(ex)[:200]
        row["AQUAL_s"] = time.time() - t0
    P(f"  {label} [{foot}]: |Q2|/Park band (exact) {row['Q2_band']:.4f}, engine KT7 quadrature {row['Q2_KT7']:.4f}, CW1 l=2 {row['Q2_CW1_l2']:.4f}"
      + (f", AQUAL {row.get('Q2_AQUAL')}" if do_aqual else "")
      + f"; G3 Mars {g3['Mars'][0]:.2g}/{g3['Mars'][1]:.2g}, Saturn {g3['Saturn'][0]:.2g}/{g3['Saturn'][1]:.2g} -> G1 {row['G1_word']}, G3 {row['G3_word']}; "
      f"gamma_v pipeline {g:.4f} (spread {sp:.4f}); nu - 1 at y = 1e4: {row['nu_minus_1_at_1e4']:.2e}")
    return row


def main():
    R = json.load(open(os.path.join(HERE, "klp1_lp.json")))
    rows = []
    P("KLP1 audit (engine conventions, no tuning). Scope: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.")
    for key, r in R["A"].items():
        if r.get("x") is not None and key.endswith("_0.05"):
            rows.append(audit(f"A {key} (LP min {r['minQ2_overPark']:.4f})", r["x"], key.split("_")[0], True))
    for key, r in R["B"].items():
        if r.get("x") is not None:
            rows.append(audit(f"B {key} (LP P {r['maxP']:.4g}, mapped {r['gamma_mapped']:.4g})", r["x"], key.split("_")[0], True))
    for key, r in R["C"].items():
        if r.get("x") is not None:
            rows.append(audit(f"C {key} (LP P {r['maxP']:.4f}, mapped {r['gamma_mapped']:.4f})", r["x"], key.split("_")[0], key.endswith("_0.05")))
    json.dump(rows, open(os.path.join(HERE, "klp1_audit.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "klp1_audit.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
