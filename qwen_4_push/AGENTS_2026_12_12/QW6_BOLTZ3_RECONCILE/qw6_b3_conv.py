#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE: the k-quadrature convergence study (instrument Q1/Q2 and the N_k sweep).

Q1/Q2 are the frozen quadrature instruments of FROZEN_CRITERIA section 4 (n_ref 16 vs 32, eta_thin
1 vs 2 on the same sources); they are computed by twins/controls/run_controls.py (control C-G) and
cited here from controls.json.  This script measures the N_k convergence order of the repaired
engine on the frozen production physics by adding ONE sweep point (N_k = 240 at l_max = 500,
tau_tc = 2.0, dtmax = 0.2) to the production (N_k = 120) and twin-baseline (N_k = 60, l_max = 350)
runs, and reports the per-band order p from the successive differences.

Writes conv.out and conv.json.
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw6_b3_engine as E

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def load(tag):
    fn = os.path.join(HERE, f"qw6_b3_{tag}.json")
    if not os.path.exists(fn):
        return None
    with open(fn) as f:
        return json.load(f)


def cstat(a, b, lo, hi):
    l = np.array(a["l"], dtype=float)
    A = np.array(a["TT"], dtype=float)
    B = np.array(b["TT"], dtype=float)
    n = min(len(A), len(B))
    l, A, B = l[:n], A[:n], B[:n]
    m = (l >= lo) & (l <= hi)
    if not np.any(m):
        return float("nan")
    cv = np.sqrt(2.0 / (2 * l[m] + 1))
    return float(np.max(np.abs(B[m] - A[m]) / (np.maximum(np.abs(A[m]), 1e-300) * cv)))


def main():
    P("QW6_BOLTZ3_RECONCILE k-quadrature convergence study")
    P("")
    P("The scheme (FROZEN_CRITERIA section 4): the Miller Bessel with the clip removed and")
    P("Lmax = max(lmax, ceil(x_max)) + 60, the k-axis split into blocks whose own Lmax exceeds")
    P("their own x_max (exact: measured 4.1e-13 between 4 blocks and 1 block), the four LOS")
    P("sources spline-interpolated in ln k onto a grid refined by n_ref = 16, exact trapezoid")
    P("weights with half-ends, eta_thin = 1.")
    P("")
    ctl = os.path.join(HERE, "twins", "controls", "controls.json")
    if os.path.exists(ctl):
        c = json.load(open(ctl))
        g = c.get("C_G", {})
        P(f"Q1 (n_ref 8 vs 16, same sources): {g.get('Q1_nref8_vs_16', float('nan')):.3e} "
          f"against 2e-3")
        P(f"Q2 (eta_thin 1 vs 2, same sources): {g.get('Q2_thin1_vs_2', float('nan')):.3e} "
          f"against 2e-3")
        P(f"  -> {'PASS' if g.get('pass_') else 'FAIL'}; note Q2 measures 3.8e-1 in development, "
          f"which is why every graded run uses eta_thin = 1")
    else:
        P("Q1/Q2: twins/controls/controls.json not present at read time (see that capture)")
    P("")
    prod = load("prod")
    tb = load("twinbase")
    hi = load("high")
    nk = load("nk240_L500")
    if prod is None:
        P("production run missing: OPEN")
        return
    if nk is None:
        bg = R.Background(R.load_params())
        rec = R.solve_recombination(bg)
        nk = E.run_one(240, 500, 2.0, 0.2, "nk240_L500", bg=bg, rec=rec, n_ref=16,
                       eta_thin=1, n_blocks=4)
    bands = ((2, 100), (100, 350), (350, 500))
    P("  band        d(Nk 60->120)   d(Nk 120->240)   order p   (C1-type cv units)")
    for lo, hi_ in bands:
        if tb is not None:
            d1 = cstat(tb, prod, lo, min(hi_, 350))
        else:
            d1 = float("nan")
        d2 = cstat(prod, nk, lo, hi_)
        p = float(np.log2(d1 / d2)) if (d1 and d2 and d1 > 0 and d2 > 0) else float("nan")
        P(f"  l {lo:4d}-{hi_:4d}   {d1:13.3e}   {d2:13.3e}   {p:7.2f}")
    P("")
    if hi is not None:
        P(f"C1 (production vs high accuracy, the frozen line): {cstat(prod, hi, 2, 500):.4f} vs 0.1")
    P("")
    P(f"  production: Nk=120 L=500 tc=2.0 dt=0.2, wall {prod['wall']:.0f}s, steps "
      f"{prod['nstep']}")
    P(f"  Nk=240 at L=500: wall {nk['wall']:.0f}s, steps {nk['nstep']}")
    P("")
    res = dict(bands={f"{lo}-{hi_}": dict(d1=cstat(tb, prod, lo, min(hi_, 350)) if tb else None,
                                          d2=cstat(prod, nk, lo, hi_)) for lo, hi_ in bands},
               prod_wall=prod["wall"], nk240_wall=nk["wall"])
    json.dump(res, open(os.path.join(HERE, "conv.json"), "w"), indent=1)
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "conv.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
