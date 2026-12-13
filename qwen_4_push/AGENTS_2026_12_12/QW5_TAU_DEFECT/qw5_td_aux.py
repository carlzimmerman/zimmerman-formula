"""QW5_TAU_DEFECT AUX: the defect-amplitude sweep at fixed N (a declared check).

Lane qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

WHY.  The frozen ladder gives only two defect amplitudes at each N (node lambda_0 = D,
cell lambda_0 = D/2).  The derived law's core claim -- delta tau_f is FIRST ORDER in the
defect amplitude lambda_0 -- is tested here directly, at fixed N, on a one-parameter
family

    lambda_i = lambda_0 + i (100 - lambda_0)/(N - 1),   lambda_0 in {0, D/4, D/2, 3D/4, D},

which is exactly the record's `edge` family at lambda_0 = 0 and exactly its `node` family
at lambda_0 = D.  Every other control (engine, dt rules, step cap, tolerances, IC map) is
the frozen one.  These runs are a CHECK: they enter no fit and no gate.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

import qw5_td_core as core


def main():
    t0 = time.time()
    N = 480
    D = core.D_of(N)
    lam0s = [0.0, D / 16, D / 8, D / 4, D / 2, 3 * D / 4, D]
    print(f"QW5_TAU_DEFECT AUX defect-amplitude sweep at fixed N={N} (D={D:.5f})")
    print("frozen engine read-only; label array lambda_0 + i*(100-lambda_0)/(N-1)")
    print("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
    before = core.anchor_pair()
    bench = core.qc.load_benchmark()
    out = dict(section="aux_defect_sweep", N=N, D=D, lam0=[float(v) for v in lam0s],
               termination=core.TERMINATION, runs={})
    for foot in core.FOOTINGS:
        rows = []
        for lam0 in lam0s:
            smy, A = core.run_sweep(lam0, N, foot, bench)
            rows.append(smy)
            print(f"  {foot:9s} lam0={lam0:.5f} {smy['condition']:14s} "
                  f"tau_zero={smy['tau_zero']:.6f} steps={smy['steps']} "
                  f"alpha={smy['alpha']:.6f} c={smy['c']:.5e} pair={smy['pair_end']} "
                  f"({smy['wall_s']:.1f}s)")
        out["runs"][foot] = rows
        base = rows[0]["tau_zero"]
        print(f"  {foot}: delta_tau = tau(lam0=0) - tau(lam0), and delta/lam0:")
        for r in rows[1:]:
            dt_ = base - r["tau_zero"]
            print(f"     lam0={r['lam0']:.5f}  delta_tau={dt_:9.5f}  "
                  f"delta/lam0={dt_ / r['lam0']:9.2f}  "
                  f"delta/lam0^2={dt_ / r['lam0'] ** 2:9.1f}")
        # local exponents in lambda_0 between successive amplitudes
        print("     local exponent dln(delta)/dln(lam0):")
        for i in range(1, len(rows) - 1):
            a, b = rows[i], rows[i + 1]
            d1 = base - a["tau_zero"]
            d2 = base - b["tau_zero"]
            if d1 > 0 and d2 > 0:
                p = np.log(d2 / d1) / np.log(b["lam0"] / a["lam0"])
                print(f"       {a['lam0']:.5f} -> {b['lam0']:.5f}: p_loc={p:.4f}")
        # linearity residual of the two smallest amplitudes against delta = A*lam0
        # (fit through the two smallest non-zero amplitudes, extrapolate to D)
        nz = rows[1:]
        if len(nz) >= 2:
            x = np.array([r["lam0"] for r in nz])
            y = np.array([base - r["tau_zero"] for r in nz])
            A1 = float(np.sum(x * y) / np.sum(x * x))       # one-parameter through origin
            res = y - A1 * x
            print(f"     one-parameter law delta = {A1:.1f} * lam0: residuals "
                  f"{['%+.4f' % v for v in res]} (max {np.max(np.abs(res)):.4f})")
            out["runs"][foot + "_law"] = dict(A1=A1, res=[float(v) for v in res])
    after = core.anchor_pair()
    anch = core.print_anchors("aux", before, after)
    out["anchors_ok"] = bool(anch)
    out["wall_s"] = float(time.time() - t0)
    (core.HERE / "qw5_td_aux_results.json").write_text(json.dumps(out, indent=1))
    print(f"\nwall {out['wall_s']:.1f}s; anchors ok: {anch}")
    print(f"wrote qw5_td_aux_results.json")
    print(core.TERMINATION)
    return 0 if anch else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
