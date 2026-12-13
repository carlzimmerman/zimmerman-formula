#!/usr/bin/env python3
"""QW5_TC_SWITCH twins X1-X4 (FROZEN_CRITERIA section 6). Each must FAIL on content:
max_l |C_l^X - C_l^prod|/(C_l^prod cv) > 0.1 (TT), at N_k = 60, l_max = 350, tau_tc = 2.0.

  python3 twins/run_twins.py x1   -> twins/X1_no_tc.out   (tc phase disabled)
  python3 twins/run_twins.py x2   -> twins/X2_slip_sign.out (slip sign flipped)
  python3 twins/run_twins.py x3   -> twins/X3_legacy_drag.out (legacy anti-drag)
  python3 twins/run_twins.py x4   -> twins/X4_zeroth_tc.out (zeroth-order tc + the T1 instrument)
kappa = 1/2 FITTED; adopts nothing; changes no gate word.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import qw5_tc_recomb as R
import qw5_tc_scheme as T

NK, LM, TCL, DT = 60, 350, 2.0, 0.2
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def frozen_stat(a, b):
    a, b = np.asarray(a), np.asarray(b)
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def prod():
    """The production twin baseline: N_k = 60, l_max = 350 (the smoke run of the engine)."""
    fn = os.path.join(os.path.dirname(HERE), "qw5_tc_smoke_prod.json")
    if os.path.exists(fn) and os.environ.get("TWIN_FRESH") != "1":
        with open(fn) as f:
            return json.load(f)
    return T.run_one(NK, LM, TCL, DT, "smoke_prod", verbose=True)


def single_k(tcl, dtmax=0.05, tc="first", L=150, lmax=900):
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    kc = 0.04929378755478858
    kv = np.array([kc, kc * 1.0001])
    sol = T.SolverTC(bg, rec, L, 20, tcl, dtmax, tc=tc, store="all")
    es = 0.01 / 0.22
    r1 = sol.integrate(kv, es, sol.eta_late, sol.eta_late)
    r = sol.integrate(kv, es, bg.eta0, sol.eta_late, phase2=True, phase1_res=r1)
    import qw5_tc_solve_core as S
    clT, clTE, clE, DT, DE = S.project_TT_TE_EE(kv, r["los"], lmax, As, pr["ns"], eta0=bg.eta0)
    return DT[:, 0].copy(), sol.eta_tc, r["nstep"]


def t1_band(d, ref):
    band = slice(560, 821)
    a, b = d[band], ref[band]
    good = np.isfinite(a) & np.isfinite(b) & (np.abs(b) > 1e-300)
    raw = float(np.max(np.abs(a[good] / b[good] - 1.0))) if np.any(good) else float("nan")
    thr = 0.10 * np.max(np.abs(b[good])) if np.any(good) else np.inf
    m = good & (np.abs(b) >= thr)
    rob = float(np.max(np.abs(a[m] / b[m] - 1.0))) if np.any(m) else float("nan")
    return raw, rob


def main(which):
    P(f"QW5_TC_SWITCH twin {which} — FROZEN_CRITERIA section 6; settings N_k={NK} "
      f"l_max={LM} tau_tc={TCL} dtmax={DT}")
    p = prod()
    TTp = np.array(p["TT"])
    kw = {}
    if which == "x1":
        # the mutation is not affordable: print the measured stiffness bound and stop
        bg = R.Background(R.load_params())
        rec = R.solve_recombination(bg)
        import qw5_tc_rhs_core as RHS
        cos = RHS.Cosmo(bg, rec)
        e0 = 0.01 / 0.22
        rows = []
        for e in (e0, 1.0, 10.0, 52.0, 60.0):
            om = cos.omega(e)
            Rb = max(3.0 * om["b"] / (4.0 * om["gamma"]), 1e-12)
            tp = max(cos.tauprime(e), 1e-6)
            rows.append((e, tp, Rb, 0.25 / (tp * (1.0 + 1.0 / Rb))))
        P("  mutation: the tight-coupling phase is disabled (full hierarchy from eta_start)")
        P("  measured stiffness bound dt = cfl/(Gamma(1+1/R)), cfl = 0.25:")
        for e, tp, Rb, dtg in rows:
            P(f"    eta = {e:9.4f}  Gamma = {tp:8.3f}  R = {Rb:.3e}  dt_guard = {dtg:.3e} Mpc")
        P(f"  steps to reach eta = 1 at the eta_start bound: {1.0/dtg_start:.3e}"
          % dict(dtg_start=rows[0][3]) if False else
          "  steps to reach eta = 1 at the eta_start bound: %.3e" % (1.0 / rows[0][3]))
        P("  -> the twin is NOT EVALUATED: the mutation is unaffordable at the frozen dt guard")
        P("     (the baryon-photon slip relaxes at Gamma/R with R -> 0 in the deep radiation era).")
        json.dump(dict(twin="X1_no_tc", evaluated=False,
                       dt_guard=[(e, float(tp), float(Rb), float(dg)) for e, tp, Rb, dg in rows]),
                  open(os.path.join(HERE, "X1_no_tc.json"), "w"), indent=1)
        P("")
        P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
        P("footings never pooled; adopts nothing; changes no gate word.")
        with open(os.path.join(HERE, "X1_no_tc.out"), "w") as f:
            f.write("\n".join(OUT) + "\n")
        return
    if which == "x1":
        kw = dict(no_tc=True)
        name, pred = "X1_no_tc", "the switch is required (full hierarchy from eta_start)"
    elif which == "x2":
        kw = dict(slip_sign=-1.0)
        name, pred = "X2_slip_sign", "the slip sign is required (S -> -S)"
    elif which == "x3":
        kw = dict(drag="legacy")
        name, pred = "X3_legacy_drag", "the momentum-conserving drag is required"
    elif which == "x4":
        kw = dict(tc="zeroth")
        name, pred = "X4_zeroth_tc", "the first-order terms are required (zeroth order)"
    else:
        raise SystemExit("which in x1..x4")
    r = T.run_one(NK, LM, TCL, DT, f"twin_{which}", verbose=True, **kw)
    sh = frozen_stat(TTp, np.array(r["TT"])) if r.get("TT") else float("nan")
    bites = bool(np.isfinite(sh) and sh > 0.1)
    P(f"  mutation: {pred}")
    P(f"  max_l |C_l^X - C_l^prod|/(C_l^prod cv) = {sh:.3f} vs 0.1 -> "
      f"{'FAILS as predicted (the twin bites)' if bites else 'DOES NOT BITE'}")
    P(f"  l_peak: prod {p.get('l_peak')} -> twin {r.get('l_peak')}")
    if which == "x4":
        P("  T1 with the zeroth-order engine (the predecessor's 366 % class, re-measured):")
        d2, et2, n2 = single_k(2.0, tc="zeroth")
        d10, et10, n10 = single_k(10.0, tc="zeroth")
        raw, rob = t1_band(d2, d10)
        P(f"    zeroth tc: eta_tc(2)={et2:.2f} steps={n2}; eta_tc(10)={et10:.2f} steps={n10}")
        P(f"    T1(2 vs 10) zeroth: raw {raw:.3e}; robust {rob:.3e}  "
          f"(the predecessor measured 3.657e+02 raw at tau_tc=2)")
        json.dump(dict(raw=raw, robust=rob, eta_tc_2=et2, eta_tc_10=et10),
                  open(os.path.join(HERE, "X4_T1_zeroth.json"), "w"))
    json.dump(dict(twin=name, shift_cv=sh, bites=bites, l_peak=r.get("l_peak"),
                   nstep=r.get("nstep"), wall=r.get("wall")),
              open(os.path.join(HERE, f"{name}.json"), "w"), indent=1)
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, f"{name}.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "x1")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
