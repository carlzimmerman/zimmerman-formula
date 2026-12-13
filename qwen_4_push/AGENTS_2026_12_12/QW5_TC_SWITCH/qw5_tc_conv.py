#!/usr/bin/env python3
"""QW5_TC_SWITCH part 1: the settings-convergence study and the switch instrument (T1, T2).

FROZEN_CRITERIA.md sections 3e and 4:
  (i)   N_k in {60,120,240} at l_max=500, tau_tc=2.0, production dt;
  (ii)  l_max in {350,500,700} at N_k=120, tau_tc=2.0;
  (iii) T1: the frozen-k transfer error at k_f = 0.04929378755478858 /Mpc for
        tau_tc in {2,4,6} against tau_tc=10 (single-k runs, l_max=900): the raw all-l maximum
        and the robust maximum over l in [560,820] where |Delta_l^(10)| >= 10 % of the band
        maximum;
        T2: the frozen C1 statistic at fixed N_k=120, l_max=500, dtmax=0.2 between
        tau_tc=2.0 and tau_tc=6.0.
Writes conv.out and conv.json.

Run:  python3 qw5_tc_conv.py [--fast]      kappa = 1/2 FITTED; no a0 enters; adopts nothing.
"""
import argparse
import json
import math
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qw5_tc_recomb as R
import qw5_tc_rhs_core as RHS
import qw5_tc_solve_core as S
import qw5_tc_scheme as T

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def frozen_stat(cl_a, cl_b):
    a, b = np.asarray(cl_a), np.asarray(cl_b)
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def order_p(d1, d2, d3):
    """per-l convergence order from three grids (N, 2N, 4N): p = log2|d1/d2|."""
    n = min(len(d1), len(d2), len(d3))
    a, b = np.abs(np.asarray(d1[:n])), np.asarray(d2[:n])
    out = {}
    for lo, hi in ((2, 100), (100, 350), (350, 700)):
        m = (np.arange(2, 2 + n) >= lo) & (np.arange(2, 2 + n) <= hi) & (a > 0) & (b > 0)
        if np.sum(m) < 3:
            out[f"{lo}-{hi}"] = float("nan")
            continue
        p = np.log(np.maximum(a[m], 1e-300) / np.maximum(b[m], 1e-300)) / np.log(2.0)
        out[f"{lo}-{hi}"] = float(np.median(p))
    return out


def single_k_project(tcl, dtmax=0.05, L=150, lmax=900):
    """One (two-column) k run at the frozen k_f; returns Delta_l column 0."""
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    pr = R.load_params()
    As = float(np.exp(pr["lnA"]) * 1e-10)
    kc = 0.04929378755478858
    kv = np.array([kc, kc * 1.0001])
    sol = T.SolverTC(bg, rec, L, 20, tcl, dtmax, store="all")
    es = 0.01 / 0.22
    r1 = sol.integrate(kv, es, sol.eta_late, sol.eta_late)
    r = sol.integrate(kv, es, bg.eta0, sol.eta_late, phase2=True, phase1_res=r1)
    clT, clTE, clE, DT, DE = S.project_TT_TE_EE(kv, r["los"], lmax, As, pr["ns"], eta0=bg.eta0)
    return dict(eta_tc=sol.eta_tc, nstep=r["nstep"], DT=DT[:, 0].copy(), clT=clT.copy())


def t1_numbers(d, ref):
    """T1: raw all-l max and the robust band max (|ref| >= 10 % of band max)."""
    band = slice(560, 821)
    a, b = d[band], ref[band]
    good = np.isfinite(a) & np.isfinite(b) & (np.abs(b) > 1e-300)
    raw = float(np.max(np.abs(a[good] / b[good] - 1.0))) if np.any(good) else float("nan")
    thr = 0.10 * np.max(np.abs(b[good])) if np.any(good) else np.inf
    m = good & (np.abs(b) >= thr)
    rob = float(np.max(np.abs(a[m] / b[m] - 1.0))) if np.any(m) else float("nan")
    return dict(raw=raw, robust=rob, n_used=int(np.sum(m)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    res = dict(lane="QW5_TC_SWITCH", part="convergence", note="no a0 enters; both footings identical")
    P("QW5_TC_SWITCH settings-convergence study and switch instrument "
      "(FROZEN_CRITERIA sections 3e, 4)")
    P("scheme: first-order slip + momentum-conserving drag + adaptive dt (cfl = 0.25); "
      "statistic: max_l |C_l^B - C_l^A|/(C_l^A cv), cv = sqrt(2/(2l+1))")
    P("")

    nks = (60, 120, 240)
    lmx = (350, 500, 700)
    runs = {}
    for nk in nks:
        runs[("nk", nk)] = T.run_one(nk, 500, 2.0, 0.2, f"conv_nk{nk}", verbose=False)
    for L in lmx:
        if L == 500:
            runs[("L", L)] = runs[("nk", 120)]
        else:
            runs[("L", L)] = T.run_one(120, L, 2.0, 0.2, f"conv_L{L}", verbose=False)

    P("(i) N_k sweep at l_max = 500, tau_tc = 2.0, dtmax = 0.2 (production physics):")
    for nk in nks:
        r = runs[("nk", nk)]
        P(f"    N_k={nk:3d}: steps={r['nstep']:6d} wall={r['wall']:6.1f}s l_peak={r['l_peak']}")
    c1_120_60 = frozen_stat(runs[("nk", 60)]["TT"], runs[("nk", 120)]["TT"])
    c1_240_120 = frozen_stat(runs[("nk", 120)]["TT"], runs[("nk", 240)]["TT"])
    c1_240_60 = frozen_stat(runs[("nk", 60)]["TT"], runs[("nk", 240)]["TT"])
    P(f"    C1-type: 120 vs 60 = {c1_120_60:.3f}; 240 vs 120 = {c1_240_120:.3f}; "
      f"240 vs 60 = {c1_240_60:.3f} (line 0.1)")
    d1 = np.array(runs[("nk", 60)]["TT"]) - np.array(runs[("nk", 120)]["TT"])
    d2 = np.array(runs[("nk", 120)]["TT"]) - np.array(runs[("nk", 240)]["TT"])
    d3 = np.array(runs[("nk", 60)]["TT"]) - np.array(runs[("nk", 240)]["TT"])
    po = order_p(d1, d2, d3)
    P("    convergence order p (N_k): " + "; ".join(f"l={k} {v:.2f}" for k, v in po.items()))
    res["nk_sweep"] = dict(C1_120_60=c1_120_60, C1_240_120=c1_240_120, C1_240_60=c1_240_60,
                           order=po, runs={str(nk): dict(steps=runs[("nk", nk)]["nstep"],
                                                         wall=runs[("nk", nk)]["wall"],
                                                         l_peak=runs[("nk", nk)]["l_peak"])
                                           for nk in nks})

    P("")
    P("(ii) l_max sweep at N_k = 120, tau_tc = 2.0 (the projection is a truncation, so the")
    P("     differences below the smaller l_max are expected to be exactly zero):")
    for L in lmx:
        r = runs[("L", L)]
        P(f"    l_max={L:4d}: steps={r['nstep']:6d} wall={r['wall']:6.1f}s l_peak={r['l_peak']}")
    s500_350 = frozen_stat(runs[("L", 350)]["TT"], runs[("L", 500)]["TT"])
    s700_500 = frozen_stat(runs[("L", 500)]["TT"], runs[("L", 700)]["TT"])
    P(f"    C1-type: 500 vs 350 = {s500_350:.3e}; 700 vs 500 = {s700_500:.3e} (line 0.1)")
    res["lmax_sweep"] = dict(C1_500_350=s500_350, C1_700_500=s700_500)

    P("")
    P("(iii) T1: the switch instrument at the frozen k_f = 0.04929378755478858 /Mpc")
    P("      (single-k runs; l_max = 900; dtmax = 0.05 with the stiffness guard cfl = 0.25).")
    lines = {}
    for tcl in (2.0, 4.0, 6.0, 10.0, 20.0):
        lines[tcl] = single_k_project(tcl)
        P(f"      tau_tc={tcl:5.1f}: eta_tc={lines[tcl]['eta_tc']:7.2f} "
          f"steps={lines[tcl]['nstep']:7d} Delta(600)={lines[tcl]['DT'][600]:+.6e} "
          f"Delta(700)={lines[tcl]['DT'][700]:+.6e}")
    ref = lines[10.0]["DT"]
    t1 = {}
    for tcl in (2.0, 4.0, 6.0, 20.0):
        n = t1_numbers(lines[tcl]["DT"], ref)
        t1[str(tcl)] = n
        P(f"      T1({tcl} vs 10): raw max |ratio-1| l=560..820 = {n['raw']:.3e}; "
          f"robust (|Delta_10| >= 10 % of band max, {n['n_used']} l) = {n['robust']:.3e}")
    t1j = dict(t1)
    t1j["pass_"] = bool(np.isfinite(t1["2.0"]["robust"]) and np.isfinite(t1["6.0"]["robust"])
                        and t1["2.0"]["robust"] <= 0.05 and t1["6.0"]["robust"] <= 0.05)
    P(f"      T1 -> {'PASS' if t1j['pass_'] else 'FAIL'} (line 5 % on both tau_tc = 2 and 6)")
    res["T1"] = t1j

    P("")
    P("      T2: the switch at fixed settings (N_k = 120, l_max = 500, dtmax = 0.2); the")
    P("      frozen C1 statistic between tau_tc = 2.0 (production) and tau_tc = 6.0:")
    r6 = T.run_one(120, 500, 6.0, 0.2, "conv_tc6", verbose=False)
    t2 = frozen_stat(runs[("nk", 120)]["TT"], r6["TT"])
    P(f"      T2 = {t2:.3f} vs 0.1 -> {'PASS' if t2 <= 0.1 else 'FAIL'}  "
      f"(tau_tc=6 run: steps={r6['nstep']} wall={r6['wall']:.1f}s l_peak={r6['l_peak']})")
    res["T2"] = dict(stat=t2, line=0.1, pass_=bool(t2 <= 0.1))

    res["wall_s"] = time.time() - t0
    P("")
    P(f"total wall {res['wall_s']:.1f}s")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "conv.json"), "w") as f:
        json.dump(res, f, indent=1)
    with open(os.path.join(HERE, "conv.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
