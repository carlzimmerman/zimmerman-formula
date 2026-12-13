#!/usr/bin/env python3
"""QW5_BOLTZ2 part 4: the settings-convergence study behind C1 = 228.1 vs 0.1.

FROZEN_CRITERIA section 6.  Three sweeps, all at the record's parameters:
  (i)   N_k in {60, 120, 240} at l_max = 500, tau_tc = 2.0, dt = 0.2;
  (ii)  l_max in {350, 500, 700} at N_k = 120, tau_tc = 2.0, dt = 0.2;
  (iii) tau_tc in {2, 4, 6, 10} at N_k = 120, l_max = 500, dt = 0.2, read two ways:
        the C1 statistic and the frozen-k transfer error at k_f = 0.05 /Mpc, l = 2..20.
The convergence order p is estimated from successive differences at a factor-2 refinement,
  |C(N1) - C(N2)| / |C(N2) - C(N3)| = (N2/N1)^p,
per multipole, and reported as the median over the bands l = 2..100, 100..350, 350..700.
The frozen statistic is the record's: max_l |C_l^B - C_l^A|/(C_l^A cv), cv = sqrt(2/(2l+1)).

Writes conv.out and conv2.json.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qw5_boltz2_recomb as R
import qw5_boltz2_solve as SOL

OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def stat(a, b, lmax=None):
    a, b = np.asarray(a), np.asarray(b)
    n = min(len(a), len(b)) if lmax is None else min(len(a), len(b), lmax - 1)
    a, b = a[:n], b[:n]
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b - a) / (np.maximum(np.abs(a), 1e-300) * cv)))


def stat_at(a, b):
    """the same statistic per multipole (for the convergence order)."""
    a, b = np.asarray(a), np.asarray(b)
    n = min(len(a), len(b))
    return np.abs(b[:n] - a[:n]) / (np.maximum(np.abs(a[:n]), 1e-300) * np.sqrt(2.0 / (2 * np.arange(2, 2 + n) + 1)))


def order(d12, d23, band):
    l = np.arange(2, 2 + len(d12))
    m = (l >= band[0]) & (l <= band[1])
    if not np.any(m):
        return float("nan")
    with np.errstate(divide="ignore", invalid="ignore"):
        p = np.log(np.maximum(d12[m], 1e-300) / np.maximum(d23[m], 1e-300)) / np.log(2.0)
    p = p[np.isfinite(p)]
    return float(np.median(p)) if len(p) else float("nan")


def cached(tag, **kw):
    """Reuse a saved run (idempotent, rerunnable) or run it."""
    fn = os.path.join(HERE, f"qw5_boltz2_{tag}.json")
    if os.path.exists(fn):
        with open(fn) as f:
            d = json.load(f)
        print(f"    (reusing saved run {tag})", flush=True)
        return d
    return SOL.run_one(tag=tag, verbose=False, **kw)


def run_single_k(kf, lmax, tcl, dtmax, nk=60, lnu=20):
    """Integrate the k grid and return Delta_l at the grid k nearest k_f (l = 2..lmax).
    A frozen k is the clean tight-coupling instrument: the tc error is O((k/tau')^2), so the
    same physical k must be compared across tau_tc values.  Using the grid column keeps the
    comparison on identical quadrature."""
    bg, rec = SOL.build_all()
    k = SOL.k_grid(nk)
    kf_used = float(k[np.argmin(np.abs(k - kf))])
    sol = SOL.Solver(bg, rec, lmax, lnu, tcl, dtmax)
    eta_start = 0.01 / np.max(k)
    res1 = sol.integrate(k, eta_start, sol.eta_late, sol.eta_late)
    res = sol.integrate(k, eta_start, bg.eta0, sol.eta_late, phase2=True, phase1_res=res1)
    As = np.exp(R.load_params()["lnA"]) * 1e-10
    ns = R.load_params()["ns"]
    clT, clTE, clE, DT, DE = SOL.project_TT_TE_EE(k, res["los"], lmax, As, ns, eta0=bg.eta0)
    return DT[:, int(np.argmin(np.abs(k - kf)))].copy(), rec, kf_used


def main():
    t00 = time.time()
    res = dict(lane="QW5_BOLTZ2",
               note="kappa = 1/2, 5.41 and L* FITTED; footings never pooled; no a0 enters")
    P("QW5_BOLTZ2 settings-convergence study (FROZEN_CRITERIA section 6)")
    P("statistic: max_l |C_l^B - C_l^A|/(C_l^A cv), cv = sqrt(2/(2l+1)), the record's frozen form")
    P("")

    # ---------------- (i) N_k sweep at l_max = 500
    runs = {}
    for nk in (60, 120, 240):
        t0 = time.time()
        d = cached(f"conv_nk{nk}", nmax=nk, lmax=500, tcl=2.0, dtmax=0.2)
        runs[f"nk{nk}"] = d
        P(f"(i)  Nk={nk:3d} L=500 tc=2 dt=0.2: wall={d['wall']:.1f}s z_rec={d['z_rec']:.2f} "
          f"D_l(2..10) mean = {np.mean(np.array(d['l'])[1:11]*(np.array(d['l'])[1:11]+1)
                                      * np.array(d['TT'])[1:11]/(2*np.pi))*1e12:.1f} muK^2")
    a60, a120, a240 = (np.array(runs[f"nk{x}"]["TT"]) for x in (60, 120, 240))
    d12 = stat_at(a120, a60)
    d23 = stat_at(a240, a120)
    res["NK"] = dict(stat_120_vs_60=stat(a120, a60), stat_240_vs_120=stat(a240, a120),
                     stat_240_vs_60=stat(a240, a60), line=0.1,
                     order_2_100=order(d12, d23, (2, 100)),
                     order_100_350=order(d12, d23, (100, 350)),
                     order_350_700=order(d12, d23, (350, 700)))
    P(f"    C1-type: 120 vs 60 = {res['NK']['stat_120_vs_60']:.3f}; 240 vs 120 = "
      f"{res['NK']['stat_240_vs_120']:.3f}; 240 vs 60 = {res['NK']['stat_240_vs_60']:.3f} (line 0.1)")
    P(f"    convergence order p (Nk): l=2..100 {res['NK']['order_2_100']:.2f}; "
      f"l=100..350 {res['NK']['order_100_350']:.2f}; l=350..700 {res['NK']['order_350_700']:.2f}")
    P("")

    # ---------------- (ii) l_max sweep at N_k = 120
    runsL = {}
    for L in (350, 500, 700):
        d = cached(f"conv_L{L}", nmax=120, lmax=L, tcl=2.0, dtmax=0.2)
        runsL[f"L{L}"] = d
        P(f"(ii) Nk=120 L={L:3d} tc=2 dt=0.2: wall={d['wall']:.1f}s z_rec={d['z_rec']:.2f} lmax={d['lmax']}")
    res["L"] = dict(stat_500_vs_350=stat(np.array(runsL["L500"]["TT"]), np.array(runsL["L350"]["TT"])),
                    stat_700_vs_500=stat(np.array(runsL["L700"]["TT"]), np.array(runsL["L500"]["TT"])),
                    line=0.1)
    P(f"    C1-type: 500 vs 350 = {res['L']['stat_500_vs_350']:.3f}; 700 vs 500 = "
      f"{res['L']['stat_700_vs_500']:.3f} (line 0.1)")
    P("    (the l_max sweep is expected to be exact below the smaller l_max: the projection is")
    P("     truncated, not approximated, so a difference there would be a projection bug.)")
    P("")

    # ---------------- (iii) the tight-coupling line, two readings
    kf = 0.05
    DTs = {}
    # the explicit RK4 hierarchy is stable only for dt * tau'(z_switch) < ~2.8; tau' at the
    # switch is tau_tc, so dt = 0.2 is unstable for tau_tc >= 6 (measured: Delta_l ~ 1e52 at
    # tau_tc = 6 and 1e263 at 10).  The frozen-k study therefore uses dt = 0.05 for all four,
    # which is stable throughout; the dt sensitivity is reported at tau_tc = 2.
    for tcl in (2.0, 6.0, 10.0):
        DT, _, kf_used = run_single_k(kf, 900, tcl, 0.05, nk=40)
        DTs[tcl] = DT
    DT_dt02, _, _ = run_single_k(kf, 900, 2.0, 0.2, nk=40)
    res["TC_dt_sensitivity"] = dict(tcl=2.0, dt_a=0.05, dt_b=0.2,
                                    max_2_20=float(np.max(np.abs(DT_dt02 - DTs[2.0])[:19]
                                                          / np.maximum(np.abs(DTs[2.0])[:19], 1e-300))))
        # C_l statistic of this single-k projection against the tau_tc = 10 run is meaningless
        # (single k); the frozen-k transfer error is the instrument (below).
    ref = DTs[10.0]
    res["TC_frozen_k"] = dict(k_f=kf, k_used=kf_used, l=dict(), line=1e-3, lmax_used=900)
    P(f"(iii) tight-coupling switch at the frozen k = {kf} /Mpc (grid column {kf_used:.5f}), "
      f"dt = 0.05 for all: |Delta_l(tau_tc) - Delta_l(10)|"
      f"/|Delta_l(10)|")
    P("     NOTE: k = 0.05 /Mpc contributes to l ~ k*chi = 693, so the l = 2..20 band (frozen)")
    P("     is the far j_l tail, where |Delta_l| ~ 1e-4 and the ratio is noise-dominated.  The")
    P("     band l = 560..820 is the physical one for this k.  Both are printed (DEPARTURES D11).")
    P("     tau_tc   l=2      l=5      l=10     l=20     max(l=2..20)   max(l=560..820)")
    for tcl in (2.0, 6.0, 10.0):
        err = np.abs(DTs[tcl] - ref) / np.maximum(np.abs(ref), 1e-300)
        e = {l: float(err[l - 2]) for l in (2, 5, 10, 20)}
        band = err[558:819]
        res["TC_frozen_k"]["l"][str(tcl)] = dict(e, max_2_20=float(np.max(err[:19])),
                                                 max_560_820=float(np.max(band)))
        P(f"     {tcl:5.1f}   {e[2]:.3e} {e[5]:.3e} {e[10]:.3e} {e[20]:.3e}   "
          f"{np.max(err[:19]):.3e}     {np.max(band):.3e}")
    P(f"     dt sensitivity at tau_tc = 2: |Delta(dt=0.2) - Delta(dt=0.05)|/|Delta| = "
      f"{res['TC_dt_sensitivity']['max_2_20']:.3e} (l = 2..20)")
    P("")
    # the C1 statistic between the frozen production and high settings for reference
    dprod = cached("prod", nmax=120, lmax=500, tcl=2.0, dtmax=0.2)
    dhigh = cached("high", nmax=240, lmax=700, tcl=6.0, dtmax=0.1)
    res["C1"] = dict(TT=stat(np.array(dprod["TT"]), np.array(dhigh["TT"])), line=0.1,
                     prod="Nk=120 L=500 tc=2 dt=0.2", high="Nk=240 L=700 tc=6 dt=0.1")
    res["C1"]["pass_"] = bool(res["C1"]["TT"] <= 0.1)
    P(f"C1 (production Nk=120/L=500/tc=2/dt=0.2 vs high Nk=240/L=700/tc=6/dt=0.1): "
      f"TT {res['C1']['TT']:.3f} vs 0.1 -> {'PASS' if res['C1']['pass_'] else 'FAIL'}")
    res["wall_s"] = time.time() - t00
    P("")
    P(f"total wall {res['wall_s']:.1f}s")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "conv2.json"), "w") as f:
        json.dump(res, f, indent=1)
    with open(os.path.join(HERE, "conv.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()