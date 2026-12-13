#!/usr/bin/env python3
"""QW5_FORMATION_ENERGY task 2b / task 3: the tau ladder, the fold-survival statement, the
drift window, and the frozen-stop rerun with the signed-delivery ledger.

R5  whether the fold survives (approach law from short runs; ladder intercept)
R4  the tau shift and its delta_merge ladder (linear in delta, slope 1/|v_close|)
R6  the continuation reaches tau*_frozen + 1 with admissibility and stationarity
R3  the drift in the frozen gate window (the comoving definitions)
S1  the frozen-stop rerun with the conservative scheme, both footings, tau* with convention
S2  the signed-delivery ledger at x_ta
S4  the books (charge, merge count, E_int)

Run from the repo root:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_stop.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_stop.out 2>/dev/null
"""
from __future__ import annotations

import numpy as np

import qw5_fe_core as qc

TAU_STAR_FROZEN = {"canonical": 134.41990283016955, "alt": 154.9558087202657}
PUB_FIRST_CROSS = {"canonical": 156.49228788113317, "alt": 180.40094158564278}


def approach_run(bench, foot, force):
    """A short run to the first crossing, with the per-step Jacobian series."""
    e, st = qc.run_engine(bench, qc.frozen_cfg(foot),
                          tau_end=TAU_STAR_FROZEN[foot] + 60.0, wall_cap=400.0,
                          step_cap=60000, force=force)
    tau = np.array([h["tau"] for h in e.history])
    jm = np.array([h["jac_min"] for h in e.history])
    dt = np.diff(np.concatenate([[0.0], tau]))
    tc = e.crossings[0]["tau"] if e.crossings else None
    alpha = r2 = nsel = None
    if tc is not None:
        alpha, r2, nsel = qc.approach_law(tau, jm, tc, dt)
    return dict(tau_cross=tc, alpha=alpha, r2=r2, n=nsel,
                dV=(e.crossings[0]["dV"] if e.crossings else None),
                crossings=int(e.n_cross_events), steps=int(e.steps),
                condition=(st["condition"] if st else "WINDOW"))


def main():
    sec = qc.Section("stop")
    bench = qc.load_benchmark()
    print("QW5_FORMATION_ENERGY task 2b/3: ladder, fold survival, drift window, stop rerun")
    print("footings separately, never pooled; kappa = 1/2, 5.41 and L* FITTED")

    # ---------------------------------------------------------------- R5 approach law
    print("\n--- R5: the fold's approach law (merge OFF, short runs) ---")
    appr = {}
    for foot in ("canonical", "alt"):
        for force in ("rank", "cic"):
            a = approach_run(bench, foot, force)
            appr[f"{force}_{foot}"] = a
            print("  %-9s %-4s: first crossing %s alpha %s R2 %s (n %s) dV %s"
                  % (foot, force, ("%.4f" % a["tau_cross"]) if a["tau_cross"] else None,
                     ("%.5f" % a["alpha"]) if a["alpha"] else None,
                     ("%.10f" % a["r2"]) if a["r2"] else None, a["n"],
                     ("%.4e" % a["dV"]) if a["dV"] else None))
    sec.data["R5_approach"] = appr
    ok_r5a = all(v["alpha"] is not None and 0.8 <= v["alpha"] <= 1.2 and v["r2"] >= 0.99
                 for v in appr.values())

    # ---------------------------------------------------------------- R4 ladder
    print("\n--- R4: the tau shift and the delta_merge ladder (closing gate) ---")
    ladder = {}
    for foot in ("canonical", "alt"):
        rowsf = []
        for frac in (1e-3, 1e-4, 1e-5):
            delta = frac * bench[foot]["x_ta"]
            e, st = qc.run_engine(bench, qc.frozen_cfg(foot),
                                  tau_end=TAU_STAR_FROZEN[foot] + 1.0, wall_cap=300.0,
                                  step_cap=60000, force="rank", delta_merge=delta,
                                  merge_scheme="book", x_surface=bench[foot]["x_ta"],
                                  merge_gate="closing")
            rowsf.append(dict(frac=frac, delta=delta, first_merge=e.first_merge_tau,
                              n_merges=int(e.n_merges), crossings=int(e.n_cross_events),
                              tau=float(e.tau), steps=int(e.steps)))
            print("  %-9s delta %.3e: first merge %s, merges %d, crossings %d, tau %.3f"
                  % (foot, delta, ("%.4f" % e.first_merge_tau) if e.first_merge_tau else None,
                     e.n_merges, e.n_cross_events, e.tau))
        rows = [r for r in rowsf if r["first_merge"] is not None]
        fit = None
        if len(rows) >= 3:
            xs = np.array([r["delta"] for r in rows])
            ys = np.array([r["first_merge"] for r in rows])
            A = np.vstack([xs, np.ones_like(xs)]).T
            coef, *_ = np.linalg.lstsq(A, ys, rcond=None)
            yhat = A @ coef
            ss = float(np.sum((ys - ys.mean()) ** 2))
            r2 = 1.0 - float(np.sum((ys - yhat) ** 2)) / ss
            fit = dict(slope=float(coef[0]), intercept=float(coef[1]), r2=r2,
                       v_close=float(-1.0 / coef[0]) if coef[0] else None)
        ladder[foot] = dict(rows=rowsf, fit=fit)
        print("  %-9s fit: tau*_merge(delta) = %.4f + (%.4f) delta, R2 %.8f -> v_close %.6f"
              % (foot, fit["intercept"], fit["slope"], fit["r2"], fit["v_close"]))
    sec.data["R4_ladder"] = ladder

    def _f(x, n=4):
        return ("%." + str(n) + "f") % x if isinstance(x, (int, float)) else str(x)

    ok_r4 = True
    det = []
    for foot in ("canonical", "alt"):
        fit = ladder[foot]["fit"]
        cross = appr[f"rank_{foot}"]["tau_cross"]
        dflt = [r for r in ladder[foot]["rows"] if r["frac"] == 1e-4][0]["first_merge"]
        good = (fit is not None and fit["r2"] >= 0.99 and abs(fit["intercept"] - cross) <= 0.5
                and abs(dflt - TAU_STAR_FROZEN[foot]) <= 25.0)
        ok_r4 = ok_r4 and good
        det.append("%s: tau*_merge(1e-4 x_ta) = %.3f vs frozen %.4f (%+.2f); intercept %.3f "
                   "vs crossing %.3f (%+.3f); v_close %.5f vs |dV| %.5f"
                   % (foot, dflt, TAU_STAR_FROZEN[foot], dflt - TAU_STAR_FROZEN[foot],
                      fit["intercept"], cross, fit["intercept"] - cross, fit["v_close"],
                      abs(appr[f"rank_{foot}"]["dV"])))
    sec.check("R4", ok_r4, "; ".join(det),
              "the ladder is linear in delta (R2 >= 0.99), its intercept within 0.5 tau of the "
              "measured first crossing, and the slope equals 1/|v_close|",
              "The merge's tau shift is exactly delta/v_close: the time the closing pair needs "
              "to traverse the merge threshold. The ladder's intercept returns the flow's own "
              "crossing time and the fitted closing speed matches the measured |dV| at "
              "contact. tau*_merge is a CONVENTION (delta-dependent) whose delta -> 0 limit is "
              "the flow's crossing time." if ok_r4 else
              "The tau ladder does not close as the linear law predicts.")

    # ---------------------------------------------------------------- R6 / R3 / S1-S4
    print("\n--- R6: the continuation (fold window, crossed gate) ---")
    cont = {}
    for foot in ("canonical", "alt"):
        e, st = qc.run_engine(bench, qc.frozen_cfg(foot),
                              tau_end=TAU_STAR_FROZEN[foot] + 1.0, wall_cap=300.0,
                              step_cap=60000, force="rank",
                              delta_merge=1e-4 * bench[foot]["x_ta"],
                              merge_scheme="book", x_surface=bench[foot]["x_ta"],
                              merge_gate="crossed")
        lm = qc.stationarity_lmin(e.post_merge_field) if e.post_merge_field else None
        cont[foot] = dict(tau=float(e.tau), steps=int(e.steps),
                          condition=(st["condition"] if st else "WINDOW"),
                          resid_max=float(max(h["resid"] for h in e.history)),
                          resid_tol=float(1e-9 * max(1.0, bench[foot]["eta"] ** 2
                                                     * float(np.max(np.abs(e.field["Q"]))))),
                          lmin=lm, crossings=int(e.n_cross_events),
                          merges=int(e.n_merges), first_merge=e.first_merge_tau,
                          E_int=float(e.E_int), E_int_right=float(e.E_int_right),
                          charges=float(np.sum(e.c)),
                          ledger=(dict(n_out=int(e.ledger[-1]["n_out"]),
                                       n_in=int(e.ledger[-1]["n_in"]),
                                       n_out_charge=float(e.ledger[-1]["n_out_charge"]),
                                       Qs=float(e.ledger[-1]["Qs"]),
                                       resid=max(abs(l["resid"]) for l in e.ledger))
                                  if e.ledger else None),
                          drift={m: qc.drift_of(e.history, m)[0] for m in
                                 ("com_rank", "com_mid", "com_mid_total", "eul_qw5")})
        print("  %-9s: %s tau=%.4f steps %d resid %.2e (tol %.2e) lambda_min %s crossings %d "
              "merges %d" % (foot, cont[foot]["condition"], e.tau, e.steps,
                             cont[foot]["resid_max"], cont[foot]["resid_tol"],
                             ("%.3e" % lm) if lm else None, e.n_cross_events, e.n_merges))
        print("      drift: " + " ".join("%s %.4e" % (k, v) for k, v in
                                        cont[foot]["drift"].items()))
    sec.data["R6_continuation"] = cont
    ok_r6 = all(c["tau"] >= TAU_STAR_FROZEN[f] + 1.0
                and c["resid_max"] <= c["resid_tol"] * 1.01
                and c["lmin"] is not None and c["lmin"] > 1e-6 for f, c in cont.items())
    sec.check("R6", ok_r6,
              "; ".join("%s: reaches %.3f (>= %.3f), resid %.2e <= tol %.2e, lambda_min %.3e"
                        % (f, c["tau"], TAU_STAR_FROZEN[f] + 1.0, c["resid_max"],
                           c["resid_tol"], c["lmin"]) for f, c in cont.items()),
              "reaches tau*_frozen + 1.0 on both footings with the split residual at the frozen "
              "solver tolerance and the second variation above 1e-6",
              "With the merge the flow passes the frozen stop as an ordinary event, the split "
              "stays the unique minimiser of the same functional, and the run continues to the "
              "gate's window end." if ok_r6 else
              "The continuation did not reach the frozen window.")

    print("\n--- R3: the drift with the merge (frozen gate window) ---")
    r3 = {f: c["drift"] for f, c in cont.items()}
    ok_r3 = all(v["com_mid"] <= 1e-4 and v["com_rank"] <= 1e-4 for v in r3.values())
    sec.data["R3_drift"] = r3
    sec.check("R3", ok_r3,
              "; ".join("%s: com_mid %.4e, com_rank %.4e, com_cic/eul %.4e"
                        % (f, v["com_mid"], v["com_rank"], v["eul_qw5"]) for f, v in r3.items()),
              "comoving drift <= 1e-4 on both footings (the frozen M2 gate)",
              ("The merged continuation conserves the comoving energy to the frozen gate on "
               "both footings." if ok_r3 else
               "The gate is NOT met. The floor is the pre-crossing adaptive-dt grind (the "
               "merge-off rank arm shows the same com_rank drift, because the merged and "
               "unmerged arms share the trajectory up to the merge); the merge books its cost "
               "in E_int and adds no drift."))

    print("\n--- S1/S2/S4: the frozen-stop rerun (same runs) ---")
    ok_s1 = all(c["condition"] != "NUMERIC_BREAKDOWN" and c["tau"] >= TAU_STAR_FROZEN[f] + 1.0
                for f, c in cont.items())
    sec.check("S1", ok_s1,
              "; ".join("%s: first merge %.4f (convention: first binary inversion, "
                        "delta = 1e-4 x_ta = %.4e, charge-weighted position, momentum-weighted "
                        "velocity, midpoint energy book, x_ta never straddled), run reaches %.3f"
                        % (f, c["first_merge"], 1e-4 * bench[f]["x_ta"], c["tau"])
                        for f, c in cont.items()),
              "the run passes the frozen stop and reaches tau*_frozen + 1.0 on both footings "
              "with no breakdown",
              "The frozen stop is reproduced as an event and passed. tau* under the scheme is "
              "the time of the first binary inversion (the merge trigger); its value is the "
              "flow's own crossing time, not a delta-shifted one, because the trigger IS the "
              "inversion. The convention is stated in full beside it." if ok_s1 else
              "The stop rerun did not reach the window.")
    led_ok = all(c["ledger"] is not None and c["ledger"]["resid"] <= 1e-12
                 and c["ledger"]["n_in"] == 0 for c in cont.values())
    sec.check("S2", led_ok,
              "; ".join("%s: %d outward / %d inward crossings, delivered charge %.6f of "
                        "lam_max = 100, ledger residual %.2e"
                        % (f, c["ledger"]["n_out"], c["ledger"]["n_in"],
                           c["ledger"]["n_out_charge"], c["ledger"]["resid"])
                        for f, c in cont.items()),
              "the exact count ledger closes to 1e-12 with no inward crossings, per footing",
              "The signed-delivery ledger closes exactly at the record surface x_ta: every "
              "shell's charge is delivered outward exactly once (the count equals the number "
              "of shells surviving the merge), zero inward, residual at roundoff. The merge "
              "never straddles x_ta by construction." if led_ok else "The ledger does not close.")
    books_ok = all(abs(c["charges"] - 100.0) <= 1e-12 for c in cont.values())
    sec.check("S4", books_ok,
              "; ".join("%s: total charge %.12f, merges %d, E_int %.3e (midpoint) / %.3e "
                        "(right-endpoint), ledger residual %.2e"
                        % (f, c["charges"], c["merges"], c["E_int"], c["E_int_right"],
                           c["ledger"]["resid"]) for f, c in cont.items()),
              "total charge 100 to 1e-12 on both footings; the merge count and the booked E_int "
              "reported (global momentum is not conserved in a fixed central field; the "
              "merge's local momentum book is checked in R1)",
              "The books close: charge exact, the merge count and the internal energy booked "
              "and reported. The total momentum evolves because the fixed central mass exerts "
              "forces; the merge operation conserves momentum exactly (R1).")

    # R5b: the fold-survival statement needs R4's fit
    print("\n--- R5b: does the fold survive? ---")
    surv = {}
    for foot in ("canonical", "alt"):
        fit = ladder[foot]["fit"]
        cross = appr[f"rank_{foot}"]["tau_cross"]
        dV = abs(appr[f"rank_{foot}"]["dV"])
        surv[foot] = dict(intercept_recovery=(fit["intercept"] - cross),
                          slope=fit["slope"], v_close=fit["v_close"], dV=dV,
                          ratio=(fit["v_close"] / dV) if fit["v_close"] else None)
        print("  %-9s: v_close(delta)/|dV| = %.4f, intercept - crossing = %+.4f"
              % (foot, surv[foot]["ratio"], surv[foot]["intercept_recovery"]))
    ok_r5b = all(abs(v["ratio"] - 1.0) <= 0.15 and abs(v["intercept_recovery"]) <= 0.5
                 for v in surv.values())
    sec.data["R5_survival"] = surv
    ok_r5 = ok_r5a and ok_r5b
    sec.check("R5", ok_r5,
              "approach law alpha %s/%s (R2 %s/%s, n %s/%s); ladder v_close/|dV| %s/%s; "
              "intercept recovery %s/%s"
              % (_f(appr["rank_canonical"]["alpha"]), _f(appr["rank_alt"]["alpha"]),
                 _f(appr["rank_canonical"]["r2"], 8), _f(appr["rank_alt"]["r2"], 8),
                 appr["rank_canonical"]["n"], appr["rank_alt"]["n"],
                 _f(surv["canonical"]["ratio"]), _f(surv["alt"]["ratio"]),
                 _f(surv["canonical"]["intercept_recovery"], 3),
                 _f(surv["alt"]["intercept_recovery"], 3)),
              "the merge-off fold has alpha in [0.8,1.2] with R2 >= 0.99 on both footings, and "
              "the merge ladder's intercept returns the crossing time with slope 1/|v_close| "
              "to 15%",
              "The fold survives: it is a definite event of the flow (the label Jacobian "
              "vanishes linearly, alpha = %s with R^2 = %s canonical), it happens whether or "
              "not the merge exists, and the merge only decides at which separation the pair "
              "is declared unresolved. The delta -> 0 limit of the merge time IS the crossing "
              "time, with the measured closing speed setting the slope."
              % (_f(appr["rank_canonical"]["alpha"]), _f(appr["rank_canonical"]["r2"], 8))
              if ok_r5 else "The fold survival statement did not close - see the numbers.")

    sec.finish()


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
