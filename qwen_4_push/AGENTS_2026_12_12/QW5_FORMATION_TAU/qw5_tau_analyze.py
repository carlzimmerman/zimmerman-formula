#!/usr/bin/env python3
"""QW5_FORMATION_TAU analysis: fits, convergence law, uncertainty, verdict.

Reads the ladder captures in _scratch/runs/ (produced by qw5_tau_ladder.py), applies the
frozen laws L1-L4 and the frozen acceptance/agreement rules of FROZEN_CRITERIA.md section
4, the gates G0-G4 of section 5, the D5 fixed-time derivative diagnostic, and writes
QW5_FORMATION_TAU_results.json. Prints qw5_tau_analyze.out.

Run from this folder:
  python3 -B qw5_tau_analyze.py | tee qw5_tau_analyze.out
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import qw5_tau_core as tc

HERE = Path(__file__).resolve().parent
RUNS = HERE / "_scratch/runs"
RESULTS = HERE / "QW5_FORMATION_TAU_results.json"

# G0 reproduction target: QW5_FORMATION_CONT REPORT section 1(g) / qw5_crossing.out
PUBLISHED_NODE = {120: 119.4841, 240: 134.4199, 480: 154.5380, 960: 174.3835, 1920: 189.4243}
PREDECESSOR_CELL = {240: 162.6242, 960: 190.6011}   # its inconsistent relabeling (D2)
TAU_Q = (40.0, 80.0, 120.0, 160.0)                  # D5 fixed times

# The one-point consistency check of FROZEN_CRITERIA section 4 is NOT a fit point and, when
# it stops at STEPCAP, is not a ladder run either: it is reported separately (G2).
EXTRA_RUNS = {tc.run_key("edge", 7680, "canonical", 481)}
PRED_JSON = HERE.parent / "QW5_FORMATION_CONT/QW5_FORMATION_CONT_results.json"


def load_all():
    runs = {}
    for p in sorted(RUNS.glob("*.json")):
        smy = json.loads(p.read_text())
        key = tc.run_key(smy["conv"], smy["N"], smy["foot"], smy["n_x"])
        with np.load(RUNS / f"{key}.npz") as z:
            A = {k: z[k] for k in z.files}
        runs[key] = (smy, A)
    return runs


def r2(y, pred):
    y = np.asarray(y, float)
    pred = np.asarray(pred, float)
    ss = float(np.sum((y - pred) ** 2))
    tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss / tot if tot > 0 else float("nan")


def fit_L1(D, tau):
    """tau = T + A D^p, p scanned on a fixed grid with (T, A) solved linearly per p."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    best = None
    for p in np.linspace(-3.0, 3.0, 1201):
        X = np.vstack([np.ones_like(D), D ** p]).T
        coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
        pred = X @ coef
        ss = float(np.sum((tau - pred) ** 2))
        if best is None or ss < best[0]:
            best = (ss, p, coef[0], coef[1], pred)
    ss, p, T, A, pred = best
    return dict(law="L1", T=float(T), A=float(A), p=float(p), r2=r2(tau, pred),
                ss=ss, pred=pred)


def fit_lin(D, tau):
    """L2: tau = T + A D."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    X = np.vstack([np.ones_like(D), D]).T
    coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
    pred = X @ coef
    return dict(law="L2", T=float(coef[0]), A=float(coef[1]), p=1.0, r2=r2(tau, pred),
                pred=pred)


def fit_log(D, tau):
    """L4: tau = T + A D ln(1/D)."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    X = np.vstack([np.ones_like(D), D * np.log(1.0 / D)]).T
    coef, *_ = np.linalg.lstsq(X, tau, rcond=None)
    pred = X @ coef
    return dict(law="L4", T=float(coef[0]), A=float(coef[1]), p=None, r2=r2(tau, pred),
                pred=pred)


def fit_div(D, tau):
    """L3: tau = A D^(-q); q > 0 is a divergence (no finite limit)."""
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    X = np.vstack([np.ones_like(D), np.log(D)]).T
    coef, *_ = np.linalg.lstsq(X, np.log(tau), rcond=None)
    pred = np.exp(X @ coef)
    r2_log = r2(np.log(tau), X @ coef)
    return dict(law="L3", A=float(np.exp(coef[0])), q=float(-coef[1]), r2=r2(tau, pred),
                r2_log=float(r2_log), pred=pred)


def leave_one_out(D, tau):
    D = np.asarray(D, float)
    tau = np.asarray(tau, float)
    Ts = []
    for i in range(len(D)):
        m = np.ones(len(D), bool)
        m[i] = False
        Ts.append(fit_L1(D[m], tau[m])["T"])
    return Ts


def accept(L1, L2, loo):
    """The frozen acceptance rule (FROZEN_CRITERIA.md section 4)."""
    T = L1["T"]
    spread = (max(loo) - min(loo)) / abs(T) if T else np.inf
    a = L1["p"] > 0.0
    b = L1["r2"] >= 0.99
    c = spread <= 0.10
    d = abs(L2["T"] - T) <= 0.25 * abs(T)
    return dict(p_positive=bool(a), r2_ge_099=bool(b), loo_le_10pct=bool(c),
                L2_within_25pct=bool(d), loo_spread=float(spread), accepted=bool(a and b and c and d))


def sequence(runs, foot, conv, n_list=None):
    D, tau, Ns = [], [], []
    for N in (n_list or tc.LADDER):
        key = tc.run_key(conv, N, foot, 481)
        if key not in runs:
            continue
        smy, _ = runs[key]
        if smy["condition"] == "SHELL_CROSSING" and smy["tau_zero"] is not None:
            D.append(100.0 / N)
            tau.append(smy["tau_zero"])
            Ns.append(N)
    return np.array(Ns), np.array(D), np.array(tau)


def main():
    before = tc.anchor_pair()
    runs = load_all()
    sec = tc.qc.Section("analyze")
    print("QW5_FORMATION_TAU analysis: the continuum fold time and its convergence law")
    print("frozen criteria 8595b59060; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    print(f"runs found: {len(runs)}")

    # ---------------------------------------------------------------- ladder tables
    print("\n### D3 ladder: tau_fold (interpolated first downward zero of min_lambda J)")
    print(f"{'foot':10s} {'family':6s} " + " ".join(f"N={n:<7d}" for n in tc.LADDER) + "   increments per doubling")
    ladder = {}
    for foot in tc.FOOTINGS:
        for conv in tc.FAMILIES:
            Ns, D, tau = sequence(runs, foot, conv)
            ladder[(foot, conv)] = dict(N=[int(v) for v in Ns], D=[float(v) for v in D],
                                        tau=[float(v) for v in tau])
            inc = [tau[i + 1] - tau[i] for i in range(len(tau) - 1)]
            print(f"{foot:10s} {conv:6s} " + " ".join(f"{v:9.4f}" for v in tau)
                  + "   " + " ".join(f"{v:+7.2f}" for v in inc))

    # ---------------------------------------------------------------- G0 reproduction
    print("\n### G0 instrument reproduction (node family, canonical, vs QW5_FORMATION_CONT)")
    devs = {}
    for N, pub in PUBLISHED_NODE.items():
        key = tc.run_key("node", N, "canonical", 481)
        obs = runs[key][0]["tau_stop"]
        devs[N] = abs(obs - pub) / pub
        print(f"  N={N:5d}: observed {obs:.6f}  published {pub:.4f}  rel dev {devs[N]:.2e}")
    g0 = all(v <= 1e-6 for v in devs.values())
    # supplementary (not the gate): full-precision agreement with the predecessor's own
    # stored ladder, which the 4-dp published table cannot resolve at 1e-6.
    g0_full = {}
    try:
        pred = json.loads(PRED_JSON.read_text())["sections"]["crossing"]["data"]["ladder"]["points"]
        for N in PUBLISHED_NODE:
            t_ref = float(pred[str(N)]["tau"])
            obs = runs[tc.run_key("node", N, "canonical", 481)][0]["tau_stop"]
            g0_full[N] = dict(ref=t_ref, obs=float(obs), rel=abs(obs - t_ref) / t_ref)
        print("  full precision vs the predecessor's stored ladder: "
              + ", ".join(f"N={N}:{v['rel']:.1e}" for N, v in g0_full.items()))
    except Exception as e:                                    # never fatal, never silent
        print(f"  full-precision cross-check NOT EVALUATED ({type(e).__name__}: {e})")
    sec.check("G0", g0, f"max rel dev {max(devs.values()):.2e} over the five node/canonical points "
              f"(full-precision cross-check: "
              + (f"max {max(v['rel'] for v in g0_full.values()):.1e})" if g0_full
                 else "NOT EVALUATED)"),
              "<= 1e-6 on all five", "The lane's engine is the frozen engine: it reproduces "
              "QW5_FORMATION_CONT's ladder exactly (only the label array is re-implemented)."
              if g0 else "Reproduction failed: the instrument differs from the predecessor's.")

    # ---------------------------------------------------------------- G1/G2 run integrity
    print("\n### G1/G2 run integrity: every fit run stops at SHELL_CROSSING with a straddling bracket")
    bad, excluded = [], []
    fit_runs = [k for k in sorted(runs) if k not in EXTRA_RUNS]
    for key in fit_runs:
        smy, A = runs[key]
        ok = (smy["condition"] == "SHELL_CROSSING" and smy["tau_zero"] is not None
              and smy["J_prev"] is not None and smy["J_prev"] > 0.0 and smy["J_end"] <= 0.0)
        if smy["condition"] != "SHELL_CROSSING":
            excluded.append((key, smy["condition"], smy["tau_stop"]))
        if not ok:
            bad.append((key, smy["condition"], smy["tau_zero"], smy["J_prev"], smy["J_end"]))
    print(f"  fit runs {len(fit_runs)} ({len(runs)} in store), violations {len(bad)}"
          + ("; " + json.dumps(bad) if bad else "; all stop at the fold, J crosses 0 downward"))
    print(f"  G2 exclusions from the fit set: {len(excluded)}"
          + ("; " + json.dumps(excluded) if excluded else " (none)"))
    g1 = not bad
    g2 = not excluded
    for key in sorted(EXTRA_RUNS):
        if key in runs:
            smy, A = runs[key]
            print(f"  [extra, NOT a fit point] {key}: {smy['condition']} tau={smy['tau_stop']:.4f} "
                  f"steps={smy['steps']} J_end={smy['J_end']:+.3e} pair={smy['pair_end']} "
                  f"(J>0 at the last step: no fold reached before the step cap)")
    sec.check("G1", g1, f"{len(bad)} violations of condition/bracket over {len(fit_runs)} fit runs",
              "0 violations", "Every ladder run stops at the first downward zero of min_lambda J "
              "(no earlier J<=0, bracket straddles zero), so the tracked zero is the FIRST fold."
              if not bad else "Run integrity violated: see list.")
    sec.check("G2", g2, f"{len(excluded)} fit runs stopped away from SHELL_CROSSING "
              f"(the extra N=7680 check is excluded by definition, not a fit point)",
              "0 exclusions from the fit set",
              "Every run used in a fit stops at SHELL_CROSSING; the word is not scoped down."
              if not excluded else "Runs excluded from the fit: see list; the word is scoped to the rest.")

    # ---------------------------------------------------------------- fits
    print("\n### L1-L4 fits per footing and family (D = 100/N; L1 primary)")
    fits = {}
    for foot in tc.FOOTINGS:
        for conv in tc.FAMILIES:
            Ns, D, tau = sequence(runs, foot, conv)
            if len(tau) < 4:
                continue
            L1 = fit_L1(D, tau)
            L2 = fit_lin(D, tau)
            L4 = fit_log(D, tau)
            L3 = fit_div(D, tau)
            loo = leave_one_out(D, tau)
            acc = accept(L1, L2, loo)
            fits[(foot, conv)] = dict(L1={k: v for k, v in L1.items() if k != "pred"},
                                      L2={k: v for k, v in L2.items() if k != "pred"},
                                      L3={k: v for k, v in L3.items() if k != "pred"},
                                      L4={k: v for k, v in L4.items() if k != "pred"},
                                      loo_T=[float(v) for v in loo], accept=acc)
            print(f"  {foot:9s} {conv:5s}: L1 T={L1['T']:9.4f} p={L1['p']:+.4f} R2={L1['r2']:.5f} | "
                  f"L2 T={L2['T']:9.4f} R2={L2['r2']:.5f} | L4 T={L4['T']:9.4f} R2={L4['r2']:.5f} | "
                  f"L3 q={L3['q']:+.4f} R2={L3['r2']:.5f} | LOO spread {acc['loo_spread']:.3f} | "
                  f"accepted {acc['accepted']}")

    # ---------------------------------------------------------------- extra one-point check
    print("\n### extra one-point consistency check (edge, canonical, N = 7680; NOT a fit point)")
    extra_check = {}
    ex = tc.run_key("edge", 7680, "canonical", 481)
    if ex in runs and ("canonical", "edge") in fits:
        smy, A = runs[ex]
        L1 = fits[("canonical", "edge")]["L1"]
        D7 = 100.0 / 7680
        pred = L1["T"] + L1["A"] * D7 ** L1["p"]
        t, J = A["tau"], A["J"]
        n = min(2000, len(t) - 1)
        sl = float((J[-1] - J[-n - 1]) / (t[-1] - t[-n - 1])) if t[-1] > t[-n - 1] else None
        z = float(t[-1] + J[-1] / (-sl)) if (sl is not None and sl < 0) else None
        extra_check = dict(condition=smy["condition"], steps=int(smy["steps"]),
                           tau_at_cap=float(t[-1]), J_end=float(J[-1]), slope=sl,
                           extrapolated_fold=z, L1_prediction=float(pred),
                           rel=(abs(z - pred) / pred if z else None))
        print(f"  run stops at STEPCAP, tau={t[-1]:.4f}, J_min={J[-1]:+.3e} (no fold reached); "
              f"linear J_min(tau) over its last {n} steps -> zero at "
              f"{z:.4f}" if z else "  run stops at STEPCAP (no extrapolable slope)")
        print(f"  L1 law of the six ladder points predicts tau(7680) = {pred:.4f}; "
              f"rel dev {abs(z - pred) / pred:.2e}" if z else "")
    else:
        print("  extra run or edge fit absent: NOT EVALUATED")

    # ---------------------------------------------------------------- convention agreement
    print("\n### convention agreement (frozen: all three families accepted, max/min <= 1.05)")
    agree = {}
    for foot in tc.FOOTINGS:
        acc = {c: fits[(foot, c)]["accept"]["accepted"] for c in tc.FAMILIES if (foot, c) in fits}
        Ts = {c: fits[(foot, c)]["L1"]["T"] for c in acc if acc[c]}
        if len(Ts) >= 2:
            lo, hi = min(Ts.values()), max(Ts.values())
            ratio = hi / lo
            all_three = len(Ts) == len(tc.FAMILIES)
            agree[foot] = dict(T=T_safe(Ts), ratio=float(ratio),
                               cured=bool(ratio <= 1.05 and all_three),
                               all_three_accepted=bool(all_three), accepted=list(Ts))
            print(f"  {foot:9s}: accepted families {list(Ts)}; T = "
                  + ", ".join(f"{k}:{v:.4f}" for k, v in Ts.items())
                  + f"; max/min = {ratio:.4f}; all three {all_three}; "
                  f"cured {ratio <= 1.05 and all_three}")
        else:
            agree[foot] = dict(T=T_safe(Ts), ratio=None, cured=False,
                               all_three_accepted=False, accepted=list(Ts))
            print(f"  {foot:9s}: accepted families {list(Ts)} -> "
                  f"{'none' if not Ts else 'single family only'}; cure NOT established")

    # ---------------------------------------------------------------- G3 N_x control
    print("\n### G3 field-resolution control (edge, N=960, N_x 481 vs 961)")
    g3 = {}
    for foot in tc.FOOTINGS:
        k481 = tc.run_key("edge", 960, foot, 481)
        k961 = tc.run_key("edge", 960, foot, 961)
        t481 = runs[k481][0]["tau_zero"] if k481 in runs else None
        t961 = runs[k961][0]["tau_zero"] if k961 in runs else None
        if t481 and t961:
            rel = abs(t961 - t481) / t481
            g3[foot] = dict(tau_481=float(t481), tau_961=float(t961), rel=float(rel),
                            ok=bool(rel <= 0.05))
            print(f"  {foot:9s}: 481 -> {t481:.4f}, 961 -> {t961:.4f}, rel {rel:.2e}, "
                  f"{'PASS' if rel <= 0.05 else 'FAIL'}")
        else:
            g3[foot] = dict(tau_481=t481, tau_961=t961, rel=None, ok=False)
            print(f"  {foot:9s}: missing run(s)")
    sec.check("G3", all(v["ok"] for v in g3.values()),
              "; ".join(f"{f}: rel {v['rel']}" for f, v in g3.items()),
              "<= 5% on each footing", "The fold time is insensitive to the field-grid "
              "resolution at the 5% gate (both values enter sigma).")

    # ---------------------------------------------------------------- D5 derivative table
    print("\n### D5 inner-edge derivative J_edge(tau) = dX/dlambda at lambda=0")
    deriv = {}
    for foot in tc.FOOTINGS:
        for conv in tc.FAMILIES:
            for N in tc.LADDER:
                key = tc.run_key(conv, N, foot, 481)
                if key not in runs:
                    continue
                smy, A = runs[key]
                lam_k, _ = tc.labels_of(conv, N)
                row = {}
                for tq in TAU_Q:
                    v = tc.inner_edge_derivative(A, tq, lam_k)
                    if v is not None:
                        row[str(tq)] = float(v)
                deriv[f"{foot}_{conv}_N{N}"] = row
                print(f"  {foot:9s} {conv:5s} N={N:5d}: " + "  ".join(
                    f"tau={t}:{v:+.4e}" for t, v in row.items()))
    print("\n### D5b (extra, not gated): J_edge at tau/tau_fold = 0.25/0.50/0.75")
    deriv_norm = {}
    for foot in tc.FOOTINGS:
        for conv in tc.FAMILIES:
            for N in tc.LADDER:
                key = tc.run_key(conv, N, foot, 481)
                if key not in runs:
                    continue
                smy, A = runs[key]
                if smy["tau_zero"] is None:
                    continue
                lam_k, _ = tc.labels_of(conv, N)
                row = {}
                for f in (0.25, 0.50, 0.75):
                    v = tc.inner_edge_derivative(A, f * smy["tau_zero"], lam_k)
                    if v is not None:
                        row[str(f)] = float(v)
                deriv_norm[f"{foot}_{conv}_N{N}"] = row
                print(f"  {foot:9s} {conv:5s} N={N:5d}: " + "  ".join(
                    f"{f}:{v:+.4e}" for f, v in row.items()))

    # ---------------------------------------------------------------- G4 monotone convergence
    print("\n### G4 fixed-time derivative convergence (edge family, tau=80)")
    g4 = {}
    for foot in tc.FOOTINGS:
        vals = []
        for N in tc.LADDER:
            key = tc.run_key("edge", N, foot, 481)
            if key in runs:
                smy, A = runs[key]
                lam_k, _ = tc.labels_of("edge", N)
                vals.append((N, tc.inner_edge_derivative(A, 80.0, lam_k)))
        pairs = [(N, v) for N, v in vals if v is not None]
        row = {}
        if len(pairs) >= 3:
            d1 = abs(pairs[-1][1] - pairs[-2][1])
            d0 = abs(pairs[-2][1] - pairs[-3][1])
            row = dict(N=[p[0] for p in pairs], J=[float(p[1]) for p in pairs],
                        last_change=float(d1), prev_change=float(d0), ok=bool(d1 <= d0))
        g4[foot] = row
        print(f"  {foot:9s}: " + " ".join(f"N={N}:{v:+.5e}" for N, v in pairs)
              + (f"  |last change|={row['last_change']:.3e} vs |prev|={row['prev_change']:.3e} "
                 f"{'PASS' if row['ok'] else 'FAIL'}" if row else ""))
    sec.check("G4", all(v.get("ok", False) for v in g4.values()),
              "; ".join(f"{f}: {v.get('last_change')} vs {v.get('prev_change')}" for f, v in g4.items()),
              "the derivative's change from 1920 to 3840 <= the change from 960 to 1920",
              "The inner-edge derivative converges monotonically with the label resolution.")

    # ---------------------------------------------------------------- G5 twins and controls
    print("\n### G5 twins (must FAIL on content) and controls (must pass)")
    twin_items, g5_ok, g5_detail = [], False, "twins/qw5_tau_twins.json absent: NOT EVALUATED"
    try:
        tw = json.loads((HERE / "twins/qw5_tau_twins.json").read_text())
        twin_items = tw["items"]
        g5_ok = bool(tw["ok_all"])
        g5_detail = (f"twins failing as required {tw['twins_failed_as_required']}/{tw['n_twins']}; "
                     f"controls passing {tw['controls_passed']}/{tw['n_controls']}")
        for it in twin_items:
            print(f"  {it['kind']:7s} {it['file']:40s} {str(it['result']):5s} "
                  f"{'as required' if it['ok_as_required'] else 'NOT AS REQUIRED'} (exit {it['rc']})")
    except Exception as e:
        print(f"  {g5_detail} ({type(e).__name__}: {e})")
    sec.check("G5", g5_ok, g5_detail,
              "4/4 twins fail on content; 4/4 controls pass",
              "Every twin is rejected by its own content check and every control passes: "
              "the criteria are not satisfied by the masquerades and the instrument is sane."
              if g5_ok else "G5 not satisfied: see twins/qw5_tau_twins.out (a passing twin "
              "downgrades the word to OPEN and is recorded in DEPARTURES.md).")

    # ---------------------------------------------------------------- uncertainty + verdict
    print("\n### uncertainty and verdict (per footing, never pooled)")
    verdict = {}
    for foot in tc.FOOTINGS:
        acc = agree[foot]
        g4_ok = bool(g4.get(foot, {}).get("ok", False))
        gates = dict(G0=bool(g0), G1=bool(g1), G2=bool(g2), G3=bool(g3[foot]["ok"]),
                     G5=bool(g5_ok))
        accepted = list(acc["accepted"])
        entry = dict(accepted_families=accepted, agreement_ratio=acc["ratio"],
                     cured=bool(acc["cured"]), all_three_accepted=acc["all_three_accepted"],
                     gates=gates, gate_g4=g4_ok,
                     limits={c: dict(T=fits[(foot, c)]["L1"]["T"], p=fits[(foot, c)]["L1"]["p"],
                                     r2=fits[(foot, c)]["L1"]["r2"],
                                     L2_T=fits[(foot, c)]["L2"]["T"],
                                     loo=fits[(foot, c)]["loo_T"]) for c in tc.FAMILIES
                             if (foot, c) in fits})
        for c in tc.FAMILIES:
            if (foot, c) not in fits:
                continue
            a = fits[(foot, c)]["accept"]
            print(f"  {foot:9s} {c:5s}: L1 limit T={fits[(foot, c)]['L1']['T']:9.4f} "
                  f"p={fits[(foot, c)]['L1']['p']:+.4f} R2={fits[(foot, c)]['L1']['r2']:.5f} "
                  f"accepted {a['accepted']}"
                  + ("" if a["accepted"] else f"  [p>0 {a['p_positive']}, R2>=0.99 {a['r2_ge_099']}, "
                     f"LOO<=10% {a['loo_le_10pct']} ({100 * a['loo_spread']:.1f}% spread), "
                     f"L2 within 25% {a['L2_within_25pct']}]"))
        if accepted:
            T = acc["T"]
            vals = []
            for c in accepted:
                vals.append(fits[(foot, c)]["L1"]["T"])
                vals.append(fits[(foot, c)]["L2"]["T"])
                vals.extend(fits[(foot, c)]["loo_T"])
            if g3[foot]["rel"] is not None:           # the two N_x control VALUES, as frozen
                vals.append(float(g3[foot]["tau_481"]))
                vals.append(float(g3[foot]["tau_961"]))
            sigma = 0.5 * (max(vals) - min(vals))
        else:
            T, sigma, vals = None, None, []
        blocking = []
        for c in tc.FAMILIES:
            if (foot, c) in fits and not fits[(foot, c)]["accept"]["accepted"]:
                blocking.append(f"family {c}: no accepted finite limit "
                                f"(L1 leave-one-out spread "
                                f"{100 * fits[(foot, c)]['accept']['loo_spread']:.0f}%)")
        if accepted and not acc["cured"]:
            blocking.append("the accepted limits do not span the three families, so the "
                            "family-independence test of D4 cannot be completed")
        if acc["cured"] and acc["ratio"] and acc["ratio"] > 1.05:
            blocking.append(f"the three accepted limits disagree: max/min {acc['ratio']:.3f}")
        for k, v in gates.items():
            if not v:
                blocking.append(f"gate {k} failed")
        if acc["cured"] and sigma is not None and sigma / T > 0.10:
            blocking.append("the uncertainty spread exceeds 10% of the central value")
        entry["blocking"] = blocking
        entry["word"] = "TAU* SCIENTIFIC" if not blocking else "OPEN (exact missing step)"
        if acc["cured"] and sigma is not None:
            entry.update(tau_star=dict(T=float(T), sigma=float(sigma)), spread_set=[float(v) for v in vals])
            print(f"  {foot:9s}: tau* = {T:.4f} +- {sigma:.4f} ({100 * sigma / T:.2f}%)")
        elif accepted:
            entry.update(edge_limit=dict(T=float(T), sigma=float(sigma),
                                         p=fits[(foot, "edge")]["L1"]["p"],
                                         r2=fits[(foot, "edge")]["L1"]["r2"],
                                         L2_T=fits[(foot, "edge")]["L2"]["T"]),
                         spread_set=[float(v) for v in vals])
            print(f"  {foot:9s}: edge-family limit (NOT tau*: convention not cured) = "
                  f"{T:.4f} +- {sigma:.4f} ({100 * sigma / T:.2f}% ; set {min(vals):.3f}..{max(vals):.3f})")
        else:
            entry.update(T=None, sigma=None)
            print(f"  {foot:9s}: no accepted limit")
        print(f"  {foot:9s}: -> {entry['word']}"
              + ("" if not blocking else "  [" + "; ".join(blocking) + "]"))
        verdict[foot] = entry

    overall = ("TAU* SCIENTIFIC" if all(verdict[f]["word"] == "TAU* SCIENTIFIC"
                                      for f in tc.FOOTINGS) else "OPEN (exact missing step)")
    print(f"\nOVERALL: {overall}")
    sec.data.update(ladder={f"{f}_{c}": v for (f, c), v in ladder.items()},
                    fits={f"{f}_{c}": v for (f, c), v in fits.items()},
                    agreement=agree, g3=g3, g4=g4, deriv=deriv, deriv_norm=deriv_norm,
                    verdict=verdict, overall=overall, g0=bool(g0), g0_devs=devs,
                    g0_full_precision=g0_full, g5=bool(g5_ok), twins=twin_items,
                    extra_check=extra_check, exclusions=excluded,
                    extra={k: dict(condition=runs[k][0]["condition"],
                                   tau=runs[k][0]["tau_stop"], steps=runs[k][0]["steps"],
                                   J_end=runs[k][0]["J_end"], pair=runs[k][0]["pair_end"])
                           for k in sorted(EXTRA_RUNS) if k in runs},
                    published_node=PUBLISHED_NODE, predecessor_cell=PREDECESSOR_CELL)
    payload = sec.finish()
    payload.update(lane="QW5_FORMATION_TAU", wave="2026-12-12",
                   criteria_commit="8595b59060",
                   task=("QW5_FORMATION_CONT named step 1: a fold-tracking continuum measure "
                         "(zero of min_lambda J) with a label-convention-independent inner "
                         "boundary, and the continuum limit of the crossing time"),
                   word=overall,
                   complete_line=(f"QW5_FORMATION_TAU COMPLETE: "
                                  f"{sum(1 for c in payload['checks'] if c['ok'])}/"
                                  f"{len(payload['checks'])} checks PASS; word {overall}"))
    payload["twins"] = twin_items
    RESULTS.write_text(json.dumps(payload, indent=1, default=float))
    print(f"wrote {RESULTS.name}")
    after = tc.anchor_pair()
    print(f"anchors unchanged: {before == after}")


def T_safe(Ts):
    return float(np.mean(list(Ts.values()))) if Ts else None


if __name__ == "__main__":
    main()
