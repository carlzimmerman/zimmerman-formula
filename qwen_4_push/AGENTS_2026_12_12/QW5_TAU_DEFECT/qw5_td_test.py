"""QW5_TAU_DEFECT test: the frozen rules R1-R6 and the verdict.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Reads the committed ladder and the stored per-run audit arrays (read-only) through
qw5_td_core.  Writes QW5_TAU_DEFECT_results.json.  No new dynamics.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

import qw5_td_core as core

HERE = Path(__file__).resolve().parent
T_EDGE = {"canonical": 210.1824, "alt": 242.2951}          # published L1 limits
T_EDGE_RICH = {"canonical": 210.3106, "alt": 242.4428}     # published Richardson
FIVE = 0.05
FINEST3 = slice(3, 6)


def r1(lad, out):
    print("\n== R1 defect linearity: delta_J(node)/delta_J(cell) at tau_q = 0.5 tau_f,node")
    print("   (derived ratio = lambda_0,node/lambda_0,cell = 2; band [1.90, 2.10])")
    ok_all = True
    rows = []
    for foot in core.FOOTINGS:
        for N in core.LADDER:
            m = core.matched_dj(N, foot)
            ok = abs(m["ratio_minus_2"]) <= 0.10
            ok_all = ok_all and ok
            rows.append(dict(foot=foot, N=N, tau_q=m["tau_q"],
                             J={k: float(v) for k, v in m["J"].items()},
                             dj={k: float(v) for k, v in m["dj"].items()},
                             ratio=float(m["ratio_node_cell"]),
                             ratio_cell_node=float(m["ratio_cell_node"]),
                             ok=bool(ok)))
            print(f"   {foot:9s} N={N:4d} tau_q={m['tau_q']:8.3f} "
                  f"delta_J node={m['dj']['node']:+.5e} cell={m['dj']['cell']:+.5e} "
                  f"ratio={m['ratio_node_cell']:.5f} [{abs(m['ratio_minus_2']) * 100:.2f}%] "
                  f"{'PASS' if ok else 'FAIL'}")
    print(f"   R1 {'PASS' if ok_all else 'FAIL'} (all twelve cells)")
    out["R1"] = dict(ok=bool(ok_all), rows=rows)
    return ok_all


def r2(lad, out):
    print("\n== R2 exponent: local p_loc = ln[R(D)/R(D/2)]/ln 2, R = tau_edge - tau_family")
    print("   derived p_def = 1; band [0.90, 1.10]; the finest-pair read is the gate")
    ok_all = True
    rows = {}
    for foot in core.FOOTINGS:
        De = np.asarray(lad[f"{foot}_edge"]["D"])
        for fam in ("node", "cell"):
            tf = np.asarray(lad[f"{foot}_{fam}"]["tau"])
            R = lad[f"{foot}_edge"]["tau"]
            R = np.asarray([R[i] - tf[i] for i in range(len(tf))])
            ploc = core.local_exponent(De, R)
            finest = ploc[-1]
            ok = 0.90 <= finest <= 1.10
            ok_all = ok_all and ok
            rows[f"{foot}_{fam}"] = dict(R=[float(v) for v in R],
                                         p_loc=[float(v) for v in ploc],
                                         p_loc_finest=float(finest), ok=bool(ok))
            print(f"   {foot:9s} {fam:5s} R={['%.4f' % v for v in R]}")
            print(f"             p_loc={['%.4f' % v for v in ploc]}  finest={finest:.4f} "
                  f"{'PASS' if ok else 'FAIL'}")
    print(f"   R2 {'PASS' if ok_all else 'FAIL'}")
    out["R2"] = dict(ok=bool(ok_all), rows=rows)
    return ok_all


def r3(lad, out):
    print("\n== R3 limit: p=1 FIXED, OLS T + A D on the three finest rungs; 5% vs T_edge; LOO<=10%")
    ok_all = True
    rows = {}
    for foot in core.FOOTINGS:
        Te = T_EDGE[foot]
        for fam in core.FAMILIES:
            d = lad[f"{foot}_{fam}"]
            D = np.asarray(d["D"])[FINEST3]
            tau = np.asarray(d["tau"])[FINEST3]
            f = core.fit_fixed_p(D, tau, 1.0)
            loo = core.loo_fixed_p(D, tau, 1.0)
            # two-finest consistency read (not the gate)
            f2 = core.fit_fixed_p(D[1:], tau[1:], 1.0)
            rel = abs(f["T"] - Te) / Te
            ok = (rel <= FIVE) and (loo["T_spread"] <= 0.10 * f["T"])
            ok_all = ok_all and ok
            rows[f"{foot}_{fam}"] = dict(T=f["T"], A=f["A"], rms=f["rms"], r2=f["r2"],
                                         res=f["res"], T_rel_dev=float(rel),
                                         T_2finest=f2["T"], A_2finest=f2["A"],
                                         loo_T=loo["T_loo"], loo_spread=loo["T_spread"],
                                         ok=bool(ok))
            print(f"   {foot:9s} {fam:5s} T={f['T']:.4f} A={f['A']:+.3f} rms={f['rms']:.4f} "
                  f"R2={f['r2']:.6f} | dev vs edge {100 * rel:.3f}% | "
                  f"LOO T {['%.2f' % v for v in loo['T_loo']]} spread {loo['T_spread']:.3f} "
                  f"({100 * loo['T_spread'] / f['T']:.2f}%) | 2-finest T={f2['T']:.3f} "
                  f"{'PASS' if ok else 'FAIL'}")
    print(f"   R3 {'PASS' if ok_all else 'FAIL'}")
    out["R3"] = dict(ok=bool(ok_all), rows=rows)
    return ok_all


def r4(lad, out):
    print("\n== R4 discrimination: the identical R3 procedure with p = 1/2")
    print("   (the CAUSTIC_TRANSPORT cusp candidate; must be OUTSIDE 5% for >= 1 family)")
    rows = {}
    fail_any = {foot: False for foot in core.FOOTINGS}
    for foot in core.FOOTINGS:
        Te = T_EDGE[foot]
        for fam in ("node", "cell"):
            d = lad[f"{foot}_{fam}"]
            D = np.asarray(d["D"])[FINEST3]
            tau = np.asarray(d["tau"])[FINEST3]
            f = core.fit_fixed_p(D, tau, 0.5)
            rel = abs(f["T"] - Te) / Te
            fails = rel > FIVE
            fail_any[foot] = fail_any[foot] or fails
            rows[f"{foot}_{fam}"] = dict(T=f["T"], A=f["A"], rms=f["rms"],
                                         T_rel_dev=float(rel), outside_5pct=bool(fails))
            print(f"   {foot:9s} {fam:5s} p=0.5: T={f['T']:.4f} A={f['A']:+.3f} "
                  f"dev={100 * rel:+.3f}% -> {'OUTSIDE 5%' if fails else 'inside 5%'}")
    ok = all(fail_any.values())
    print(f"   R4 {'PASS' if ok else 'FAIL'} (per footing: canonical={fail_any['canonical']}, "
          f"alt={fail_any['alt']})")
    out["R4"] = dict(ok=bool(ok), rows=rows, fail_any=fail_any)
    return ok


def r5(lad, out):
    print("\n== R5 universal amplitude: p=1, A_node = A, A_cell = A/2 (lambda_0 tie),")
    print("   single (T, A) fit to the six node+cell points at the three finest rungs")
    ok_all = True
    rows = {}
    for foot in core.FOOTINGS:
        Te = T_EDGE[foot]
        Ds, ys, tags = [], [], []
        for fam, c0 in (("node", 1.0), ("cell", 0.5)):
            d = lad[f"{foot}_{fam}"]
            for i in range(3, 6):
                Ds.append(c0 * d["D"][i])
                ys.append(d["tau"][i])
                tags.append(f"{fam}@{d['N'][i]}")
        Ds = np.asarray(Ds)
        ys = np.asarray(ys)
        # OLS y = T + A x with x = c0 D
        X = np.column_stack([np.ones_like(Ds), Ds])
        coef, *_ = np.linalg.lstsq(X, ys, rcond=None)
        T, A = float(coef[0]), float(coef[1])
        res = ys - X @ coef
        rms = float(np.sqrt(np.mean(res ** 2)))
        # duplicate-abscissa tie check (the structural content of R5)
        ties = []
        for i in range(len(Ds)):
            for j in range(i + 1, len(Ds)):
                if abs(Ds[i] - Ds[j]) <= 1e-12:
                    ties.append((tags[i], tags[j], float(ys[i] - ys[j])))
        Rfin = []
        for fam in ("node", "cell"):
            Rfin.append(lad[f"{foot}_edge"]["tau"][5] - lad[f"{foot}_{fam}"]["tau"][5])
        meanR = float(np.mean(Rfin))
        rel = abs(T - Te) / Te
        ok = (rel <= FIVE) and (rms <= 0.20 * meanR)
        ok_all = ok_all and ok
        rows[foot] = dict(T=T, A=A, rms=rms, res=[float(v) for v in res], tags=tags,
                          ties=ties, mean_R_finest=meanR, T_rel_dev=float(rel),
                          rms_over_meanR=float(rms / meanR), ok=bool(ok))
        print(f"   {foot:9s} T={T:.4f} A={A:+.3f} rms={rms:.4f} "
              f"rms/(mean R finest)={rms / meanR:.3f} dev={100 * rel:+.3f}% "
              f"{'PASS' if ok else 'FAIL'}")
        print(f"             duplicate-abscissa ties (the lambda_0 tie, measured): "
              + "; ".join(f"{u} vs {v}: {dv:+.4f}" for u, v, dv in ties))
    print(f"   R5 {'PASS' if ok_all else 'FAIL'}")
    out["R5"] = dict(ok=bool(ok_all), rows=rows)
    return ok_all


def r6(lad, out):
    print("\n== R6 diagnostic (not a gate): all-rung fixed-p=1 fits and per-rung residuals")
    rows = {}
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            d = lad[f"{foot}_{fam}"]
            D = np.asarray(d["D"])
            tau = np.asarray(d["tau"])
            fall = core.fit_fixed_p(D, tau, 1.0)
            f3 = core.fit_fixed_p(D[FINEST3], tau[FINEST3], 1.0)
            pred = f3["T"] + f3["A"] * D
            res = tau - pred
            rows[f"{foot}_{fam}"] = dict(
                all_rung_T=fall["T"], all_rung_A=fall["A"], all_rung_rms=fall["rms"],
                all_rung_res=fall["res"],
                finest_law_pred=[float(v) for v in pred],
                finest_law_res=[float(v) for v in res])
            print(f"   {foot:9s} {fam:5s} all-rung T={fall['T']:.3f} A={fall['A']:+.2f} "
                  f"rms={fall['rms']:.3f} | finest-law per-rung residual "
                  f"{['%+.2f' % v for v in res]}")
    out["R6"] = dict(rows=rows)
    print("   R6 is a diagnostic: coarse-rung residuals measure finite-D non-asymptoticity")
    print("   of the defect response (the defect amplitude at N=120 is 83% of the baryon mass).")


def verdict(lad, out):
    print("\n== verdict logic (FROZEN_CRITERIA section 6)")
    r1ok = out["R1"]["ok"]
    r2ok = out["R2"]["ok"]
    r3ok = out["R3"]["ok"]
    r4ok = out["R4"]["ok"]
    r5ok = out["R5"]["ok"]
    # tau* claim (only used if the word allows it)
    tau_star = {}
    for foot in core.FOOTINGS:
        vals = [T_EDGE[foot], T_EDGE_RICH[foot],
                out["R3"]["rows"][f"{foot}_edge"]["T"],
                out["R3"]["rows"][f"{foot}_node"]["T"],
                out["R3"]["rows"][f"{foot}_cell"]["T"]]
        for fam in core.FAMILIES:
            vals.extend(out["R3"]["rows"][f"{foot}_{fam}"]["loo_T"])
        vals = np.asarray(vals)
        ctr = T_EDGE[foot]
        half = float(np.max(np.abs(vals - ctr)))
        tau_star[foot] = dict(central=ctr, half_width=half,
                              rel=float(half / ctr),
                              members=[float(v) for v in vals])
        print(f"   tau* {foot}: {ctr:.4f} +- {half:.4f} ({100 * half / ctr:.3f}%) "
              f"over {len(vals)} members")
    out["tau_star"] = tau_star
    if (r1ok and r2ok and r3ok and r5ok and r4ok):
        word = "P_DEF DERIVED + FAMILY INDEPENDENCE"
        detail = ("p_def = 1 derived; R1, R2, R3, R5 PASS; R4 PASS (p=1/2 fails on "
                  "the node family on both footings); family independence holds within "
                  "the frozen 5%")
    elif r1ok and r2ok and not r3ok:
        word = "P_DEF DERIVED BUT FAMILY INDEPENDENCE FAILS"
        detail = "the derivation stands (R1, R2 PASS, alpha=1) but R3 fails"
    elif not r4ok:
        word = "OPEN"
        detail = "the ladder does not discriminate p=1 from p=1/2 (R4 fails)"
    elif not r1ok:
        word = "OPEN"
        detail = "the defect's order in lambda_0 is not established (R1 fails)"
    elif not r5ok:
        word = "OPEN"
        detail = ("the amplitude tie cannot be made at the frozen R5 threshold "
                  "while R3 passes (R5 fails)")
    else:
        word = "OPEN"
        detail = "no frozen clause fired in the expected order"
    print(f"\n   WORD: {word}")
    print(f"   {detail}")
    out["verdict"] = dict(word=word, detail=detail,
                          gates=dict(R1=r1ok, R2=r2ok, R3=r3ok, R4=r4ok, R5=r5ok))
    return word


def main():
    t0 = time.time()
    print("QW5_TAU_DEFECT: the derived inner-edge defect exponent and the family test")
    print("read-only: the committed QW5_FORMATION_TAU ladder + stored audit arrays")
    print("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}")
    before = core.anchor_pair()
    lad = core.load_ladder()
    out = dict(section="test", lane="QW5_TAU_DEFECT", wave="2026-12-12",
               termination=core.TERMINATION,
               hypotheses=dict(footing_eta={"canonical": None, "alt": None},
                               ladder=list(core.LADDER), D_of_N="100/N",
                               p_def=1.0, p_alt=0.5, five_pct=FIVE,
                               T_edge=T_EDGE, T_edge_richardson=T_EDGE_RICH,
                               source="QW5_FORMATION_TAU_results.json data.ladder"))
    ok1 = r1(lad, out)
    ok2 = r2(lad, out)
    ok3 = r3(lad, out)
    ok4 = r4(lad, out)
    ok5 = r5(lad, out)
    r6(lad, out)
    word = verdict(lad, out)
    after = core.anchor_pair()
    anch = core.print_anchors("test", before, after)
    out["anchors_ok"] = bool(anch)
    out["wall_s"] = float(time.time() - t0)
    out["peak_rss_mb"] = core.peak_rss_mb()
    (HERE / "QW5_TAU_DEFECT_results.json").write_text(json.dumps(out, indent=1))
    print(f"\nwall {out['wall_s']:.1f}s, peak RSS {out['peak_rss_mb']:.1f} MB")
    print(f"wrote QW5_TAU_DEFECT_results.json; anchors ok: {anch}")
    print(f"WORD: {word}")
    print(core.TERMINATION)
    return 0


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
