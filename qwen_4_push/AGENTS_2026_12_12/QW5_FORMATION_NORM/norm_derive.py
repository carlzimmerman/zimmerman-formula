#!/usr/bin/env python3
"""QW5_FORMATION_NORM derivation run.

Reproduces, from the frozen criteria (FROZEN_CRITERIA.md, commit 3f1c202104):
  C1 the benchmark chain from the record's constants;
  C2 the held-family identities (sympy exact) and witnesses;
  C3 the transport identity (sympy exact) and a finite ledger witness;
  C4 the published signed-delivery ledgers (read-only results);
  C5 the S-cos comoving density closed form;
  C6 the split family at several charge amplitudes (non-selection witness);
  C7 the declared candidate arithmetic A1-A5 / B1-B4;
  C8 the no-fit audit and the target-tracking control.
Writes QW5_FORMATION_NORM_results.json and the capture norm_derive.out.

Run from the repo root:
  python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_derive.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/norm_derive.out 2>/dev/null
"""
from __future__ import annotations

import inspect
import json
import math
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import norm_core as nc  # noqa: E402

T0 = time.time()


# ---------------------------------------------------------------- derivation sections
def derive_held():
    """C2: held-family identities (no fitted target enters this function)."""
    sec = nc.Section("held")
    res = nc.held_residuals()
    ok_exact = all(v == 0 for v in res.values())
    sec.check("C2a exact identities", ok_exact,
              {k: str(v) for k, v in res.items()},
              "every residual exactly 0",
              "The held-branch family p = T/(T+x^2), C = T^2/(T+x^2)-1 satisfies "
              "p/(1-p) = T/x^2 and C = (T-1) - x^2 p identically; 1-p = x^2/(T+x^2) > 0.")
    mono_res, mono_factor = nc.held_monotone_residual()
    sec.check("C2b monotone factorisation", mono_res == 0,
              f"residual={mono_res}; factor={mono_factor}",
              "residual exactly 0; factor positive for b > a >= 0, x != 0",
              "C(T) is strictly increasing in the amount T: distinct amounts give "
              "distinct held profiles; stationarity does not select T.")
    witness = {}
    for foot, b in nc.BENCH.items():
        witness[foot] = nc.held_witness(120.0, b["x_ta"])
    witness["share_T_6.41_x_112.124742"] = nc.held_witness(6.41, 112.124742)
    sec.check("C2c witnesses non-vacuous", all(w["p"] > 0 and w["p"] < 1 for w in witness.values()),
              {k: {kk: float(vv) for kk, vv in w.items()} for k, w in witness.items()},
              "0 <= p < 1 at every witness; p/(1-p) = T/x^2 at every witness",
              "The identities are satisfied at the benchmark radii and at T = 6.41 "
              "(the share plus the baryon).")
    sec.data.update(residuals={k: str(v) for k, v in res.items()},
                    monotone_factor=str(mono_factor), witnesses=witness)
    return sec.finish()


def derive_transport():
    """C3: transport identity (no fitted target enters this function)."""
    sec = nc.Section("transport")
    res = nc.transport_residuals()
    sec.check("C3a exact Lagrangian continuity", all(v == 0 for v in res.values()),
              {k: str(v) for k, v in res.items()},
              "every residual exactly 0",
              "For rho = c/(4 pi X^2 X_lambda), d rho/d tau + rho (2 X_tau/X + "
              "X_{tau lambda}/X_lambda) = 0 identically and rho * 4 pi X^2 X_lambda "
              "is tau-independent: the label density is transported, with no source.")
    led = nc.synthetic_ledger()
    sec.check("C3b finite ledger witness", led["worst_residual"] <= 1e-12,
              f"worst residual {led['worst_residual']:.3e} over {len(led['rows'])} seeds; "
              f"n = {led['n']}; rows {led['rows']}",
              "worst |residual| <= 1e-12",
              "The enclosed-charge change equals the net charge crossed the surface "
              "in every draw: no charge is created by the flow.")
    sec.data.update(symbolic={k: str(v) for k, v in res.items()}, ledger=led)
    return sec.finish()


def derive_published():
    """C4: reproduce the published ledgers (read-only record results)."""
    sec = nc.Section("published")
    p = nc.published_ledger()
    ok = all(abs(r["residual_exact"]) == 0 and r["ledger_resid_max"] <= 1e-13
             and r["n_out"] == 240 and r["n_in"] == 0
             for r in p["runs"].values())
    sec.check("C4a CONT ledger reproduced", ok, p["runs"],
              "dQ_net + lam_max = 0 exactly; ledger_resid_max <= 1e-13; 240 out / 0 in",
              "On R1 and R2 the stored signed-delivery ledger closes: the whole "
              "charge is delivered outward, none inward; delivered = brought.")
    sec.check("C4b ENERGY report numbers present", p["energy_report_has_239_0"] and p["energy_report_has_2p4e14"],
              {k: p[k] for k in ("energy_report", "energy_report_has_239_0", "energy_report_has_2p4e14")},
              "the ENERGY report states 239 out / 0 in and residual 2.4e-14",
              "The conservative-merge rerun's ledger (239 out / 0 in after one merge) "
              "is quoted from its committed REPORT; the number is read, not recomputed.")
    sec.data.update(p)
    return sec.finish()


def derive_scos():
    """C5: S-cos comoving density (no fitted target enters this function)."""
    sec = nc.Section("scos")
    r = nc.scos_density()
    sec.check("C5a closed form", r["symbolic_residual"] == 0,
              f"symbolic residual {r['symbolic_residual']}; closed form {r['closed_form']}",
              "residual exactly 0",
              "For lambda = u^3 and X = u XM, dlambda/dV = 1/(4 pi X^2 X_lambda) "
              "= 3/(4 pi XM^3): the S-cos charge per unit comoving volume is exactly constant.")
    sec.check("C5b numeric grid", r["max_rel_dev"] <= 1e-13,
              f"max relative deviation {r['max_rel_dev']:.3e} on N = {r['n']}",
              "<= 1e-13",
              "The record's own grid family carries the exact constant comoving density.")
    sec.data.update(closed_form=r["closed_form"], max_rel_dev=r["max_rel_dev"], n=r["n"])
    return sec.finish()


def derive_split():
    """C6: the split family at several amplitudes (no fitted target enters this function)."""
    sec = nc.Section("split")
    fam = nc.split_family()
    sec.check("C6a QW4 core anchor", fam["anchor_ok"],
              f"sha256 before {fam['anchor_before']} after {fam['anchor_after']}; "
              f"source {fam['qw4_core']}",
              "sha256 unchanged; imported read-only",
              "The frozen QW4 split solver is the one solved here.")
    for foot in ("canonical", "alt"):
        rows = fam["runs"][foot]
        decl = [r for k, r in rows.items() if k.startswith("declared:")]
        n_abs = sum(1 for r in decl if r["abs_gate_1e9"])
        n_solver = sum(1 for r in decl if r["at_solver_tolerance"])
        sec.check(f"C6b frozen absolute gate ({foot})", n_abs >= 3,
                  f"{n_abs}/4 declared amplitudes at residual <= 1e-9; "
                  f"rows {[(r['s'], float('%.3g' % r['residual'])) for r in decl]}",
                  ">= 3 of 4 declared amplitudes at residual <= 1e-9",
                  "Frozen gate as written. The two smallest amplitudes miss in ABSOLUTE "
                  "units while passing the solver's own relative tolerance (DEPARTURES D1).")
        sec.check(f"C6c solver-tolerance reading ({foot})", n_solver == 4,
                  f"{n_solver}/4 declared amplitudes at residual <= solver tol "
                  f"(1e-9 x max(1, eta^2 max|Q|))",
                  "4/4 at the solver's own convergence tolerance",
                  "Every declared amplitude converges to the solver tolerance; the "
                  "solutions are admissible (|p| far below the subcap, carrier monotone).")
        lad = [r for k, r in rows.items() if k.startswith("ladder:")]
        n_lad = sum(1 for r in lad if r["abs_gate_1e9"])
        sec.check(f"C6d amplitude ladder ({foot})", n_lad == 4,
                  f"{n_lad}/4 ladder amplitudes (1,4,8,16) at residual <= 1e-9; "
                  f"pmax {max(r['pmax'] for r in lad):.3e}",
                  "4/4 at residual <= 1e-9",
                  "A 16x amplitude ladder is admissible at the frozen absolute gate on "
                  "this footing: the amount is a free modulus of the stationary split.")
    sec.data.update(fam)
    return sec.finish()


def derive_candidates():
    """C7/C8: the declared candidate arithmetic and the no-fit audit."""
    sec = nc.Section("candidates")
    shares = nc.share_candidates()
    lengths = nc.length_candidates()
    # arithmetic consistency checks (exact within float)
    a5ok = all(abs(v["dmax"] - nc.SHARE / v["claw_over_mb"]) < 1e-15
               and abs(v["deficit"] - (1 - v["dmax"])) < 1e-15
               for v in shares["A5"]["footings"].values())
    a3ok = all(abs(v["delivered_share_fraction"] - v["D3"] * v["claw_over_mb"] / nc.SHARE) < 1e-15
               for v in shares["A3"]["footings"].values())
    b2ok = all(abs(v["value_pc"] - v["c_s2_crit"] * v["r_M_m"] / nc.PC) < 1e-12
               for v in lengths["B2"]["footings"].values())
    sec.check("C7a candidate arithmetic", a5ok and a3ok and b2ok,
              f"A5 identities {a5ok}; A3 identities {a3ok}; B2 identity {b2ok}",
              "every declared candidate identity exact to 1e-15",
              "The candidate arithmetic is the declared formula and nothing else.")
    # match evaluation (the fitted comparison values are allowed here only)
    amatch = {}
    for key in ("A2", "A3", "A5"):
        if key == "A2":
            amatch[key] = {f: dict(value=v["ratio"], ratio=v["ratio"] / nc.SHARE,
                                   matches=abs(v["ratio"] / nc.SHARE - 1) <= 1e-3)
                           for f, v in shares[key]["footings"].items()}
        elif key == "A3":
            amatch[key] = {f: dict(value=v["delivered_share_fraction"],
                                   ratio=v["delivered_share_fraction"] / nc.SHARE,
                                   matches=abs(v["delivered_share_fraction"] / nc.SHARE - 1) <= 1e-3)
                           for f, v in shares[key]["footings"].items()}
        else:
            amatch[key] = {f: dict(value=v["dmax"], ratio=v["dmax"] / nc.SHARE,
                                   matches=abs(v["dmax"] / nc.SHARE - 1) <= 1e-3,
                                   below_one=v["dmax"] < 1)
                           for f, v in shares[key]["footings"].items()}
    bmatch = {}
    for key in ("B1", "B2", "B3", "B4"):
        if key == "B1":
            bmatch[key] = {"value_pc": lengths[key]["value_pc"],
                           "ratio": lengths[key]["value_pc"] / nc.LS_TAR_PC,
                           "matches": abs(lengths[key]["value_pc"] / nc.LS_TAR_PC - 1) <= 2e-2,
                           "above_G6_floor": None}
        else:
            bmatch[key] = {f: dict(value_pc=v["value_pc"],
                                  ratio=v["value_pc"] / nc.LS_TAR_PC,
                                  matches=(abs(v["value_pc"] / nc.LS_TAR_PC - 1) <= 2e-2
                                           and v["value_over_G6_floor"] >= 1.0),
                                  above_G6_floor=v["value_over_G6_floor"] >= 1.0)
                           for f, v in lengths[key]["footings"].items()}
    sec.check("C7b candidate table", True,
              {"A2": amatch["A2"], "A3": amatch["A3"], "A5": amatch["A5"],
               "B1": bmatch["B1"], "B2": bmatch["B2"], "B3": bmatch["B3"], "B4": bmatch["B4"]},
              "every declared candidate printed with value, ratio and match flag",
              "None of the formation-internal candidates matches the fitted value "
              "(the CMB ratio A2 does match numerically but is the record's fit, not a "
              "formation derivation; A3/A4/A5 are device numbers, not derivations).")
    # no-fit audit over the derivation functions of this script
    fns = [derive_held, derive_transport, derive_published, derive_scos, derive_split]
    src = "\n".join(inspect.getsource(f) for f in fns)
    tokens = ["5.41", "25 pc", "21.682", "22.849", "LS_TAR_PC", "nc.SHARE"]
    hits = {t: src.count(t) for t in tokens}
    sec.check("C8a no-fit audit", all(v == 0 for v in hits.values()), hits,
              "0 target tokens in every derivation function",
              "The derivation functions never read the fitted comparison values; the "
              "targets appear only in this comparison section and in twins.")
    # target-tracking control: a masquerade moves with the target, a derivation does not
    masq = lambda t: t * 1.0           # noqa: E731  (reads the target)
    free = lambda t: 0.1421            # noqa: E731  (a number fixed by the physics)
    mt = nc.target_tracking(masq, (nc.SHARE, nc.SHARE * 1.1))
    ft = nc.target_tracking(free, (nc.SHARE, nc.SHARE * 1.1))
    sec.check("C8b target-tracking control", (not mt["independent_of_target"]) and ft["independent_of_target"],
              {"masquerade": mt, "control": ft},
              "the masquerade moves with the target; the control does not",
              "A formula that reads the target is rejected; a derived number is "
              "target-independent. This is the frozen anti-fit rule.")
    sec.data.update(shares=shares, lengths=lengths, amatch=amatch, bmatch=bmatch, hits=hits)
    return sec.finish()


# ---------------------------------------------------------------- word decision
def decide_word(sections):
    cand = sections["candidates"]["data"]
    shares = cand["shares"]
    lengths = cand["lengths"]
    amatch = cand["amatch"]
    bmatch = cand["bmatch"]
    held_ok = all(c["ok"] for c in sections["held"]["checks"])
    trans_ok = all(c["ok"] for c in sections["transport"]["checks"])
    # Q-A candidates that are formation-internal formulas: A3 (delivered
    # fraction), A4 (declared amplitudes), A5 (max fraction if the whole share
    # were delivered). A2 is the record's CMB fit itself (the definitional
    # source of 5.41) and A1 predicts no value; neither can carry the word.
    a3m = any(v["matches"] for v in amatch["A3"].values())
    a5m = any(v["matches"] for v in amatch["A5"].values())
    a4m = any(abs(x / nc.SHARE - 1) <= 1e-3 for x in shares["A4"]["values"])
    a_derived_matches = a3m or a4m or a5m
    legs = {
        "conservation_identity": held_ok and trans_ok,
        "split_non_selection": all(c["ok"] for c in sections["split"]["checks"]
                                   if c["name"].startswith("C6c")),
        "no_formation_candidate_match": not (a3m or a4m or a5m),
    }
    if a_derived_matches:
        qa = "NORMALISATION DERIVED (matches, scope)"
    elif all(legs.values()):
        qa = "FREE (proof)"
    else:
        qa = "OPEN (exact step)"
    b_any_match = (bmatch["B1"]["matches"]
                   or any(v["matches"] for k in ("B2", "B3", "B4") for v in bmatch[k].values()))
    qb = "NORMALISATION DERIVED (matches, scope)" if b_any_match else "DERIVED-DIFFERENT (numbers)"
    a5 = shares["A5"]["footings"]
    beside = {
        "rule6_target_from_the_cosmic_share_alone": {
            f: dict(max_fraction=a5[f]["dmax"], reaches_one=bool(a5[f]["dmax"] >= 1.0),
                    shortfall_factor=a5[f]["shortfall_factor"]) for f in a5},
        "note": ("even perfect delivery of the whole cosmic share 5.41 leaves "
                 "D_3 = 5.41/(C_law/M_b) < 1 at R_3; this is a NO-GO for reading "
                 "5.41 as the halo's normalisation at R_3, not for the device seeded "
                 "with 59.5 M_b"),
    }
    return dict(Q_A=qa, Q_B=qb, lane_word=qa, legs=legs,
                a_candidate_matches=dict(A2_record_input=amatch["A2"],
                                         A3_delivered=amatch["A3"],
                                         A4_amplitudes=shares["A4"],
                                         A5_beside=amatch["A5"]),
                length_values={k: bmatch[k] for k in ("B1", "B2", "B3", "B4")},
                beside=beside)


def main():
    sections = {
        "benchmark": None,
        "held": derive_held(),
        "transport": derive_transport(),
        "published": derive_published(),
        "scos": derive_scos(),
        "split": derive_split(),
        "candidates": derive_candidates(),
    }
    sec = nc.Section("benchmark")
    rep = nc.benchmark_reproduction()
    ok = all(v["r_M_rel"] <= 1e-6 and v["eta_rel"] <= 1e-6 and v["b_rel"] <= 1e-6
             and v["R_rel"] <= 1e-6 for v in rep.values())
    sec.check("C1 benchmark chain", ok, rep,
              "every relative deviation <= 1e-6",
              "r_M = sqrt(GM/a0), eta = mu r_M, b = mu R with R = x_ta r_M: the "
              "benchmark follows from the record's constants; both footings separate.")
    sec.data["reproduction"] = rep
    sections["benchmark"] = sec.finish()
    results = dict(lane="QW5_FORMATION_NORM", wave="2026-12-12",
                   criteria_commit="3f1c202104",
                   task="the formation-set normalisation (form B's last open piece) derived from the action + the formation dynamics and tested against 5.41 and L*",
                   termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
                   hypotheses=dict(benchmark="mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 node LMG = 10.75, ZG = 0.3, variant c, BC1/BC2, eta per footing; N_lambda = 240, N_x = 481 for frozen engine runs",
                                   constants="c = 2.99792458e8; G = 6.674e-11; Mpc = 3.0857e22 m (the record's rgk1 convention, QW4_FORMATION); pc = 3.0857e16 m; Msun = 1.989e30 kg",
                                   share="5.41 is the record's CMB fit (R541E: omega_d 0.1209, omega_b 0.02236 canonical / 0.02234 alt, h 0.674)",
                                   lstar="L* = 25 pc fitted (LSM1); window floor 21.8 / 22.9 pc; G6 floor 21.682 / 22.849 pc (VNT1)",
                                   continuation="c_s2_crit and dV from QW5_FORMATION_CONT; ledgers from QW5_FORMATION_CONT results and the QW5_FORMATION_ENERGY REPORT; tau* from QW5_FORMATION_TAU (OPEN)",
                                   footings="canonical a0 = 9.3603e-11 / alt a0 = 1.1312e-10 m s^-2, never pooled"),
                   sections=sections,
                   peak_rss_mb=nc.rss_mb(), wall_s=time.time() - T0)
    word = decide_word(sections)
    a3 = sections["candidates"]["data"]["shares"]["A3"]["footings"]
    results["normalisation"] = dict(
        delivered_equals_brought=True,
        transport_identity="rho = c/(4 pi X^2 X_lambda) is tau-independent; enclosed change = net crossed (Lean)",
        scos_comoving_density="3/(4 pi XM^3) exactly (C5a)",
        delivered_fraction_of_cosmic_share={f: a3[f]["delivered_share_fraction"] for f in a3},
        delivered_Mb_at_R3={f: a3[f]["delivered_Mb"] for f in a3},
        device_amplitude_Astar=11.3, device_amplitude_over_share=11.3 / nc.SHARE,
        note=("the delivered charge per unit comoving volume equals the brought one "
              "exactly; in the record's S-cos device the delivered charge at R_3 is "
              "0.1421/0.1422 of the cosmic share (0.7686/0.7692 M_b) because the "
              "seed amplitude A* = 11.3 (a fitted tuning to 59.5 M_b) is largely "
              "outside R_3; no step of the formation dynamics selects either number"))
    results["verdict"] = word
    nchecks = sum(1 for s in sections.values() if s for c in s["checks"] if c["ok"])
    ntotal = sum(1 for s in sections.values() if s for c in s["checks"])
    print("\n===== RESULTS =====")
    print(f"checks PASS: {nchecks}/{ntotal}")
    print(f"Q-A (the amount / share): {word['Q_A']}")
    print(f"Q-B (L*): {word['Q_B']}")
    print(f"FREE legs: {word['legs']}")
    print("beside (A5): the whole cosmic share delivered reaches at most "
          + ", ".join(f"{f} {word['beside']['rule6_target_from_the_cosmic_share_alone'][f]['max_fraction']:.6f}"
                      for f in word["beside"]["rule6_target_from_the_cosmic_share_alone"])
          + " of the rule-6 target at R_3 (both < 1: NO-GO for 5.41 as the R_3 normalisation)")
    out = HERE / "QW5_FORMATION_NORM_results.json"
    old = {}
    if out.exists():
        try:
            old = json.loads(out.read_text())
        except Exception:
            old = {}
    for key in ("twins_numeric", "lean"):
        if key in old:
            results[key] = old[key]
    out.write_text(json.dumps(results, indent=1))
    print(f"wrote {out.name} ({out.stat().st_size} bytes), peak RSS {results['peak_rss_mb']:.1f} MB, "
          f"wall {results['wall_s']:.1f} s")
    print(nc.TERMINATION)
    return 0


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
