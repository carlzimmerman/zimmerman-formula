#!/usr/bin/env python3
"""QW5_ACTION_TERM -- the numeric test at R_3, from committed record files only.

Reads (repo-relative):
  qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5_G11A_WITNESS_results.json
  qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5GW_FLUX.json
  qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/QW5GW_MEMBER.json
  qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/QW5_G0B_POST_results.json
  qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/QW5_FORMATION_NORM_results.json
  qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT/TAU_DEFECT_results.json  (tau*, if present)

Nothing here is a new measurement: every input is a stored number, and every derived number
is arithmetic on stored numbers with the formula printed beside it.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/targets.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import math
import os
import re

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

G_SI = 6.67430e-11
MSUN = 1.98892e30
KPC = 3.0856775814913673e19
MPC = 1.0e3 * KPC
GYR = 1.0e9 * 365.25 * 24.0 * 3600.0
SHARE = 5.41

W11 = "qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/"
WGP = "qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/"
WGN = "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/"
WTD = "qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT/"

LINES = []


def say(*a):
    s = " ".join(str(t) for t in a)
    LINES.append(s)
    print(s)


def load(p):
    with open(p) as fh:
        return json.load(fh)


def rel(a, b):
    return abs(a - b) / abs(b) if b else float("inf")


def main():
    j11 = load(W11 + "QW5_G11A_WITNESS_results.json")
    jfx = load(W11 + "QW5GW_FLUX.json")
    jmem = load(W11 + "QW5GW_MEMBER.json")
    jpost = load(WGP + "QW5_G0B_POST_results.json")
    jnorm = load(WGN + "QW5_FORMATION_NORM_results.json")

    OUT = {"lane": "QW5_ACTION_TERM", "wave": "2026-12-12", "terminal_line": TERM}

    say("=" * 78)
    say("0 -- inputs, with provenance (every number below is arithmetic on these)")
    say("=" * 78)
    Mb = j11["constants"]["M_b_Msun"]
    a0 = j11["constants"]["a0"]
    say("M_b                 = %.10e M_sun   [%s constants.M_b_Msun]" % (Mb, W11))
    say("a0 canonical / alt  = %.4e / %.4e m s^-2  [%s constants.a0]" % (a0["canonical"], a0["alt"], W11))
    say("share X             = %.2f  [%s X]" % (jpost["X"], WGP))
    say("Q_req (K2)          = %.6e can / %.6e alt M_sun  [%s pairs.K2]" %
        (j11["pairs"]["K2"]["canonical"]["Q_req_R3_Msun"], j11["pairs"]["K2"]["alt"]["Q_req_R3_Msun"], W11))

    # R3 from the C5 witness string of the same lane's JSON ("R3 86.53 kpc")
    sR3 = j11["witnesses"]["C5"]
    m = re.search(r"R3\s+([0-9.]+)\s*kpc", sR3)
    R3_kpc = float(m.group(1)) if m else float("nan")
    say("R_3 (device)        = %.2f kpc   [%s witnesses.C5: %r]" % (R3_kpc, W11, sR3))

    # r_M from FORMATION_NORM's own benchmark chain (computed there as sqrt(GM/a0))
    rm = {}
    for foot in ("canonical", "alt"):
        rm[foot] = jnorm["sections"]["benchmark"]["checks"][0]["measured"][foot]["r_M_computed"]
        say("r_M %-10s    = %.6e m   [%s sections.benchmark C1]" % (foot, rm[foot], WGN))

    OUT["inputs"] = {
        "M_b_Msun": Mb, "a0": a0, "share_X": SHARE,
        "Q_req_K2_Msun": {f: j11["pairs"]["K2"][f]["Q_req_R3_Msun"] for f in ("canonical", "alt")},
        "R3_kpc": R3_kpc,
        "r_M_m": rm,
        "sources": [W11 + "QW5_G11A_WITNESS_results.json", W11 + "QW5GW_FLUX.json",
                    W11 + "QW5GW_MEMBER.json", WGP + "QW5_G0B_POST_results.json",
                    WGN + "QW5_FORMATION_NORM_results.json"],
    }

    # ---------------------------------------------------------------- targets
    say()
    say("=" * 78)
    say("1 -- the demand: Q_req = (C_law/M_b - 5.41) M_b, recomputed and compared")
    say("=" * 78)
    tgt = {}
    for foot in ("canonical", "alt"):
        Cmb = j11["pairs"]["K2"][foot]["C_law_R3"]
        Cmb_prec = jpost["bench"]["B"][foot]["C_over_Mb"]
        Qreq = (Cmb - SHARE) * Mb
        Qreq_prec = (Cmb_prec - SHARE) * Mb
        stored = j11["pairs"]["K2"][foot]["Q_req_R3_Msun"]
        sayshare = SHARE / Cmb
        charitable = 1.0 - SHARE / Cmb
        tgt[foot] = {
            "C_law_over_Mb": Cmb, "C_law_over_Mb_precise": Cmb_prec,
            "Q_req_Msun": Qreq, "Q_req_Mb": Qreq / Mb,
            "Q_req_stored_Msun": stored,
            "rel_vs_stored": rel(Qreq, stored),
            "rel_vs_precise": rel(Qreq, Qreq_prec),
            "frozen_ceiling_share_over_Claw": sayshare,
            "charitable_target": charitable,
            "charitable_stored": jpost["bench"]["B"][foot]["required_once"],
            "rel_charitable": rel(charitable, jpost["bench"]["B"][foot]["required_once"]),
            "share_over_Qreq": SHARE * Mb / Qreq,
        }
        say("%-10s C_law/M_b %.6f (precise %.9f)" % (foot, Cmb, Cmb_prec))
        say("           Q_req = (%.6f - 5.41) * %.6e = %.6e M_sun = %.6f M_b" %
            (Cmb, Mb, Qreq, Qreq / Mb))
        say("           stored %.6e, rel dev %.2e ; precise-form rel dev %.2e" %
            (stored, tgt[foot]["rel_vs_stored"], tgt[foot]["rel_vs_precise"]))
        say("           frozen-target ceiling 5.41/(C_law/M_b) = %.6f  (needs D_3 >= 1)" % sayshare)
        say("           charitable target 1 - 5.41/(C_law/M_b) = %.6f (stored %.6f, rel %.1e)" %
            (charitable, tgt[foot]["charitable_stored"], tgt[foot]["rel_charitable"]))
        say("           whole share / Q_req = %.6f M_b / M_b" % tgt[foot]["share_over_Qreq"])
    OUT["targets"] = tgt

    # ---------------------------------------------------------------- delivery
    say()
    say("=" * 78)
    say("2 -- what the existing action delivers at R_3, and the in-principle ceilings")
    say("=" * 78)
    deliv = {}
    for foot in ("canonical", "alt"):
        C = jfx["C6"]["c|" + foot]
        d = {}
        d["device_delivered_Mb"] = C["device_delivered_Mb"]
        d["device_delivered_over_Qreq"] = C["device_delivered_over_Qreq"]
        d["shortfall_factor"] = tgt[foot]["Q_req_Mb"] / C["device_delivered_Mb"]
        d["D_fold_device"] = C["D_fold_device"]
        d["D_bar"] = C["D_bar"]
        d["D_phase_max"] = C["D_phase_max"]
        d["fold_half_Mb"] = C["dQ_half_Mb"]
        d["fold_half_over_Qreq"] = C["half_over_Qreq"]
        d["fold_bound_over_Qreq"] = C["half_over_Qreq"]
        # the *measured* fold delivery: D_fold (device) x C_law(R_fold), M_b units.
        # C_law_fold is the lane's own JSON value; its REPORT table prints 0.104806 can
        # (vs 0.106198 here) -- a 1.3% foreign-lane inconsistency, departure D5.
        d["C_law_fold_over_Mb"] = j11["pairs"]["K2"][foot]["C_law_fold"]
        d["fold_measured_Mb"] = C["D_fold_device"] * j11["pairs"]["K2"][foot]["C_law_fold"]
        d["fold_measured_over_Qreq"] = d["fold_measured_Mb"] / tgt[foot]["Q_req_Mb"]
        d["closed_loop_rel"] = C["closed_loop_rel"]
        d["Q_member_max_Mb"] = C["Q_member_max_Mb"]
        d["Rf_min_kpc"] = C["Rf_min_kpc"]
        d["Rf_max_kpc"] = C["Rf_max_kpc"]
        deliv[foot] = d
        say("%-10s device at R_3        %.6f M_b = %.6f Q_req -> short by %.4fx" %
            (foot, d["device_delivered_Mb"], d["device_delivered_over_Qreq"], d["shortfall_factor"]))
        say("           frozen D_3 = %.6f vs 1 ; charitable %.6f vs %.6f" %
            (jpost["d3_frozen"][foot], d["D_bar"], tgt[foot]["charitable_target"]))
        say("           fold: one-sided bound %.6f M_b = %.6f Q_req ; measured %.6f M_b (%.6f Q_req)" %
            (d["fold_half_Mb"], d["fold_bound_over_Qreq"], d["fold_measured_Mb"],
             d["fold_measured_over_Qreq"]))
        say("           (measured = D_fold %.6f x C_law(R_fold)/M_b %.6f ; the lane's REPORT table prints "
            "0.104806 can / 2.356269 alt, its JSON carries this -- D5)" %
            (d["D_fold_device"], d["C_law_fold_over_Mb"]))
        say("           fold excursion Rf %.4f .. %.4f kpc ; closed-cycle net %.3e (relative)" %
            (d["Rf_min_kpc"], d["Rf_max_kpc"], d["closed_loop_rel"]))
        say("           D_fold (device) %.6f ; D_bar %.6f ; D_phase_max %.6f" %
            (d["D_fold_device"], d["D_bar"], d["D_phase_max"]))
    OUT["delivery"] = deliv

    # ---------------------------------------------------------------- donor
    say()
    say("=" * 78)
    say("3 -- the donor debit and the phantom count")
    say("=" * 78)
    donor = {}
    for foot in ("canonical", "alt"):
        K3 = j11["pairs"]["K3"][foot]
        mem = jmem["C3"]["c|" + foot]
        donor[foot] = {
            "debit_Mb": K3["debit_Mb"], "donor_stock_Mb": K3["donor_stock_Mb"],
            "overdraft_Mb": K3["overdraft_Mb"], "patch_supply_Mb": jpost["supply_over_Mb"],
            "ledger_residual_Mb": mem["residual_Mb"], "counted_once": mem["counted_once"],
            "C_don": mem["c_don"],
            "patch_supply_over_Qreq": jpost["supply_over_Mb"] / tgt[foot]["Q_req_Mb"],
        }
        say("%-10s debit %.6f M_b ; record-layout donor stock %.6f M_b ; overdraft %.6f M_b" %
            (foot, K3["debit_Mb"], K3["donor_stock_Mb"], K3["overdraft_Mb"]))
        say("           device patch supply %.2f M_b = %.2f Q_req ; ledger residual %.2e M_b ; counted once %s" %
            (jpost["supply_over_Mb"], donor[foot]["patch_supply_over_Qreq"],
             mem["residual_Mb"], mem["counted_once"]))
    OUT["donor"] = donor

    # ---------------------------------------------------------------- channel table
    say()
    say("=" * 78)
    say("4 -- the channel table: every existing channel's delivered charge at R_3")
    say("=" * 78)
    table = {}
    for foot in ("canonical", "alt"):
        rows = []
        rows.append(("CH1 multiplier slot", 0.0, "0 (exact)", "n/a (no current)", "no second copy"))
        rows.append(("CH2 clock density coupling", 0.0, "0 (exact)", "n/a (no current)", "no second copy"))
        rows.append(("CH3a moving surface (material)", 0.0, "0 (exact)", "n/a", "no second copy"))
        rows.append(("CH3a moving surface (device R_3)", deliv[foot]["device_delivered_Mb"],
                     "%.6f M_b" % deliv[foot]["device_delivered_Mb"],
                     "device patch: residual %.1e M_b" % donor[foot]["ledger_residual_Mb"], "counted once"))
        rows.append(("CH3b field boundary (natural end)", 0.0, "0 (carrier flux only)", "n/a", "no second copy"))
        rows.append(("CH4 F cross term", 0.0, "0 (exact)", "n/a", "no second copy"))
        rows.append(("CH5 Xdot^2 kinetic", 0.0, "0 (exact)", "n/a", "no second copy"))
        Qreq = tgt[foot]["Q_req_Mb"]
        out = []
        for name, val, lit, don, ph in rows:
            out.append({"channel": name, "delivered_Mb": val, "literal": lit,
                        "donor": don, "phantom": ph, "fraction_of_Qreq": val / Qreq})
        table[foot] = out
        say("-- %s (Q_req = %.6f M_b)" % (foot, Qreq))
        for r in out:
            say("   %-38s %14.6f M_b  %.6f Q_req   %s" %
                (r["channel"], r["delivered_Mb"], r["fraction_of_Qreq"], r["literal"]))
        nz = [r for r in out if r["delivered_Mb"] > 0]
        say("   channels with a nonzero delivery: %d of %d" % (len(nz), len(out)))
        say("   max fraction of Q_req delivered by an existing channel: %.6f" %
            max(r["fraction_of_Qreq"] for r in out))
    OUT["channel_table"] = table

    # ---------------------------------------------------------------- ceilings
    say()
    say("=" * 78)
    say("5 -- the two ceilings: conservation (action-free) and the fold geometry")
    say("=" * 78)
    ceil = {}
    for foot in ("canonical", "alt"):
        ceil[foot] = {
            "frozen_target_ceiling": tgt[foot]["frozen_ceiling_share_over_Claw"],
            "frozen_target_excluded_by_share": tgt[foot]["frozen_ceiling_share_over_Claw"] < 1.0,
            "charitable_headroom": tgt[foot]["share_over_Qreq"],
            "charitable_allowed_by_share": tgt[foot]["share_over_Qreq"] >= 1.0,
            "fold_bound_over_Qreq": deliv[foot]["fold_bound_over_Qreq"],
            "fold_bound_below_demand": deliv[foot]["fold_bound_over_Qreq"] < 1.0,
        }
        say("%-10s frozen target needs C_law/5.41 = %.4f x the whole share -> excluded by conservation: %s" %
            (foot, 1.0 / tgt[foot]["frozen_ceiling_share_over_Claw"],
             ceil[foot]["frozen_target_excluded_by_share"]))
        say("           charitable target needs %.4f x Q_req of share -> allowed by conservation: %s" %
            (ceil[foot]["charitable_headroom"], ceil[foot]["charitable_allowed_by_share"]))
        say("           fold one-sided bound = %.6f Q_req -> below demand: %s" %
            (ceil[foot]["fold_bound_over_Qreq"], ceil[foot]["fold_bound_below_demand"]))
    OUT["ceilings"] = ceil

    # ---------------------------------------------------------------- R3 geometry, Delta p
    say()
    say("=" * 78)
    say("6 -- the geometry at R_3 and the |p| increment a delivered Q_req would make")
    say("=" * 78)
    geo = {}
    R3_m = R3_kpc * KPC
    for foot in ("canonical", "alt"):
        xR3 = R3_m / rm[foot]
        dp = tgt[foot]["Q_req_Mb"] / xR3 ** 2       # Q in M_b units, x in r_M units: p = (Q-C)/x^2
        geo[foot] = {"x_R3_in_rM": xR3, "delta_p": dp, "margin_to_1": 1.0 / dp}
        say("%-10s x_R3 = R_3/r_M = %.4f ; Delta p = Q_req/x^2 = %.6f (M_b units) ; 1/Delta p = %.2f" %
            (foot, xR3, dp, 1.0 / dp))
        say("           the record's own |p| at 0.8 x_ta is <= 7.943e-02 (QW5_CARRIER_NONHELD);")
        say("           |p| < 1 is the W domain: the increment uses %.4f of the line" % dp)
    OUT["geometry"] = geo

    # ---------------------------------------------------------------- energy and rate
    say()
    say("=" * 78)
    say("7 -- the energy the delivery must book, and the equivalent steady rate")
    say("=" * 78)
    en = {}
    # The only COMMITTED tau* values are QW5_FORMATION_TAU's edge-family limits (REPORT.md,
    # e930afd0f8, word OPEN): canonical 210.1824 +- 0.2422, alt 242.2951 +- 0.2792.  An in-flight
    # lane (QW5_TAU_DEFECT) prints the same two centres with p_def = 1, but its results file was
    # UNTRACKED when this lane read it, so it is not used as a source here (departure D9).
    tau_star = {"canonical": 210.1824, "alt": 242.2951}
    tau_hw = {"canonical": 0.2422 / 210.1824, "alt": 0.2792 / 242.2951}
    tau_src = ("QW5_FORMATION_TAU/REPORT.md (e930afd0f8): edge-family limits, word OPEN, "
               "tau* convention-dependent")
    tau_word = "OPEN (edge family only in that lane)"
    say("tau* = %.4f can / %.4f alt  [%s; relative half-width %.4f / %.4f]" %
        (tau_star["canonical"], tau_star["alt"], tau_src, tau_hw["canonical"], tau_hw["alt"]))
    for foot in ("canonical", "alt"):
        a = a0[foot]
        x_ta = (1.026156 if foot == "canonical" else 1.026252) * MPC / rm[foot]
        C_law_R3_Msun = tgt[foot]["C_law_over_Mb"] * Mb
        Mencl = C_law_R3_Msun * MSUN
        Qreq = tgt[foot]["Q_req_Msun"] * MSUN
        dE = G_SI * Mencl * Qreq * (1.0 / R3_m - 1.0 / (x_ta * rm[foot]))
        Eb = G_SI * Mencl ** 2 / R3_m
        tform = tau_star[foot] * math.sqrt(rm[foot] / a)
        rate = tgt[foot]["Q_req_Msun"] / (tform / (365.25 * 24 * 3600))
        en[foot] = {"x_ta_in_rM": x_ta, "M_enclosed_Msun": C_law_R3_Msun,
                    "delta_E_J": dE, "binding_energy_J": Eb, "delta_E_over_binding": dE / Eb,
                    "t_form_s": tform, "t_form_Gyr": tform / GYR,
                    "rate_Msun_per_yr": rate}
        say("%-10s x_ta = %.3f r_M = %.3f kpc ; M(<R_3) = %.4e M_sun" %
            (foot, x_ta, x_ta * rm[foot] / KPC, C_law_R3_Msun))
        say("           Delta E = G M(<R_3) Q_req (1/R_3 - 1/x_ta) = %.4e J = %.4f x G M^2/R_3" %
            (dE, dE / Eb))
        say("           t_form = tau* sqrt(r_M/a0) = %.4e s = %.3f Gyr ; steady rate = %.4f M_sun/yr" %
            (tform, tform / GYR, rate))
    OUT["energy"] = en
    OUT["tau_star"] = {"value": tau_star, "source": tau_src, "word": tau_word,
                       "relative_half_width": tau_hw}

    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "targets.json"), "w") as fh:
        json.dump(OUT, fh, indent=1, sort_keys=True)
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "targets.out"), "w") as fh:
        fh.write("\n".join(LINES) + "\n")
    say()
    say("wrote targets.json / targets.out")
    say(TERM)


if __name__ == "__main__":
    main()
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
