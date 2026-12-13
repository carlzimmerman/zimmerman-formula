#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 4: the absence statement and the lane word
(FROZEN_CRITERIA.md sections 7 and 8).

Reads, never re-types:
  se_candidates_checked.json   the admissibility table (verdicts computed there)
  se_label.json                the registered label and the precision algebra

Prints the lane word (PASS / FAILS / NO-DATA) computed from the admissible set, the exact absence
statement (what datum, from where, at what precision), the record's nearest numbers, and the
beside-lines that do not move (like-for-like, gate word).

Quotes the governing and the physical records verbatim; a quote that is not found is a HALT.
Writes se_absence.json and se_absence.out.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

QUOTES = {
    "D13_B": ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
              "outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3 clusters from a survey other than KiDS-1000 or a deeper KiDS release (for example KiDS-Legacy, DES Y6, HSC, Euclid). Produced by those survey teams. Whether such a profile is public: UNKNOWN WITHOUT A FETCH."),
    "D13_B_PROFILE": ("closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
                      "ZN4's G-OUT-M3 Z, the frozen grader with only the shear profile and its covariance replaced; line |Z| <= 2 in both h cells. PASSES if |Z| <= 2 in both cells, else FAILS."),
    "KLC1_NOT_INDEP": ("closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/KLC1_CRITERIA.md",
                       "It is a deeper release, not an independent survey."),
    "KLC1_NONE_ON_DISK": ("closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/KLC1_CRITERIA.md",
                          "A DES, HSC or Euclid profile would be the independent check; none is on disk."),
    "RT20_PHYS": ("closure_2026_11_19/RT20_red_team_outer_cluster_shear/RESULT.md",
                  "Its 2.06-3 Mpc bin is 39.2 +- 3.8 M_sun/pc^2 (h 0.672). Form B gives 22.6 there, which is the +0.239 dex need."),
    "ESH1_SAMPLE": ("closure_2026_11_19/ESH1_erass1_independent_shear_outer/RESULT.md",
                    "41 of the 63 lie in the record's M3 MGAS500 range"),
    "ESH1_STAT": ("closure_2026_11_19/ESH1_erass1_independent_shear_outer/RESULT.md",
                  "The observable is the stacked reduced-shear Delta Sigma_+, with r in h70^-1 Mpc."),
    "OCS1R_ACT": ("closure_2026_11_19/OCS1R_blind_independent_outer_shear/RESULT.md",
                  "ACT has no published cluster list."),
    "HSB1_LFL": ("closure_2026_12_08/HSB1_hydrostatic_bias_g13a/RESULT.md",
                 "G13a like for like at the measured hydrostatic bias reads CANNOT BE DECIDED WITH DATA IN HAND on both footings"),
    "SHEET_ROW": ("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md",
                  "| G13a | outer cluster shear (row 20) | **FAILS / FAILS**"),
}


def norm(s):
    return re.sub(r"\s+", " ", s).strip()


def check_quotes():
    miss = []
    cache = {}
    for k, (f, q) in QUOTES.items():
        if f not in cache:
            cache[f] = norm(open(os.path.join(REPO, f), encoding="utf8", errors="replace").read())
        if norm(q) not in cache[f]:
            miss.append((k, f))
    return miss


def main():
    miss = check_quotes()
    if miss:
        L = ["QW9_G13A_SHEAR_READING: absence statement HALT -- quote(s) not found"]
        for k, f in miss:
            L.append("  %-18s %s" % (k, f))
        open(os.path.join(HERE, "se_absence.out"), "w").write("\n".join(L) + "\n")
        print("\n".join(L))
        return 2

    C = json.load(open(os.path.join(HERE, "se_candidates_checked.json")))
    LAB = json.load(open(os.path.join(HERE, "se_label.json")))

    adm = [c for c in C["candidates"] if c["verdict"] == "ADMISSIBLE"]
    adm_nocells = [c["id"] for c in adm if "cells" not in c]
    adm_pass = [c["id"] for c in adm
                if any(LAB["words"].get(c["id"] + "|" + f) == "PASSES" for f in ("canonical", "alt"))]
    if adm_nocells:
        at_note = ("ADMISSIBLE WITHOUT CELLS: " + ", ".join(adm_nocells) +
                   " -- impossible under A4; reported, word not claimed")
        word = "NOT EVALUABLE"
    elif adm_pass:
        word, at_note = "PASS", "candidate(s) %s read PASSES" % ", ".join(adm_pass)
    elif adm:
        word, at_note = "FAILS", "admissible set %s, none reads PASSES" % ", ".join(c["id"] for c in adm)
    else:
        word, at_note = "NO-DATA", "no candidate passes A1a/A1b/A2a/A2b/A3/A4/A5"

    A = LAB["algebra"]
    kc, ka = A["KIDS1000_ZN4|canonical"], A["LEGACY_KLC1|canonical"]
    la, lalt = A["LEGACY_KLC1|canonical"], A["LEGACY_KLC1|alt"]
    el = A["HSC_ESH1_level|canonical|0.034"]

    # a 3-sigma decision either way, in band units: meas - pred = 2 * s_star, so s <= 2*s_star/3
    s_decide = {}
    for h in ("h0672", "h0686"):
        # meas - pred = 2 * s_star ; a 3-sigma separation needs s <= (meas - pred)/3
        s_decide[h] = (2.0 * kc[h]["s_star"]) / 3.0

    RT20 = {"DeltaSigma_data": 39.2, "DeltaSigma_err": 3.8, "DeltaSigma_formB": 22.6}
    RT20["pass_edge"] = RT20["DeltaSigma_formB"] + 2.0 * RT20["DeltaSigma_err"]
    RT20["s_needed"] = (RT20["DeltaSigma_data"] - RT20["DeltaSigma_formB"]) / 2.0
    RT20["gap_sigma"] = (RT20["DeltaSigma_data"] - RT20["DeltaSigma_formB"]) / RT20["DeltaSigma_err"]
    RT20["shortfall_sigma"] = RT20["gap_sigma"] - 2.0

    R = {
        "lane_word": word,
        "word_basis": at_note,
        "admissible": [c["id"] for c in adm],
        "candidates_graded": len(C["candidates"]),
        "label_on_record_inputs": {
            "KIDS1000_ZN4": {f: LAB["words"]["KIDS1000_ZN4|" + f] for f in ("canonical", "alt")},
            "LEGACY_KLC1": {f: LAB["words"]["LEGACY_KLC1|" + f] for f in ("canonical", "alt")},
        },
        "label_cells": {n: {f: {h: LAB["cells"][n][f][h]["Z"] for h in ("h0672", "h0686")}
                            for f in ("canonical", "alt")}
                        for n in ("KIDS1000_ZN4", "LEGACY_KLC1")},
        "absence": {
            "datum": QUOTES["D13_B"][1],
            "datum_source": "PREREG_OPEN_ROWS.md section 1(a) D13-B (adopted 2026-12-09b)",
            "grader_form": QUOTES["D13_B_PROFILE"][1],
            "precision_band_units": {
                "A_star_2sigma": {h: kc[h]["A_star"] for h in ("h0672", "h0686")},
                "r_star_over_pred": {h: kc[h]["r_star"] for h in ("h0672", "h0686")},
                "r_measured": {h: kc[h]["r"] for h in ("h0672", "h0686")},
                "frac_below_measured": {h: kc[h]["frac_below_measured"] for h in ("h0672", "h0686")},
                "s_star_2sigma": {h: kc[h]["s_star"] for h in ("h0672", "h0686")},
                "s_factor": {h: kc[h]["s_factor"] for h in ("h0672", "h0686")},
                "s_decide_3sigma": s_decide,
                "today_s": {h: kc[h]["s_star"] / kc[h]["s_factor"] for h in ("h0672", "h0686")},
                "shortfall_sigma": {h: kc[h]["shortfall_sigma"] for h in ("h0672", "h0686")},
                "legacy_canonical": {h: la[h] for h in ("h0672", "h0686")},
                "legacy_alt": {h: lalt[h] for h in ("h0672", "h0686")},
            },
            "precision_physical_bin7": RT20,
            "precision_independent_own_statistic": {h: el[h] for h in ("h0672", "h0686")},
        },
        "record_nearest": {
            "KLC1_legacy_cells": {f: {h: LAB["cells"]["LEGACY_KLC1"][f][h]["Z"] for h in ("h0672", "h0686")}
                                  for f in ("canonical", "alt")},
            "ESH1_level_cells": LAB["independent"]["HSC_ESH1"]["cells"],
            "ESH1_labels": {"level": LAB["independent"]["HSC_ESH1"]["label_level_by_rule"],
                            "shape": LAB["independent"]["HSC_ESH1"]["label_shape_by_rule"]},
            "OCS1R_Z_out": {ds: LAB["independent"]["OCS1R"][ds]["Z_out"] for ds in ("Planck", "ACT")},
        },
        "beside": {
            "like_for_like": "CANNOT BE DECIDED",
            "gate_word": "FAILS (unchanged)",
            "sheet_row": "FAILS / FAILS",
        },
    }

    L = []
    L.append("QW9_G13A_SHEAR_READING: the absence statement and the lane word")
    L.append("")
    L.append("LANE WORD: %s" % word)
    L.append("  basis: %s" % at_note)
    L.append("  admissible set: %s" % (", ".join(R["admissible"]) if adm else "empty"))
    L.append("  candidates graded: %d (se_candidates.out)" % len(C["candidates"]))
    L.append("")
    L.append("THE LABEL ON THE RECORD'S GRADER-COMPATIBLE INPUTS (registered definition, f* 0.034):")
    for n in ("KIDS1000_ZN4", "LEGACY_KLC1"):
        for f in ("canonical", "alt"):
            c = R["label_cells"][n][f]
            L.append("  %-13s %-9s h0672 Z %+9.6f  h0686 Z %+9.6f  -> %s"
                     % (n, f, c["h0672"], c["h0686"], R["label_on_record_inputs"][n][f]))
    L.append("")
    L.append("THE ABSENCE STATEMENT -- WHAT DATUM:")
    L.append("  " + QUOTES["D13_B"][1])
    L.append("  (PREREG_OPEN_ROWS.md section 1(a) D13-B, adopted 2026-12-09b)")
    L.append("  grader form it must take: " + QUOTES["D13_B_PROFILE"][1])
    L.append("")
    L.append("-- WHERE FROM: a survey other than KiDS-1000 (DES Y3/Y6, HSC-Y3, Euclid), or a deeper")
    L.append("   KiDS release PRODUCED BY THAT SURVEY'S TEAM. On disk the record holds exactly two shear")
    L.append("   catalogues, both KiDS: KiDS-1000 and KiDS-Legacy (se_scan.out). No DES, HSC or Euclid")
    L.append("   cluster-shear catalogue is on disk, and no survey-team outer-shear profile for these")
    L.append("   clusters is on the record: KLC1 says it itself (\"%s\")." % QUOTES["KLC1_NONE_ON_DISK"][1])
    L.append("")
    L.append("-- AT WHAT PRECISION (grader band units, per h cell; the datum must place |Z| on one side of 2):")
    for h in ("h0672", "h0686"):
        p = R["absence"]["precision_band_units"]
        L.append("  %s: today's KiDS-1000 amplitude r = A/pred = %.6f, s = %.6f (Z %.3f)" %
                 (h, p["r_measured"][h], p["today_s"][h], kc[h]["shortfall_sigma"] + 2.0))
        L.append("        a PASS needs A <= pred + 2s = %.6f, i.e. r <= %.6f (%.2f%% below today's r),"
                 % (p["A_star_2sigma"][h], p["r_star_over_pred"][h],
                    100.0 * p["frac_below_measured"][h]))
        L.append("        or, at today's amplitude, an error s >= %.6f (%.3fx today's s);"
                 % (p["s_star_2sigma"][h], p["s_factor"][h]))
        L.append("        a 3-sigma DECISION either way needs s <= %.6f (today's s already meets it);"
                 % p["s_decide_3sigma"][h])
        L.append("        more precision alone cannot pass the row: Z grows with 1/s, so a PASS needs")
        L.append("        a LOWER central amplitude, not a better error.")
    L.append("  Same algebra on the only D13-B-by-name run (KiDS-Legacy, canonical):")
    for h in ("h0672", "h0686"):
        v = la[h]
        L.append("    %s: r %.6f -> a PASS needs r <= %.6f (%.2f%% below); s* = %.6f (%.3fx); shortfall %.3f sigma"
                 % (h, v["r"], v["r_star"], 100.0 * v["frac_below_measured"], v["s_star"],
                    v["s_factor"], v["shortfall_sigma"]))
    L.append("  Physical object (RT20, bin 2.06-3 Mpc, h 0.672): data %0.1f +- %0.1f, form B %0.1f"
             % (RT20["DeltaSigma_data"], RT20["DeltaSigma_err"], RT20["DeltaSigma_formB"]))
    L.append("    -> a PASS needs the bin at or below %.1f Msun/pc^2 at today's error, or an error"
             % RT20["pass_edge"])
    L.append("       of at least %.1f; the gap is %.2f sigma, shortfall %.2f sigma."
             % (RT20["s_needed"], RT20["gap_sigma"], RT20["shortfall_sigma"]))
    L.append("")
    L.append("WHAT THE RECORD HOLDS INSTEAD (each in its own statistic; none admissible):")
    nc = R["record_nearest"]["KLC1_legacy_cells"]
    L.append("  * KiDS-Legacy (KLC1): the deeper release of the same survey, produced by the record's own")
    L.append("    chain; A2b fails. It reads FAILS at %+.3f / %+.3f (canonical), %+.3f / %+.3f (alt)."
             % (nc["canonical"]["h0672"], nc["canonical"]["h0686"],
                nc["alt"]["h0672"], nc["alt"]["h0686"]))
    L.append("  * HSC-SSP (ESH1, Okabe et al. 2025): independent, same population, 63 clusters of which")
    L.append("    41 are in M3's gas range - not the 109-cluster sample; different bands; diagonal errors.")
    L.append("    The data sit +%.3f / +%.3f dex ABOVE form B at 2-3 Mpc (Z_L %+.3f / %+.3f): FAILS, its own cells."
             % (el["h0672"]["L"], el["h0686"]["L"], el["h0672"]["shortfall_sigma"] + 2.0,
                el["h0686"]["shortfall_sigma"] + 2.0))
    L.append("    Its shape reads +%.3f +- %.3f dex: PASSES. So the independent survey agrees that form B's"
             % (LAB["independent"]["HSC_ESH1"]["cells"]["canonical|0.034"]["h0672"]["A"]["v"],
                LAB["independent"]["HSC_ESH1"]["cells"]["canonical|0.034"]["h0672"]["A"]["s"]))
    L.append("    AMPLITUDE is too low at these radii - it cannot lift the row toward the line.")
    L.append("  * Planck x HSC-Y3 and ACT x HSC-Y3 (OCS1R): independent, but Planck/ACT clusters, dex")
    L.append("    levels at 2-3 Mpc; Z_out per cell %s (Planck) and %s (ACT)."
             % (" ".join("%s %+.2f" % (k, v) for k, v in sorted(R["record_nearest"]["OCS1R_Z_out"]["Planck"].items())),
                " ".join("%s %+.2f" % (k, v) for k, v in sorted(R["record_nearest"]["OCS1R_Z_out"]["ACT"].items()))))
    L.append("  * CAG4 (blind, same data as ESH1): eRASS1 clusters on HSC-SSP, form B graded blind; its")
    L.append("    frozen word is NOT EVALUABLE (K2 missed by 0.003 dex) and its read is STILL FAILS on both")
    L.append("    levels (+11.0 IN, +7.6 OUT) and PASSES on shape. 63 clusters, own bands: not D13-B.")
    L.append("  * DES Y3 (Grandis et al. 2024): raw |g_t| only, no errors: NOT EVALUABLE; not admitted.")
    L.append("  * CAG2 (LoCuSS/CCCP/CLASH/XXL x HSC): form B PASSES the per-cluster lensing mass ratio on")
    L.append("    massive gas-rich clusters (+0.004 to +0.029 +- 0.011) and is undecided on XXL x HSC; a")
    L.append("    different sample and aperture statistic, so it neither meets D13-B nor contradicts it.")
    L.append("  * SPL1 (AMICO x KiDS-DR3): the one PASSING shape statistic in the record (r +0.029, Z +0.95)")
    L.append("    is on other clusters; AMICO x KiDS-1000 and DES Y1 redMaPPer read STILL FAILS (Z +3, +4).")
    L.append("")
    L.append("BESIDE-LINES, UNMOVED:")
    L.append("  * like-for-like: %s (%s)" % (R["beside"]["like_for_like"], QUOTES["HSB1_LFL"][1]))
    L.append("  * gate word: %s; the sheet row reads %s" % (R["beside"]["gate_word"], R["beside"]["sheet_row"]))
    L.append("")
    L.append("So the row cannot close on existing data: no admissible D13-B measurement exists; the only")
    L.append("D13-B-by-name run reads FAILS at 3.38-3.66; the row's own stack reads FAILS at 4.07-4.41; and")
    L.append("the independent HSC measurement of the same population reads FAILS at 6.6-7.1 sigma in the")
    L.append("same direction. The independent stacks on OTHER clusters do not all point the same way")
    L.append("(Planck x HSC-Y3 has form B above the data at 1.9-2.2 sigma), and none of them is D13-B.")
    out = "\n".join(L) + "\n"
    open(os.path.join(HERE, "se_absence.out"), "w").write(out)
    json.dump(R, open(os.path.join(HERE, "se_absence.json"), "w"), indent=1, sort_keys=True)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
