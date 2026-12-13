#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 3: the registered G13a label (FROZEN_CRITERIA.md section 6)
and the precision algebra of section 7.

Inputs (read-only, committed):
  rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json      KiDS-1000 canonical G-OUT-M3 cells
  closure_2026_12_09/KLC1_.../klc1.json                            KiDS-1000 (both footings) and KiDS-Legacy cells + variants
  closure_2026_11_19/ESH1_.../esh1_results.json                    the independent HSC-SDK... HSC-SSP level and shape cells
  closure_2026_11_19/OCS1R_.../ocs1r_results.json                  the independent Planck/ACT x HSC-Y3 level cells

Computes, per footing and per h cell,  Z = (meas - pred)/s  (bar 1e-9 against every stored Z),
reads  PASSES iff |Z| <= 2 in both h cells at f* 0.034, and prints:
  * the label of every grader-compatible input (KLC1 Legacy; the KiDS-1000 baseline);
  * KLC1's six frozen variants and the FRAGILE check;
  * the two independent measurements in their OWN statistic and cells (information only);
  * the absence algebra A* = pred + 2s, r* = A*/pred, s* = (meas - pred)/2, factor = s*/s.

Writes se_label.json and se_label.out.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
HH = ("h0672", "h0686")
BAR = 1e-9

PATHS = {
    "zn4": "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json",
    "klc1": "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json",
    "esh1": "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_results.json",
    "ocs1r": "closure_2026_11_19/OCS1R_blind_independent_outer_shear/ocs1r_results.json",
}


def word(zs):
    return "PASSES" if all(abs(zs[h]) <= 2.0 for h in HH) else "FAILS"


def algebra(meas, pred, s):
    A = pred + 2.0 * s
    return {"A_star": A, "r_star": A / pred, "r": meas / pred,
            "frac_below_measured": 1.0 - (A / pred) / (meas / pred),
            "s_star": (meas - pred) / 2.0, "s_factor": ((meas - pred) / 2.0) / s,
            "shortfall_sigma": (meas - pred) / s - 2.0}


def main():
    zn4 = json.load(open(os.path.join(REPO, PATHS["zn4"])))
    klc = json.load(open(os.path.join(REPO, PATHS["klc1"])))
    esh = json.load(open(os.path.join(REPO, PATHS["esh1"])))
    ocs = json.load(open(os.path.join(REPO, PATHS["ocs1r"])))

    R = {"bar": BAR, "cells": {}, "words": {}, "variants": {}, "independent": {},
         "algebra": {}, "checks": {}}

    # ---- the two grader-compatible inputs -------------------------------------------------
    zin = {
        "KIDS1000_ZN4": {f: {"Z": klc["primary"][f]["kids1000"]} for f in ("canonical", "alt")},
        "LEGACY_KLC1": {f: {"meas": {h: klc["primary"][f]["cells"][h]["meas"] for h in HH},
                            "pred": {h: klc["primary"][f]["cells"][h]["pred"] for h in HH},
                            "s": {h: klc["primary"][f]["cells"][h]["s"] for h in HH},
                            "Z": {h: klc["primary"][f]["cells"][h]["Z"] for h in HH}}
                        for f in ("canonical", "alt")},
    }
    # KiDS-1000 canonical cells from ZN4's own run, as the cross-check of KLC1's stored copy
    zn4c = zn4["runs"]["f* 0.034, gas +0.005"]["cells"]
    ck = {}
    for h in HH:
        c = zn4c[h]["G-OUT-M3"]
        z = (c["meas"] - c["pred"]) / c["s"]
        ck[h] = {"meas": c["meas"], "pred": c["pred"], "s": c["s"],
                 "Z_recomputed": z, "Z_stored": c["Z"], "d": abs(z - c["Z"]),
                 "d_vs_klc": abs(z - zin["KIDS1000_ZN4"]["canonical"]["Z"][h])}
    R["checks"]["K0_zn4_cells"] = ck
    R["checks"]["K0_pass"] = all(v["d"] <= BAR and v["d_vs_klc"] <= BAR for v in ck.values())

    # Legacy cells: recompute Z from meas/pred/s and compare with the stored Z
    lc = {}
    for f in ("canonical", "alt"):
        lc[f] = {}
        for h in HH:
            c = zin["LEGACY_KLC1"][f]
            z = (c["meas"][h] - c["pred"][h]) / c["s"][h]
            lc[f][h] = {"Z_recomputed": z, "Z_stored": c["Z"][h], "d": abs(z - c["Z"][h])}
    R["checks"]["K1_legacy_cells"] = lc
    R["checks"]["K1_pass"] = all(lc[f][h]["d"] <= BAR for f in lc for h in HH)

    for name, byf in zin.items():
        cells = {}
        for f in ("canonical", "alt"):
            if "meas" in byf[f]:
                c = byf[f]
                cells[f] = {h: {"meas": c["meas"][h], "pred": c["pred"][h], "s": c["s"][h],
                                "Z": (c["meas"][h] - c["pred"][h]) / c["s"][h]} for h in HH}
            else:
                cells[f] = {h: {"Z": byf[f]["Z"][h]} for h in HH}
            R["words"][name + "|" + f] = word({h: cells[f][h]["Z"] for h in HH})
        R["cells"][name] = cells
        for f in ("canonical", "alt"):
            if "meas" in cells[f][HH[0]]:
                R["algebra"][name + "|" + f] = {h: algebra(cells[f][h]["meas"], cells[f][h]["pred"],
                                                           cells[f][h]["s"]) for h in HH}
            else:
                # KiDS-1000: only Z is stored in KLC1's copy for this input; the canonical cell's
                # meas/pred/s are on the record in ZN4's run and are used for the algebra
                R["algebra_note_" + name + "_" + f] = (
                    "no meas/pred/s stored for this input/footing (Z only); algebra printed from ZN4's "
                    "canonical cells where available" if name == "KIDS1000_ZN4" else "no meas/pred/s")

    # ---- KLC1's six frozen variants (stored Z; printed beside, never used to read the word) ----
    for v, node in klc["variants"].items():
        R["variants"][v] = {f: {"Z": node[f]["Z"], "word": word(node[f]["Z"])}
                            for f in ("canonical", "alt")}

    # ---- the independent measurements, in their own statistic --------------------------------
    E = esh["HZ_combined"]["formB"]
    ec = {}
    for k, v in E.items():
        f, fs, h = k.split("|")
        ec.setdefault((f, fs), {})[("h" + h.replace(".", "")) if h != "0.672" else "h0672"] = v
    # keys are already "canonical|0.034|0.672"; build a clean dict
    ec = {}
    for k, v in E.items():
        f, fs, h = k.split("|")
        hh = "h0672" if h == "0.672" else "h0686"
        ec.setdefault((f, fs), {}).setdefault(hh, {})["L"] = {"v": v["L"]["v"], "s": v["L"]["s"],
                                                              "Z": v["L"]["Z"]}
        ec.setdefault((f, fs), {}).setdefault(hh, {})["A"] = {"v": v["A"]["v"], "s": v["A"]["s"],
                                                              "Z": v["A"]["Z"]}
    # ESH1 stores one (canonical) form B cell set; its own check says the alt profile is identical
    FOOT = [f for f in ("canonical", "alt") if (f, "0.034") in ec] or ["canonical"]
    R["independent"]["HSC_ESH1"] = {
        "statistic": "dex level L_out (2-3 Mpc) and shape A = L_out - L_anchor; own bands, own errors",
        "cells": {"|".join(k): v for k, v in ec.items()},
        "footings_stored": FOOT,
        "footing_note": ("one cell set serves both footings; ESH1 check 'footing_alt_vs_canonical_maxrel' = "
                         + str(esh.get("checks", {}).get("footing_alt_vs_canonical_maxrel"))
                         + " in esh1_results.json" if FOOT == ["canonical"] else "both footings stored"),
        "label_level_by_rule": {f: word({h: ec[(FOOT[0], "0.034")][h]["L"]["Z"] for h in HH})
                                for f in FOOT},
        "label_shape_by_rule": {f: word({h: ec[(FOOT[0], "0.034")][h]["A"]["Z"] for h in HH})
                                for f in FOOT},
        "note": "NOT a G-OUT-M3 Z: different sample, different band, diagonal errors; information only",
    }
    R["independent"]["OCS1R"] = {}
    for ds in ("Planck", "ACT"):
        node = ocs["datasets"][ds]["formB"]
        R["independent"]["OCS1R"][ds] = {
            "cells": node,
            "Z_out": {k: v["Z_out"] for k, v in node.items()},
            "note": "r_out dex amplitude at 2-3 Mpc on %s clusters x HSC-Y3; own errors; information only" % ds,
        }

    # ---- the algebra of the independent level, in its own units -------------------------------
    lev = ec[("canonical", "0.034")]
    R["algebra"]["HSC_ESH1_level|canonical|0.034"] = {
        h: {"L": lev[h]["L"]["v"], "s": lev[h]["L"]["s"],
            "L_star_2sigma": 2.0 * lev[h]["L"]["s"],
            "s_star": lev[h]["L"]["v"] / 2.0,
            "s_factor": (lev[h]["L"]["v"] / 2.0) / lev[h]["L"]["s"],
            "shortfall_sigma": lev[h]["L"]["Z"] - 2.0} for h in HH}

    # ---- print --------------------------------------------------------------------------------
    L = []
    L.append("QW9_G13A_SHEAR_READING: the registered G13a label (FROZEN_CRITERIA.md section 6)")
    L.append("Z = (meas - pred)/s per h cell; PASSES iff |Z| <= 2 in BOTH h cells at f* 0.034.")
    L.append("kappa = 1/2, 5.41 and L* FITTED; footings read side by side, never pooled.")
    L.append("")
    L.append("K0  ZN4's canonical G-OUT-M3 cells recomputed from meas/pred/s (bar %.0e):" % BAR)
    for h in HH:
        v = ck[h]
        L.append("    %s meas %.12f pred %.12f s %.12f -> Z %+.12f (stored %+.12f, |d| %.1e)"
                 % (h, v["meas"], v["pred"], v["s"], v["Z_recomputed"], v["Z_stored"], v["d"]))
    L.append("    K0 %s" % ("PASS" if R["checks"]["K0_pass"] else "FAIL"))
    L.append("K1  KiDS-Legacy cells recomputed from meas/pred/s (bar %.0e):" % BAR)
    for f in ("canonical", "alt"):
        L.append("    %-9s %s" % (f, "  ".join("%s Z %+.12f (stored %+.12f, |d| %.1e)"
                                               % (h, lc[f][h]["Z_recomputed"], lc[f][h]["Z_stored"],
                                                  lc[f][h]["d"]) for h in HH)))
    L.append("    K1 %s" % ("PASS" if R["checks"]["K1_pass"] else "FAIL"))
    L.append("")
    L.append("--- the label on the record's grader-compatible inputs, f* 0.034 ---")
    for name in ("KIDS1000_ZN4", "LEGACY_KLC1"):
        L.append(name + ":")
        for f in ("canonical", "alt"):
            c = R["cells"][name][f]
            L.append("  %-9s h0672 Z %+10.6f   h0686 Z %+10.6f   ->  %s"
                     % (f, c["h0672"]["Z"], c["h0686"]["Z"], R["words"][name + "|" + f]))
        best = min(abs(R["cells"][name][f][h]["Z"]) for f in ("canonical", "alt") for h in HH)
        L.append("  smallest |Z| over the four cells: %.6f (the line is 2)" % best)
    L.append("")
    L.append("--- KLC1's six frozen variants (stored Z; printed beside, never used to read the word) ---")
    flips = []
    for v in sorted(R["variants"]):
        for f in ("canonical", "alt"):
            z = R["variants"][v][f]["Z"]
            L.append("  %-8s %-9s h0672 Z %+10.6f h0686 Z %+10.6f -> %s"
                     % (v, f, z["h0672"], z["h0686"], R["variants"][v][f]["word"]))
            if R["variants"][v][f]["word"] != R["words"]["LEGACY_KLC1|" + f]:
                flips.append(v + "|" + f)
    L.append("  FRAGILE: %s" % (", ".join(flips) if flips else "no variant flips the Legacy word"))
    L.append("")
    L.append("--- the independent measurements, in their OWN statistic (information only) ---")
    for f in R["independent"]["HSC_ESH1"]["footings_stored"]:
        row = ec[(f, "0.034")]
        L.append("  HSC-ESH1 %-9s f* 0.034: level L %+.6f +- %.6f (Z %+.3f) / %+.6f +- %.6f (Z %+.3f)"
                 % (f, row["h0672"]["L"]["v"], row["h0672"]["L"]["s"], row["h0672"]["L"]["Z"],
                    row["h0686"]["L"]["v"], row["h0686"]["L"]["s"], row["h0686"]["L"]["Z"]))
        L.append("  HSC-ESH1 %-9s            shape A %+.6f +- %.6f (Z %+.3f) / %+.6f +- %.6f (Z %+.3f)"
                 % (f, row["h0672"]["A"]["v"], row["h0672"]["A"]["s"], row["h0672"]["A"]["Z"],
                    row["h0686"]["A"]["v"], row["h0686"]["A"]["s"], row["h0686"]["A"]["Z"]))
    L.append("  HSC-ESH1 footing note: " + R["independent"]["HSC_ESH1"]["footing_note"])
    L.append("  HSC-ESH1 label by the SAME |Z| <= 2 rule, its own cells: level %s; shape %s"
             % (", ".join(R["independent"]["HSC_ESH1"]["label_level_by_rule"].values()),
                ", ".join(R["independent"]["HSC_ESH1"]["label_shape_by_rule"].values())))
    for ds in ("Planck", "ACT"):
        z = R["independent"]["OCS1R"][ds]["Z_out"]
        L.append("  OCS1R %-7s Z_out over the four cells: %s"
                 % (ds, "  ".join("%s %+.3f" % (k, z[k]) for k in sorted(z))))
    L.append("  (neither is a G-OUT-M3 Z: different samples/bands, diagonal errors — information only)")
    L.append("")
    L.append("--- the absence algebra (FROZEN_CRITERIA section 7), grader band units ---")
    # KiDS-1000 canonical: the algebra from ZN4's own cells (the record's meas/pred/s)
    R["algebra"]["KIDS1000_ZN4|canonical"] = {h: algebra(ck[h]["meas"], ck[h]["pred"], ck[h]["s"])
                                              for h in HH}
    for name in ("KIDS1000_ZN4", "LEGACY_KLC1"):
        for f in ("canonical", "alt"):
            if name + "|" + f not in R["algebra"]:
                L.append("  %-13s %-9s no meas/pred/s stored for this cell set; algebra not printed"
                         % (name, f))
                continue
            a = R["algebra"][name + "|" + f]
            for h in HH:
                v = a[h]
                L.append("  %-13s %-9s %s: A* = %.6f (r* %.6f vs r %.6f, %.2f%% below); s* = %.6f (%.3fx today's s); shortfall %.3f sigma"
                         % (name, f, h, v["A_star"], v["r_star"], v["r"],
                            100.0 * v["frac_below_measured"], v["s_star"], v["s_factor"],
                            v["shortfall_sigma"]))
    L.append("--- the same algebra on the independent level, its own units ---")
    for h in HH:
        v = R["algebra"]["HSC_ESH1_level|canonical|0.034"][h]
        L.append("  HSC-ESH1 level %s: L %+.6f +- %.6f; L*(2 sigma) = %.6f; s*(2 sigma) = %.6f (%.3fx its error); shortfall %.3f sigma"
                 % (h, v["L"], v["s"], v["L_star_2sigma"], v["s_star"], v["s_factor"],
                    v["shortfall_sigma"]))
    L.append("")
    L.append("Reading: no grader-compatible input reads PASSES; the two that exist read FAILS at")
    L.append("3.38-4.41 sigma on both footings. The independent HSC reading is FAILS on its level and")
    L.append("PASSES on its shape, in its own statistic; it cannot be poured into the grader (A1/A3/A4).")
    out = "\n".join(L) + "\n"
    open(os.path.join(HERE, "se_label.out"), "w").write(out)
    R["lane_read"] = {
        "grader_compatible_inputs": {"KIDS1000_ZN4": R["words"]["KIDS1000_ZN4|canonical"],
                                     "LEGACY_KLC1": R["words"]["LEGACY_KLC1|canonical"]},
        "independent_HSC_level": R["independent"]["HSC_ESH1"]["label_level_by_rule"],
        "independent_HSC_shape": R["independent"]["HSC_ESH1"]["label_shape_by_rule"],
        "note": "a reading of the label, printed; the lane word is issued by se_absence.py from the admissibility table",
    }
    json.dump(R, open(os.path.join(HERE, "se_label.json"), "w"), indent=1, sort_keys=True)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
