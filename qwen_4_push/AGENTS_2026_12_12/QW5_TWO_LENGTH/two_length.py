#!/usr/bin/env python3
"""QW5_TWO_LENGTH main run: the two-scale arithmetic, the four candidate families, the
single-power-law lemma, witnesses, checks.  Writes QW5_TWO_LENGTH_results.json.
Run:  python3 -B two_length.py > two_length.out
"""
import sys, os, time, json
import two_length_common as TL

def p(s=""):
    sys.stdout.write(s + "\n")

def main():
    t0 = time.time()
    R = TL.compute()
    p("=" * 100)
    p("QW5_TWO_LENGTH  the two-length requirement: one mechanism for the 6.978 kAU G2 band and the 21.7 pc G6 scale")
    p("=" * 100)
    p("lane %s | %s | criteria commit %s" % (R["lane"], R["wave"], R["criteria_commit"]))
    p("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    p("")
    p("-- 1. THE FROZEN REQUIREMENT (record rows) " + "-" * 60)
    req = R["required"]
    for f in TL.FOOT:
        p("  [%s] a0 = %.5e m/s^2" % (f, TL.A0[f]))
        p("    G2 band gamma_v %s  -> gamma_v-1 [%.4f, %.4f]" % (req["band"][f], *req["band_gamma_minus_1"][f]))
        p("    G6 floor L* >= %.2f pc;  L* = %.0f pc FITTED (not rejected)" % (req["floor_pc"][f], req["Lstar_fitted_pc"]))
        p("    binary scale ell_bin* = %.3f kAU = %.9f pc (SFA1 A1, one length both footings, AT THE EDGE)"
          % (req["ell_bin_kAU"], req["ell_bin_pc"]))
        p("    required span ell_clu*/ell_bin* = %.4f  (record rounded 21.7 pc / 6.978 kAU = %.2f)"
          % (req["span"][f], req["record_rounded_span"]))
        p("    SFA1 window [%.3f, %.3f] kAU" % tuple(req["win_kAU"][f]))
    p("  SFA1 windows' common length: %s kAU (the two windows touch at one grid point)" % req["win_common_kAU"])
    p("  alternative G2-passer (MUT1, FITTED): %.5f pc = %.4f kAU; span vs floor %.2f/%.2f"
      % (req["ell_bin_alt_pc"], req["ell_bin_alt_pc"] * TL.PC / TL.AU / 1e3,
         req["span_alt_pair"]["canonical"], req["span_alt_pair"]["alt"]))
    p("")

    p("-- 2. THE TWO ENVIRONMENTS (computed from the record's class inputs) " + "-" * 40)
    env = R["environments"]
    for f in TL.FOOT:
        wb = env["WB"][f]; p4 = env["P4"][f]
        p("  [%s]" % f)
        p("    WB 0.5-2.5 Msun at 20 kAU: g_int [%.4e, %.4e]; law boost %.4f..%.4f; expansion rate %.4f..%.4f"
          % (wb["g20"][0], wb["g20"][1], wb["boost20"][0], wb["boost20"][1], wb["expn20"][0], wb["expn20"][1]))
        p("    WB full class (2-30 kAU): g_int log10 [%.3f, %.3f]; law boost %.4f..%.4f; g_int/g_ext [%.5f, %.4f] (g_ext 1.9e-10)"
          % (__import__("math").log10(wb["g_band"][0]), __import__("math").log10(wb["g_band"][1]),
             wb["boost_band"][0], wb["boost_band"][1], wb["g_ratio_band"][0], wb["g_ratio_band"][1]))
        p("    P4 13.13-15.88 pc, 1.1028e4-4.154e4 Msun: g_int [%.4e, %.4e]; law boost %.4f..%.4f; expansion %.4f..%.4f"
          % (p4["g_band"][0], p4["g_band"][1], p4["boost_band"][0], p4["boost_band"][1], p4["expn_band"][0], p4["expn_band"][1]))
        p("    P4 at r_h = 23 pc: g_int [%.4e, %.4e] (printed beside, not the band)" % tuple(p4["g_band_23"]))
        p("    P4 g_ext = x_e a0, x_e %s -> [%.3e, %.3e]; g_int/g_ext [%.4f, %.4f] (23 pc: [%.4f, %.4f])"
          % (p4["g_ext_xe"], p4["g_ext"][0], p4["g_ext"][1], p4["g_ratio_band"][0], p4["g_ratio_band"][1],
             p4["g_ratio_band_23"][0], p4["g_ratio_band_23"][1]))
        p("    P4 density [%.3e, %.3e] kg/m^3; WB density at 20 kAU (1.5 Msun) %.3e kg/m^3; WB/P4 %.0f..%.0f"
          % (p4["rho_band"][0], p4["rho_band"][1], wb["rho20"]["1.5"], wb["rho20"]["1.5"] / p4["rho_band"][1],
             wb["rho20"]["1.5"] / p4["rho_band"][0]))
        ov = env["overlap"][f]
        p("    ALT1 overlap: P4 g_int band inside WB: %s; P4 g_ratio band inside WB: %s"
          % (ov["g_int_contained"], ov["g_ratio_contained"]))
    p("")

    p("-- 3. THE FOUR CANDIDATES (parameters fixed by the record; no fitting) " + "-" * 34)
    for key, cand in R["candidates"].items():
        p("")
        p("  %s" % cand["family"])
        p("    fixed parameters: %s" % "; ".join(cand["fixed_parameters"]))
        for f in TL.FOOT:
            c = cand[f]
            if key == "C1":
                p("    [%s] ell_bin r_M(1.5) = %.4f kAU; ell_clu r_M(P4) = %.4f..%.4f pc (char %.4f); span %.1f (band %.1f..%.1f)"
                  % (f, c["ell_bin_char_kAU"], c["ell_clu_band_pc"][0], c["ell_clu_band_pc"][1], c["ell_clu_char_pc"],
                     c["span_char"], c["span_band"][0], c["span_band"][1]))
                p("          law boost at WB 20 kAU %.4f..%.4f; at P4 %.4f..%.4f; bare-law S4 %.4f, bins chi2 %.1f"
                  % (c["law_boost_wb20"][0], c["law_boost_wb20"][1], c["law_boost_p4"][0], c["law_boost_p4"][1],
                     c["bare_S4"], c["bare_bins"]))
                p("          T1 %s | T2 %s | T3 %s | T4 %s" % (c["T1"], c["T2"], c["T3"], c["T4"]))
            elif key == "C2":
                p("    [%s] eta %.6f; x_ta %.6f Mpc (%.3e pc); Q/Q'=r/2: binary %.6f pc, cluster %.4f pc; grad span %.4f"
                  % (f, c["eta"], c["xta_Mpc"], c["xta_pc"], c["grad_len_bin_pc"], c["grad_len_clu_pc"], c["grad_span"]))
                p("          x_ta / ell_bin = %.3e; x_ta / floor = %.1f; 1/mu = %.3f pc: /floor %.2f, /ell_bin %.3e"
                  % (c["xta_over_bin"], c["xta_over_clu"], c["one_over_mu_pc"], c["mu_over_clu"], c["mu_over_bin"]))
                p("          T1 %s | T2 %s | T3 %s | T4 %s" % (c["T1"], c["T2"], c["T3"], c["T4"]))
            elif key == "C3":
                p("    [%s] interval u [%.4e, %.4e] (ratio %.4f); p=3 gradient length %.6f pc / %.4f pc; p=2 %.6f / %.4f"
                  % (f, c["u1"], c["u2"], c["u_ratio"], c["grad_len_p3_bin"], c["grad_len_p3_clu"],
                     c["grad_len_p2_bin"], c["grad_len_p2_clu"]))
                p("          profile ratio 641^p: p=2 %.4e, p=3 %.4e; two-radius ratio 0.8^p: p=2 %.4f, p=3 %.4f"
                  % (c["profile_ratio_p2"], c["profile_ratio_p3"], c["two_radius_p2"], c["two_radius_p3"]))
                p("          breaks: 0.12 x_ta = %.1f pc (%.0fx floor), 0.20 x_ta = %.1f pc (%.0fx floor)"
                  % (c["break_012_pc"], c["break_012_over_clu"], c["break_020_pc"], c["break_020_over_clu"]))
                p("          T1 %s | T2 %s | T3 %s | T4 %s" % (c["T1"], c["T2"], c["T3"], c["T4"]))
            elif key == "C4":
                p("    [%s] r_e(WB, 1.9e-10) = %.5f kAU (%.6f pc); r_e(WB, 1.778e-10) = %.5f kAU; in SFA1 win: primary %s, G1 %s"
                  % (f, c["re_bin_kAU_primary"], c["re_bin_pc_primary"], c["re_bin_kAU_g1"],
                     c["in_win_primary"], c["in_win_g1"]))
                p("          r_e(P4) = %.4f..%.4f pc; span %.1f..%.1f (required %.2f); floor %.2f"
                  % (c["re_clu_band_pc"][0], c["re_clu_band_pc"][1], c["span_band"][0], c["span_band"][1],
                     req["span"][f], c["floor"]))
                p("          T1 %s | T2 %s | T3 %s | T4 %s" % (c["T1"], c["T2"], c["T3"], c["T4"]))
        p("    VERDICT: %s" % cand["verdict"])
    p("")
    p("  FXG2 C2 N-RE-* graded rows (the external-field-radius family):")
    for name, f, s4, ext, g1 in R["candidates"]["C4"]["fxg2_rows"]:
        p("    %-10s %-9s S4 %.4f EXT %.4f G1 %.2f x Park; G6 Pal4 max S %.1f; G8 BREAKS"
          % (name, f, s4, ext, g1, R["candidates"]["C4"]["fxg2_g6_maxS"]))
    p("")

    p("-- 4. THE TWO-LENGTH CONTROL (MUT1best, never a pass) " + "-" * 46)
    c0 = R["control_C0"]
    p("  hi gk %.5f pc = %.4f kAU for g_e >= 1e-10 (FITTED); lo step %.1f pc (FITTED)" % (c0["hi_pc"], c0["hi_kAU"], c0["lo_pc"]))
    p("  S4 %.4f, EXT %.4f, bins chi2 %.3f, G1 %.4f x Park; G6 PASS (Pal4 max S 0); G8 BREAKS" % (c0["S4"], c0["EXT"], c0["chi2"], c0["G1_park"]))
    p("  span hi->lo %.2f; span floor/hi %.2f; %s" % (c0["span_hi_lo"], c0["span_floor_hi"], c0["robust"]))
    p("  WORD: %s" % c0["word"])
    p("")

    p("-- 5. THE SINGLE-POWER-LAW LEMMA " + "-" * 60)
    lem = R["lemma"]
    p("  r2/r1 = %.4f (= the required span)" % lem["ratio_r2_r1"])
    for pp in (1, 2, 3):
        p("  p=%d: rC'/C = %d at r1 and at r2; C(r2)/C(r1) = %.6e; C(0.8x)/C(x) = %.6f at both radii; crossings of C=Theta: %d"
          % (pp, lem["slope_identity"][str(pp)]["at_r1"], lem["profile_ratio"][str(pp)],
             lem["two_radius"][str(pp)], lem["crossings"][str(pp)]["n_crossings"]))
    p("  the record's C4 two-radius window 0.950490-0.952029 -> p_eff %.4f..%.4f (a single power law would give one p at every x)"
      % lem["two_radius_p_eff"])
    p("  STATEMENT: %s" % lem["statement"])
    p("  SCOPE: %s" % lem["scope"])
    p("")

    p("-- 6. WITNESSES (numbers, both scales) " + "-" * 56)
    for w in R["witnesses"]:
        p("  %s  %s" % (w["id"], w["what"]))
        p("      %s" % json.dumps(w["numbers"], sort_keys=True)[:240])
        p("      source: %s" % w["source"])
    p("")

    p("-- 7. CHECKS " + "-" * 80)
    ok = TL.print_checks(R["checks"])
    secs = time.time() - t0
    p("")
    p("-- 8. WORDS " + "-" * 82)
    wd = R["words"]
    p("  MAIN: %s" % wd["main"])
    p("  SCOPE: %s" % wd["scope"])
    p("  BESIDE: %s" % wd["beside"])
    p("  OPEN (exact missing ingredient): %s" % wd["open_step"])
    p("")
    p("seconds %.3f" % secs)
    p("")
    path = TL.write_json(R)
    p("results: %s" % os.path.basename(path))
    p(TL.TERMINATION)
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
