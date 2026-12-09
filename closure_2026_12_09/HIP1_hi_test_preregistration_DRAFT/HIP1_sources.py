#!/usr/bin/env python3
"""HIP1 sources: read every number and word of the HIP1 design note from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/HIP1_sources.py [PIN]

PIN defaults to HIP1_pin.txt (the origin commit that froze the subset). Each fact is read by script from a committed
file at the pin: a JSON path for JSON files, one regular-expression group for Markdown files (whitespace collapsed,
Markdown bold and backticks removed; each pattern must match exactly as often as stated), or a stated rule over a
committed CSV. Metadata (author and affiliation) come from CLN1's committed Zenodo metadata. Writes HIP1_facts.json.
Reads no network. kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import csv, io, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT)

PLAN = f"{REL}/plan/plan_numbers.json"
PLANPY = f"{REL}/plan/hip1_plan.py"
TGT = f"{REL}/plan/targets_ranked_97.csv"
T105 = "deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/targets_105.csv"
CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FRZ = "closure_2026_12_08/FRZ1_record_freeze/FREEZE.md"
HCR = "closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md"
HCRJ = "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json"
SMR = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/RESULT.md"
SMRJ = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/numbers.json"
SMRS = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/RESULT_S.md"
SMRSJ = "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/numbers_S.json"
GB = "deepseek_push/AGENTS_2026_12_09/G10C_BIAS/REPORT.md"
GD = "deepseek_push/AGENTS_2026_12_09_WAVE3/G10C_DISP/REPORT.md"
RAW10 = "closure_2026_12_09/RAW10_g10c_raw_hi/RESULT.md"
PRX = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
PRXA = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"
ADOPT = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
FRDS = "closure_2026_11_19/FRD1_frida_udg_sealed_prediction/SEAL.md"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"

# (key, path, regex with one group, expected match count). Each space matches any run of whitespace (line wraps).
RX = [
    # the law, constants, footings and the tally (closure sheet, freeze file)
    ("a0_can", CS, r"Canonical a0 (\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    ("tally_pass", CS, r"Tally, by decision, each footing: (\d+) PASSES", 1),
    ("tally_fail", CS, r"Tally, by decision, each footing: \d+ PASSES \([^)]*\) / (\d+) FAILS", 1),
    ("tally_nd", CS, r"/ (\d+) NOT DECIDED \(G15, G16\)\.", 1),
    ("law", FRZ, r"the law g\^2 / \(a0 \+ g\) = g_N, i\.e\. (nu\(y\) = 1/2 \+ sqrt\(1/4 \+ 1/y\)), and", 1),
    ("law_g", FRZ, r"the law (g\^2 / \(a0 \+ g\) = g_N), i\.e\. nu\(y\)", 1),
    ("a0_law", FRZ, r"(a0 = kappa c sqrt\(G rho_DE\)) on the two footings", 1),
    # the frozen plan script's own constants (error model, requirement, selection window)
    ("dv", PLANPY, r"^DV = (\d+)\.0 ", 1),
    ("nhi_k", PLANPY, r"^NHI_K, NHI_R, B_R = (\d\.\de20), \d\.\de20, \d+\.0$", 1),
    ("nhi_r", PLANPY, r"^NHI_K, NHI_R, B_R = \d\.\de20, (\d\.\de20), \d+\.0$", 1),
    ("b_r", PLANPY, r"^NHI_K, NHI_R, B_R = \d\.\de20, \d\.\de20, (\d+)\.0$", 1),
    ("s_int", PLANPY, r"^SIG_INT = (\d\.\d+) ", 1),
    ("s_dist", PLANPY, r"^SIG_DIST = (\d\.\d+) ", 1),
    ("s_mb", PLANPY, r"^SIG_MB = (\d\.\d+) ", 1),
    ("s_v", PLANPY, r"^SIG_VMEAS = (\d\.\d+) ", 1),
    ("si_4", PLANPY, r"return (\d+)\.0 if nb >= 4 else", 1),
    ("si_3", PLANPY, r"if nb >= 4 else \((\d+)\.0 if nb >= 3", 1),
    ("si_2", PLANPY, r"if nb >= 3 else \((\d+)\.0 if nb >= 2", 1),
    ("q0", PLANPY, r"def opt_incl\(ba, q0=(\d\.\d)\):", 1),
    ("i_lo", PLANPY, r"and (\d+) <= x\[\"i_opt\"\] <= \d+\]", 2),
    ("i_hi", PLANPY, r"and \d+ <= x\[\"i_opt\"\] <= (\d+)\]", 2),
    ("i_cut", PLANPY, r"p35 = math\.cos\(math\.radians\((\d+)\)\)", 1),
    ("per_q", PLANPY, r"sub \+= pool\[:(\d)\]", 1),
    ("nsig", PLANPY, r"def n_for_5sigma\(delta, sig_obj, sig_sys=SIG_SYS, nsig=(\d)\.0\):", 1),
    ("n13", PLANPY, r"for x in sub\) / (\d+) \+ SIG_SYS\*\*2\)", 1),
    ("beam15", PLANPY, r"beams15=th_w / (\d+)\.0,", 1),
    # G10c on the closure sheet
    ("g10c_word", CS, r"^\| G10c \| [^|]* \| \*\*(FAILS / FAILS)\*\*", 1),
    ("g10c_hud", CS, r"HUD median (-\d\.\d+ / -\d\.\d+) \|", 1),
    ("g10c_agc", CS, r"AGC 114905 (-\d\.\d+ / -\d\.\d+) dex; HUD median", 1),
    # HCR1: every justified correction combined
    ("hcr_word", HCR, r"^\*\*Word: (STANDS) \(canonical\), STANDS \(alt\)\.\*\*", 1),
    ("hcr_lcdm", HCR, r"the primary combination \(R1 \+ NFW\) gives \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\*", 1),
    ("hcr_lcdm_range", HCR, r"Its median is (-\d\.\d+ to -\d\.\d+) across its 8 combinations", 1),
    ("hcr_lcdm_word", HCR, r"Every combination reads (FAILS LOW)\.", 1),
    ("hcr_rt_one", HCR, r"R_t,meas rests on (one) tabulated resolved HUD curve", 1),
    # SMR1 part S: the symmetric radius convention
    ("smrs_word", SMRS, r"\*\*G10c (FAILS) under the symmetric convention on both footings:\*\*", 1),
    ("smrs_feas", SMRS, r"on both footings:\*\* (\d+) feasible settings", 1),
    ("smr_word_L", SMR, r"Grade the 105 at the same multiple of R_HI as SPARC and G10c (FAILS) on both footings", 1),
    # G10C_BIAS and G10C_DISP (DeepSeek swarm lanes)
    ("bias_word", GB, r"^\*\*Lane word: (STANDS) \(canonical\), STANDS \(alt\)\.\*\*", 1),
    ("bias_max", GB, r"It is worth at most \*\*(\+\d\.\d+) dex\*\*", 1),
    ("bias_edge", GB, r"the 105's own edge-on fifth \(b/a < 0\.5, median i 78 deg\) \| \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\*", 1),
    ("disp_word", GD, r"^\*\*Lane word: (NO-GO) \(canonical\), NO-GO \(alt\)\.\*\*", 1),
    ("disp_max_can", GD, r"correction for the 105 HUDs is \*\*(\+\d\.\d+) dex \(canonical\)", 1),
    ("disp_max_alt", GD, r"\*\*\+\d\.\d+ dex \(canonical\) / (\+\d\.\d+) dex \(alt\)\*\*", 1),
    ("disp_share", GD, r"i\.e\. \*\*(\d+\.\d % / \d+\.\d %)\*\* of the", 1),
    # RAW10: rebuilt from raw spectra and images
    ("raw10_word", RAW10, r"^\*\*HUD row: (STANDS / STANDS)\*\*", 1),
    ("raw10_can", RAW10, r"from -0\.647 to \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\* \(canonical\)", 1),
    ("raw10_alt", RAW10, r"from -0\.686 to \*\*(-\d\.\d+ \[-\d\.\d+, -\d\.\d+\])\*\* \(alt\)", 1),
    # PRX1 D10c, its adoption, and the count amendment
    ("prx_count", PRX, r"for HUDs of the 105, at least (\d+) objects, plus AGC 114905", 1),
    ("prx_line", PRX, r"Line (-\d\.\d+) on the 105-HUD upper 95 % end, and the same line on", 1),
    ("prx_pass_rule", PRX, r"\*\*\(c\) Outcome to words\.\*\* (G10c PASSES only if both the HUD median and AGC 114905 reach the line)\.", 1),
    ("adopt_words", ADOPT, r"\*\*Carl's answer, typed verbatim:\*\* \"(Yes, adopt it)\"", 1),
    # FRD1 (cited as existing and sealed only)
    ("frd_date", FRDS, r"^Sealed (\d{4}-\d\d-\d\d), before any FRIDA rotation curve is public", 1),
    ("frd_n", PRXA, r"sealed form B's rotation-curve prediction for the (\d+) FRIDA HI-rich UDGs", 1),
    ("frd_graded", PRXA, r"graded set i_HI >= 35 deg \((\d+)\)", 1),
]

JS = [  # (key, path, json path, format)
    ("n_rows", PLAN, ["n_rows"], None), ("n_resolved", PLAN, ["n_resolved"], None), ("n_unres", PLAN, ["n_unresolved"], None),
    ("n_below_newton", PLAN, ["n_below_newton_J"], None),
    ("sub_n", PLAN, ["subset_N"], None), ("res_per_q", PLAN, ["reserves_per_quartile"], None),
    ("exp_graded", PLAN, ["expected_graded_after_i35"], ".1f"), ("p35", PLAN, ["p_survive_i35"], ".2f"),
    ("q_edge_1", PLAN, ["D_quartile_edges", 0], ".3f"), ("q_edge_2", PLAN, ["D_quartile_edges", 1], ".3f"),
    ("q_edge_3", PLAN, ["D_quartile_edges", 2], ".3f"),
    ("sub_med_can", PLAN, ["D_B_J_subset_median"], ".3f"), ("all_med_can", PLAN, ["D_B_J_all_median"], ".3f"),
    ("sub_med_alt", PLAN, ["D_B_alt_J_subset_median"], ".3f"), ("all_med_alt", PLAN, ["D_B_alt_J_all_median"], ".3f"),
    ("sub_med_lcdm", PLAN, ["D_LCDM_J_subset_median"], ".3f"), ("feas_top_med", PLAN, ["D_B_J_feasibility_top16_median"], ".3f"),
    ("bl_sub_med", PLAN, ["B_minus_LCDM_subset", "median"], ".3f"), ("bl_sub_sd", PLAN, ["B_minus_LCDM_subset", "stdev"], ".3f"),
    ("bl_all_med", PLAN, ["B_minus_LCDM_all105", "median"], ".3f"), ("bl_all_sd", PLAN, ["B_minus_LCDM_all105", "stdev"], ".3f"),
    ("th_med", PLAN, ["theta_RHI_w16_arcsec", "median"], ".1f"), ("th_min", PLAN, ["theta_RHI_w16_arcsec", "min"], ".1f"),
    ("th_max", PLAN, ["theta_RHI_w16_arcsec", "max"], ".1f"),
    ("n_b15_ge2", PLAN, ["n_unres_beams15_ge2"], None), ("n_b15_ge3", PLAN, ["n_unres_beams15_ge3"], None),
    ("n_bk_ge2", PLAN, ["n_unres_beamsk_ge2"], None), ("n_bk_ge2p5", PLAN, ["n_unres_beamsk_ge2p5"], None),
    ("n_mk_ok", PLAN, ["n_meerkat_ok"], None),
    ("sig_med", PLAN, ["median_sigma_D_top16"], ".2f"), ("sig_lo", PLAN, ["sigma_D_subset_range", 0], ".2f"),
    ("sig_hi", PLAN, ["sigma_D_subset_range", 1], ".2f"),
    ("sig_m16", PLAN, ["sigma_mean_16"], ".3f"), ("sig_m13", PLAN, ["sigma_mean_13"], ".3f"), ("sig_sys", PLAN, ["sig_sys_floor"], ".2f"),
    ("floor_lim", PLAN, ["power_N_for_5sigma", "floor_limit_abs_delta"], ".2f"),
    ("beam_lo", PLAN, ["beams_subset_range", 0], ".1f"), ("beam_hi", PLAN, ["beams_subset_range", 1], ".1f"),
    ("shi_lo", PLAN, ["S_HI_range_all", 0], ".2f"), ("shi_hi", PLAN, ["S_HI_range_all", 1], ".2f"),
    ("dec_lo", PLAN, ["Dec_range_all", 0], ".0f"), ("dec_hi", PLAN, ["Dec_range_all", 1], ".0f"),
    # time estimates (nominal facility numbers, TO CONFIRM)
    ("tot_h", PLAN, ["subset_total_h_charged"], ".1f"), ("mk_h", PLAN, ["subset_by_facility_h", "MeerKAT"], ".1f"),
    ("vla_h", PLAN, ["subset_by_facility_h", "VLA-C"], ".1f"), ("mk_n", PLAN, ["subset_n_by_facility", "MeerKAT"], None),
    ("vla_n", PLAN, ["subset_n_by_facility", "VLA-C"], None), ("allvla_h", PLAN, ["subset_all_VLA_h"], ".1f"),
    ("mk_on", PLAN, ["hours_per_target", "MeerKAT", "on_source"], ".1f"), ("mk_ch", PLAN, ["hours_per_target", "MeerKAT", "charged"], ".1f"),
    ("mk_k", PLAN, ["hours_per_target", "MeerKAT", "kin_cube"], ".1f"), ("mk_r", PLAN, ["hours_per_target", "MeerKAT", "taper_cube"], ".1f"),
    ("vla_on", PLAN, ["hours_per_target", "VLA-C", "on_source"], ".1f"), ("vla_ch", PLAN, ["hours_per_target", "VLA-C", "charged"], ".1f"),
    ("vla_k", PLAN, ["hours_per_target", "VLA-C", "kin_cube"], ".1f"), ("vla_r", PLAN, ["hours_per_target", "VLA-C", "taper_cube"], ".1f"),
    ("mk_sefd", PLAN, ["facility_nominal", "MeerKAT", "sefd"], ".0f"), ("vla_sefd", PLAN, ["facility_nominal", "VLA-C", "sefd"], ".0f"),
    ("mk_N", PLAN, ["facility_nominal", "MeerKAT", "N"], None), ("vla_N", PLAN, ["facility_nominal", "VLA-C", "N"], None),
    ("mk_eta", PLAN, ["facility_nominal", "MeerKAT", "eta"], ".2f"), ("vla_eta", PLAN, ["facility_nominal", "VLA-C", "eta"], ".2f"),
    ("mk_bk", PLAN, ["facility_nominal", "MeerKAT", "bk"], ".0f"), ("vla_bk", PLAN, ["facility_nominal", "VLA-C", "bk"], ".1f"),
    ("mk_wpen", PLAN, ["facility_nominal", "MeerKAT", "wpen"], ".1f"), ("vla_wpen", PLAN, ["facility_nominal", "VLA-C", "wpen"], ".1f"),
    ("mk_tpen", PLAN, ["facility_nominal", "MeerKAT", "tpen"], ".1f"), ("vla_tpen", PLAN, ["facility_nominal", "VLA-C", "tpen"], ".1f"),
    ("mk_ovh", PLAN, ["facility_nominal", "MeerKAT", "ovh"], ".2f"), ("vla_ovh", PLAN, ["facility_nominal", "VLA-C", "ovh"], ".2f"),
    ("mk_decmax", PLAN, ["facility_nominal", "MeerKAT", "dec", 1], None),
    ("mk_s1h", PLAN, ["sigma_1h_mJy_20kms", "MeerKAT"], ".2f"), ("vla_s1h", PLAN, ["sigma_1h_mJy_20kms", "VLA-C"], ".2f"),
    ("mk_sreq", PLAN, ["sigma_required_mJy", "K_bk", "MeerKAT"], ".2f"), ("vla_sreq", PLAN, ["sigma_required_mJy", "K_bk", "VLA-C"], ".2f"),
    ("r_sreq", PLAN, ["sigma_required_mJy", "R_20arcsec"], ".2f"),
    # HCR1 corners (both footings) and SMR1 route L
    ("J_can", HCRJ, ["corner_J", "canonical", "boot", "median"], ".3f"), ("J_alt", HCRJ, ["corner_J", "alt", "boot", "median"], ".3f"),
    ("J_can_lo", HCRJ, ["corner_J", "canonical", "boot", "ci95", 0], ".3f"), ("J_can_hi", HCRJ, ["corner_J", "canonical", "boot", "ci95", 1], ".3f"),
    ("J_alt_lo", HCRJ, ["corner_J", "alt", "boot", "ci95", 0], ".3f"), ("J_alt_hi", HCRJ, ["corner_J", "alt", "boot", "ci95", 1], ".3f"),
    ("JP_can", HCRJ, ["corner_JP", "canonical", "boot", "median"], ".3f"), ("JP_alt", HCRJ, ["corner_JP", "alt", "boot", "median"], ".3f"),
    ("L_can", SMRJ, ["routes", "canonical|L  like-for-like, c_S R_HI", "best105"], ".3f"),
    ("S_can", SMRSJ, ["central", "canonical|SYM primary: HUD raw W16, SPARC scaled", "best105"], ".3f"),
    ("S_alt", SMRSJ, ["central", "alt|SYM primary: HUD raw W16, SPARC scaled", "best105"], ".3f"),
    ("L_alt", SMRJ, ["routes", "alt|L  like-for-like, c_S R_HI", "best105"], ".3f"),
]
POW = [("L", "route L like-for-like"), ("J", "HCR1 J corner"), ("JP", "HCR1 J+ corner")]
SIGCOLS = ["0.14", "0.15", "0.25", "0.30"]
ROWCOLS = ["rank", "AGC", "D_quartile", "fac_pref", "D", "logMHI", "th_w16", "beams_k", "SdV", "W50", "i_opt", "sigma_D",
           "D_B_J", "D_B_alt_J", "D_LCDM_J"]


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "HIP1_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p)
        return cache[p]
    def put(k, v, src, how, spec=None):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
        if spec: F[k]["fmt"] = spec
    for k, path, rx, n in RX:
        rx = rx.replace(" ", r"\s+")
        ms = list(re.finditer(rx, text(path), re.M))
        if n == 0:   # stated as "at least once": take the first
            if not ms: sys.exit(f"fact {k}: no match of {rx!r} in {path} at {pin}")
        elif len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        put(k, clean(ms[0].group(1)), path, ["regex", rx])
    for k, path, jp, spec in JS:
        v = json.loads(text(path))
        for p in jp: v = v[p]
        put(k, v, path, ["json"] + jp, spec)
    plan = json.loads(text(PLAN))["power_N_for_5sigma"]
    for tag, name in POW:
        for fo, fk in (("canonical", "can"), ("alt", "alt")):
            d = plan[f"{name}, {fo}"]
            put(f"pw_{tag}_{fk}_delta", d["delta"], PLAN, ["json", "power_N_for_5sigma", f"{name}, {fo}", "delta"], ".3f")
            for s in SIGCOLS:
                put(f"pw_{tag}_{fk}_{s.replace('.', '')}", d[s], PLAN, ["json", "power_N_for_5sigma", f"{name}, {fo}", s])
            put(f"z13_{tag}_{fk}", json.loads(text(PLAN))["z_at_13_graded"][f"{name}, {fo}"], PLAN,
                ["json", "z_at_13_graded", f"{name}, {fo}"], ".1f")
    # target rows (subset and reserves) from the frozen CSV, positions from the parent list (4 decimals)
    pos = {r["AGC"]: (r["RA_deg"], r["Dec_deg"]) for r in csv.DictReader(io.StringIO(text(T105)))}
    rows = list(csv.DictReader(io.StringIO(text(TGT))))
    for flag, key in (("in_subset", "rows_subset"), ("reserve", "rows_reserve")):
        sel = [[r[c] for c in ROWCOLS] + list(pos[r["AGC"]]) for r in rows if r[flag] == "1"]
        put(key, sel, f"{TGT} (+ RA, Dec from {T105})", ["csv", flag, "==1", ROWCOLS + ["RA_deg", "Dec_deg"]])
    pj = json.loads(text(PLAN))
    for c in SIGCOLS[1:]:
        if c not in pj["power_N_for_5sigma"]["HCR1 J corner, canonical"]: sys.exit(f"no power column {c}")
        put(f"sigcol_{c.replace('.', '')}", c, PLAN, ["json key", "power_N_for_5sigma", "HCR1 J corner, canonical", c])
    # a stated sensitivity case of this note (not a record value): weighting penalties PEN_PCT per cent worse than assumed
    PEN_PCT = 20; fac = (1 + PEN_PCT / 100) ** 2
    put("pen_pct", PEN_PCT, "HIP1_sources.py", ["stated case of this note"])
    put("pen_fac", fac, "HIP1_sources.py", ["derived", "(1 + pen_pct/100)^2"], ".2f")
    put("tot_worse", pj["subset_total_h_charged"] * fac, PLAN, ["derived", "subset_total_h_charged x pen_fac"], ".0f")
    put("allvla_worse", pj["subset_all_VLA_h"] * fac, PLAN, ["derived", "subset_all_VLA_h x pen_fac"], ".0f")
    put("n_reserve", sum(1 for r in rows if r["reserve"] == "1"), TGT, ["csv", "count reserve == 1"])
    put("n_csv", len(rows), TGT, ["csv", "row count"])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "HIP1_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}")


if __name__ == "__main__":
    main()
