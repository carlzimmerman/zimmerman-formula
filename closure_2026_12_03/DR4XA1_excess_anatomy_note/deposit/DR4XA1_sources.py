#!/usr/bin/env python3
"""DR4XA1 sources: every number the excess-anatomy note quotes, read from committed lane outputs.

Stdlib only. Run as `python3 -I -B DR4XA1_sources.py`; prints a JSON dict {fact_id: value}.
`facts(root)` returns the same dict. No value is typed in: each one is read from a file listed in
SOURCES (JSON key path, or a regex on a committed .out / RESULT.md where no JSON holds the number).
Two exceptions, flagged in their comments: the result commits of DR4CT1 and DR4FR1 (not in the
lane ledger) are read with `git log -1 --format=%h -- <RESULT.md>`, the ledger's own definition.
Bookkeeping only; interprets nothing. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import json
import os
import re
import subprocess
import sys

C3 = "closure_2026_12_03/"
C2 = "closure_2026_12_02/"

LEDGER = C3 + "DR4LED2_lane_ledger/LEDGER_2026-12-03.md"
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json"
CS1 = C3 + "DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score_result.json"
SX1_J = C3 + "DR4SX1_rb_outside_2_30_kau/sx1_results.json"
SX1_O = C3 + "DR4SX1_rb_outside_2_30_kau/sx1_results.out"
SX1_R = C3 + "DR4SX1_rb_outside_2_30_kau/RESULT.md"
OF1 = C3 + "DR4OF1_flat_offset_anatomy/of1_fit.json"
UX1 = C3 + "DR4UX1_union_rise_with_separation/ux1_results.json"
CT1_J = C3 + "DR4CT1_angular_contamination_map/ct1_results.json"
CT1_K = C3 + "DR4CT1_angular_contamination_map/ct1_check.json"
CT1_R = C3 + "DR4CT1_angular_contamination_map/RESULT.md"
FR1_J = C3 + "DR4FR1_magnitude_frame_term/fr1_fit.json"
FR1_O = C3 + "DR4FR1_magnitude_frame_term/fr1_fit.out"
FR1_R = C3 + "DR4FR1_magnitude_frame_term/RESULT.md"
BF1 = C3 + "DR4BF1_bright_versus_faint_pairs/bf1_result.json"
NZ1 = C3 + "DR4NZ1_noise_inflation/nz1_results.json"
BT1 = C3 + "DR4BT1_boost_or_contamination/bt1_results.json"
PMA1_J = C3 + "DR4PMA1_motion_change_companion_test/pma1_results.json"
PMA1_O = C3 + "DR4PMA1_motion_change_companion_test/pma1_results.out"
SR1 = C3 + "DR4SR1_slight_rise_templates/sr1_results.json"
JM1_J = C3 + "DR4JM1_joint_boost_companion_model/jm1_results.json"
JM1_R = C3 + "DR4JM1_joint_boost_companion_model/RESULT.md"
RPC1 = C2 + "RPC1_resolved_pair_newtonian_control/rpc1_dr4_result.json"
EC1 = C3 + "DR4EC1_eccentricity_law_from_angles/ec1_results.json"
ASX1 = C3 + "ASX1_angle_vs_au_excess/asx1_results.json"
CP1 = C3 + "DR4CP1_clean_pairs_rise_test/cp1_results.json"

# Every repo-relative path facts() reads (the build archives these).
SOURCES = [LEDGER, REL, CS1, SX1_J, SX1_O, SX1_R, OF1, UX1, CT1_J, CT1_K, CT1_R, FR1_J, FR1_O,
           FR1_R, BF1, NZ1, BT1, PMA1_J, PMA1_O, SR1, JM1_J, JM1_R, RPC1, EC1, ASX1, CP1]

# fact prefix -> ledger ROW id (criteria commit, result commit and folder copied from that row)
LEDGER_ROWS = {
    "reg": "REL-WB", "cs1": "DR4CS1", "sx1": "DR4SX1", "of1": "DR4OF1", "ux1": "DR4UX1",
    "bf1": "DR4BF1", "nz1": "DR4NZ1", "bt1": "DR4BT1", "pma1": "DR4PMA1", "sr1": "DR4SR1",
    "jm1": "DR4JM1", "rpc1": "RPC1", "ec1": "DR4EC1", "asx1": "ASX1", "cp1": "DR4CP1",
}

NUM = r"([+-]?[0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]+)?)"


def _root_default():
    return os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))


class _Reader:
    def __init__(self, root):
        self.root = root
        self._j = {}
        self._t = {}

    def j(self, rel):
        if rel not in self._j:
            with open(os.path.join(self.root, rel)) as f:
                self._j[rel] = json.load(f)
        return self._j[rel]

    def t(self, rel):
        if rel not in self._t:
            with open(os.path.join(self.root, rel)) as f:
                self._t[rel] = f.read()
        return self._t[rel]

    def get(self, rel, *keys):
        o = self.j(rel)
        for k in keys:
            o = o[k]
        return o

    def rx(self, rel, pattern, group=1, flags=0):
        m = re.search(pattern, self.t(rel), flags)
        if m is None:
            raise KeyError("regex not found in %s: %s" % (rel, pattern))
        return m.group(group)


def _f(x):
    return float(x)


def _ledger_rows(text):
    rows = {}
    for block in re.split(r"^### ", text, flags=re.M)[1:]:
        name = block.split("\n", 1)[0].strip()
        crit = re.search(r"^- Criteria commit: ([0-9a-f]{7,40})", block, re.M)
        res = re.search(r"^- Result commit: ([0-9a-f]{7,40})", block, re.M)
        fold = re.search(r"^- Folder: `([^`]+)`", block, re.M)
        rows[name] = (crit and crit.group(1), res and res.group(1), fold and fold.group(1))
    return rows


def _git_last_commit(root, rel):
    try:
        out = subprocess.run(["git", "-C", root, "log", "-1", "--format=%h", "--abbrev=10", "--", rel],
                             capture_output=True, text=True, check=True).stdout.strip()
        return out or None
    except Exception:
        return None


def facts(root=None):
    root = root or _root_default()
    r = _Reader(root)
    F = {}

    # ---- registered 250 pc release result ----
    # REL: footings/<f>/gamma, sigma_b, label
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        F["reg.gamma." + tag] = r.get(REL, "footings", ft, "gamma")
        F["reg.sigma." + tag] = r.get(REL, "footings", ft, "sigma_b")
        F["reg.word." + tag] = r.get(REL, "footings", ft, "label")
    # cleanest RUWE third (250 pc): BT1 B2B3/t1/foot/<f>/gamma, sig_fit
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        F["reg.clean_third." + tag] = r.get(BT1, "B2B3", "t1", "foot", ft, "gamma")
        F["reg.clean_third_err." + tag] = r.get(BT1, "B2B3", "t1", "foot", ft, "sig_fit")

    # ---- DR4CS1 shell ----
    # CS1: x/R/gamma/<f>/gamma, sigma_fit; words/<f>/R/gamma/final_word; words/<f>/R/gamma/recipes/b/sigma_tot; x/R/n
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        F["cs1.gamma." + tag] = r.get(CS1, "x", "R", "gamma", ft, "gamma")
        F["cs1.sigma_fit." + tag] = r.get(CS1, "x", "R", "gamma", ft, "sigma_fit")
        F["cs1.sigma_tot." + tag] = r.get(CS1, "words", ft, "R", "gamma", "recipes", "b", "sigma_tot")
        F["cs1.word." + tag] = r.get(CS1, "words", ft, "R", "gamma", "final_word")
    F["cs1.npairs"] = _f(r.get(CS1, "x", "R", "n"))

    # ---- DR4SX1 ----
    # SX1_J: words_data/close[0..1], mid[0..1], sigma_diff, close_word
    F["sx1.close.val"] = r.get(SX1_J, "words_data", "close")[0]
    F["sx1.close.err"] = r.get(SX1_J, "words_data", "close")[1]
    F["sx1.close.word"] = r.get(SX1_J, "words_data", "close_word")
    F["sx1.wide"] = r.get(SX1_J, "words_data", "mid")[0]
    F["sx1.wide_err"] = r.get(SX1_J, "words_data", "mid")[1]
    # SX1_O regex: "mid - close +0.0168 (" ; error = SX1_J words_data/sigma_diff
    F["sx1.diff"] = _f(r.rx(SX1_O, r"mid - close " + NUM + r" \("))
    F["sx1.diff_err"] = r.get(SX1_J, "words_data", "sigma_diff")
    # SX1_R regex: "internal accelerations about 20-1,000 a0, where the acceleration templates put only +0.004 to +0.006"
    m = re.search(r"internal accelerations about ([0-9,]+)-([0-9,]+) a0, where the acceleration templates put only "
                  + NUM + r" to " + NUM, r.t(SX1_R))
    if m is None:
        raise KeyError("sx1 template/acceleration sentence not found")
    F["sx1.acc_lo_a0"] = _f(m.group(1).replace(",", ""))
    F["sx1.acc_hi_a0"] = _f(m.group(2).replace(",", ""))
    F["sx1.tmpl_lo"] = _f(m.group(3))
    F["sx1.tmpl_hi"] = _f(m.group(4))

    # ---- DR4OF1 ----
    # OF1: word/rho0/rho, rho_err; word/word
    F["of1.rho0"] = r.get(OF1, "word", "rho0", "rho")
    F["of1.rho0_err"] = r.get(OF1, "word", "rho0", "rho_err")
    F["of1.word"] = r.get(OF1, "word", "word")
    # OF1: rho[] entry with terms == "d", which == "U+S" -> rho, rho_err (rho left after the RUWE-linked companion term)
    rd = [x for x in r.get(OF1, "rho") if x["terms"] == "d" and x["which"] == "U+S"][0]
    F["of1.rho_d"] = rd["rho"]
    F["of1.rho_d_err"] = rd["rho_err"]
    # OF1: thermal_variant/rho[] entry with terms == "d", which == "U+S" (alpha = th/al = 1.0)
    rt = [x for x in r.get(OF1, "thermal_variant", "rho") if x["terms"] == "d" and x["which"] == "U+S"][0]
    F["of1.rho_thermal"] = rt["rho"]
    F["of1.rho_thermal_err"] = rt["rho_err"]
    F["of1.rho_thermal_alpha"] = rt["th"]["al"]
    # OF1: fits[] entry with terms == "cd", which == "U+S" (best model without the constant): th/sd, th/mu, err/sd, err/mu
    fcd = [x for x in r.get(OF1, "fits") if x["terms"] == "cd" and x["which"] == "U+S"][0]
    F["of1.sigma_d"] = fcd["th"]["sd"]
    F["of1.sigma_d_err"] = fcd["err"]["sd"]
    F["of1.mu"] = fcd["th"]["mu"]
    F["of1.mu_err"] = fcd["err"]["mu"]

    # ---- DR4UX1 ----
    # UX1: pools_comb/rise/value, sigma; final_rise_words/<f>
    F["ux1.rise"] = r.get(UX1, "pools_comb", "rise", "value")
    F["ux1.rise_err"] = r.get(UX1, "pools_comb", "rise", "sigma")
    F["ux1.word.c"] = r.get(UX1, "final_rise_words", "canonical")
    F["ux1.word.a"] = r.get(UX1, "final_rise_words", "alt")

    # ---- DR4CT1 ----
    # CT1_J: rule/Dts, rule/carriers/G_faint, RUWE, rule/collapse_theta/chi2, p, rule/collapse_s/p, rule/word
    F["ct1.D_ts"] = r.get(CT1_J, "rule", "Dts")
    # CT1_K: Dts (second path)
    F["ct1.D_ts_second"] = r.get(CT1_K, "Dts")
    F["ct1.margin_Gfaint"] = r.get(CT1_J, "rule", "carriers", "G_faint")
    F["ct1.margin_RUWE"] = r.get(CT1_J, "rule", "carriers", "RUWE")
    F["ct1.collapse_theta_chi2"] = r.get(CT1_J, "rule", "collapse_theta", "chi2")
    F["ct1.collapse_theta_k"] = _f(r.get(CT1_J, "rule", "collapse_theta", "k"))
    F["ct1.collapse_theta_p"] = r.get(CT1_J, "rule", "collapse_theta", "p")
    F["ct1.collapse_s_p"] = r.get(CT1_J, "rule", "collapse_s", "p")
    # CT1_J: close/classes/CLS_combined/close[0..1] (close STRADDLE - SAME)
    F["ct1.straddle_close"] = r.get(CT1_J, "close", "classes", "CLS_combined", "close")[0]
    F["ct1.straddle_close_err"] = r.get(CT1_J, "close", "classes", "CLS_combined", "close")[1]
    F["ct1.word_rule"] = r.get(CT1_J, "rule", "word")
    # CT1_R regex: "**NO WORD: twins TS (read PHYSICAL in 6 of 10 skies) and TC (5 of 10) failed."
    m = re.search(r"\*\*(NO WORD): twins TS \(read PHYSICAL in ([0-9]+) of ([0-9]+) skies\) and TC \(([0-9]+) of ([0-9]+)\)",
                  r.t(CT1_R))
    if m is None:
        raise KeyError("ct1 word sentence not found")
    F["ct1.word"] = m.group(1)
    F["ct1.twin_TS"] = _f(m.group(2))
    F["ct1.twin_TC"] = _f(m.group(4))
    F["ct1.twin_n"] = _f(m.group(3))
    # CT1_J: twins/reads/TS[*]/word (count of PHYSICAL reads, as a cross-check of the RESULT.md count)
    F["ct1.twin_TS.json_count"] = _f(sum(1 for x in r.get(CT1_J, "twins", "reads", "TS")
                                         if x["word"] == "EXCESS FOLLOWS PHYSICAL SEPARATION"))
    F["ct1.twin_TC.json_count"] = _f(sum(1 for x in r.get(CT1_J, "twins", "reads", "TC")
                                         if x["word"] == "EXCESS FOLLOWS PHYSICAL SEPARATION"))
    # CT1: criteria commit = CT1_J criteria_commit; code commit = CT1_R regex "Code and outputs <hash>."
    F["ct1.criteria_commit"] = r.get(CT1_J, "criteria_commit")
    F["ct1.code_commit"] = r.rx(CT1_R, r"Code and outputs ([0-9a-f]{10})")
    # CT1 result commit: NOT in any file; git log -1 on CT1_R (the ledger's definition of a result commit)
    F["ct1.result_commit"] = _git_last_commit(root, CT1_R)
    F["ct1.folder"] = os.path.dirname(CT1_R) + "/"

    # ---- DR4FR1 ----
    # FR1_J: 0.3-30/UV/X13/rot/size, sigma, n; word/X13_rot_err_max; word/word
    x13 = r.get(FR1_J, "0.3-30", "UV", "X13", "rot")
    F["fr1.x13_omega"] = x13["size"]
    F["fr1.x13_sigma"] = x13["sigma"]
    F["fr1.x13_err"] = r.get(FR1_J, "word", "X13_rot_err_max")
    F["fr1.word"] = r.get(FR1_J, "word", "word")
    # FR1_O regex on the X13 line with n = 0.3-30/UV/X13/rot/n: "|w| 0.0061 = 0.004 / 0.011 km/s"
    m = re.search(r"X13\s+%d \|.*?\|w\| %s = %s / %s km/s" % (x13["n"], NUM, NUM, NUM), r.t(FR1_O))
    if m is None:
        raise KeyError("fr1 X13 km/s line not found")
    F["fr1.kms150"] = _f(m.group(2))
    F["fr1.kms375"] = _f(m.group(3))
    F["fr1.criteria_commit"] = r.get(FR1_J, "criteria_commit")
    # FR1_R regex "Code and outputs: <hash>."
    F["fr1.code_commit"] = r.rx(FR1_R, r"Code and outputs: ([0-9a-f]{10})")
    # FR1 result commit: NOT in any file; git log -1 on FR1_R
    F["fr1.result_commit"] = _git_last_commit(root, FR1_R)
    F["fr1.folder"] = os.path.dirname(FR1_R) + "/"

    # ---- DR4BF1 ----
    # BF1: head/<f>/comb/delta, sigma, word; twins/<f>/TW2/pass
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        F["bf1.bright." + tag] = r.get(BF1, "head", ft, "comb", "delta")
        F["bf1.bright_err." + tag] = r.get(BF1, "head", ft, "comb", "sigma")
        F["bf1.word." + tag] = r.get(BF1, "head", ft, "comb", "word")
        F["bf1.twin_TW2_pass." + tag] = "PASS" if r.get(BF1, "twins", ft, "TW2", "pass") else "FAIL"

    # ---- DR4NZ1 ----
    # NZ1: words/<f>[0] (word); words/<f>[1] regex "excess_g +x = <frac>;"
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        w = r.get(NZ1, "words", ft)
        F["nz1.word." + tag] = w[0]
        m = re.search(r"excess_g " + NUM + r" = " + NUM + r";", w[1])
        F["nz1.frac." + tag] = _f(m.group(2))

    # ---- DR4BT1 ----
    # BT1: words/<f>/zA, zQ, word, rule_word; B1/slopes/meas/bA, sA; B1/slopes/companion/bA
    for tag, ft in (("c", "canonical"), ("a", "alt")):
        F["bt1.zA." + tag] = r.get(BT1, "words", ft, "zA")
        F["bt1.zQ." + tag] = r.get(BT1, "words", ft, "zQ")
        F["bt1.word." + tag] = r.get(BT1, "words", ft, "word")
        F["bt1.rule_word." + tag] = r.get(BT1, "words", ft, "rule_word")
    F["bt1.zA"] = F["bt1.zA.c"]
    F["bt1.zQ"] = F["bt1.zQ.c"]
    F["bt1.slope_meas"] = r.get(BT1, "B1", "slopes", "meas", "bA")
    F["bt1.slope_meas_err"] = r.get(BT1, "B1", "slopes", "meas", "sA")
    F["bt1.slope_companion"] = r.get(BT1, "B1", "slopes", "companion", "bA")
    F["bt1.twin_T2m_bQ"] = r.get(BT1, "twins", "T2m", "bQ")

    # ---- DR4PMA1 ----
    # PMA1_O regex (first DD(T3 - T1) line = whole catalogue): "DD(T3 - T1): r_b +0.0658 +- 0.0218 (+3.02 s)"
    m = re.search(r"DD\(T3 - T1\): r_b " + NUM + r" \+- " + NUM + r" \(" + NUM + r" s\)", r.t(PMA1_O))
    F["pma1.rb_dd"] = _f(m.group(1))
    F["pma1.rb_dd_err"] = _f(m.group(2))
    F["pma1.rb_sigma"] = _f(m.group(3))
    # PMA1_J: words/"whole catalogue"/r_b, gamma/<f>
    F["pma1.word_rb"] = r.get(PMA1_J, "words", "whole catalogue", "r_b")
    F["pma1.word_gamma.c"] = r.get(PMA1_J, "words", "whole catalogue", "gamma", "canonical")
    F["pma1.word_gamma.a"] = r.get(PMA1_J, "words", "whole catalogue", "gamma", "alt")

    # ---- DR4SR1 ----
    # SR1: words/<f>/TP6/W3
    F["sr1.word_tp6_w3"] = r.get(SR1, "words", "canonical", "TP6", "W3")
    F["sr1.word_tp6_w3.a"] = r.get(SR1, "words", "alt", "TP6", "W3")

    # ---- DR4JM1 ----
    # JM1_R regex: "z0 is 2.0-2.75 everywhere"
    m = re.search(r"z0 is " + NUM + r"-" + NUM + r" everywhere", r.t(JM1_R))
    F["jm1.boost_sigma_lo"] = _f(m.group(1))
    F["jm1.boost_sigma_hi"] = _f(m.group(2))
    # JM1_J: TP6_<f>/A/med, word
    F["jm1.A.c"] = r.get(JM1_J, "TP6_canonical", "A", "med")
    F["jm1.A.a"] = r.get(JM1_J, "TP6_alt", "A", "med")
    F["jm1.word_tp6.c"] = r.get(JM1_J, "TP6_canonical", "word")
    F["jm1.word_tp6.a"] = r.get(JM1_J, "TP6_alt", "word")

    # ---- RPC1 ----
    # RPC1: rows/PRIMARY/primary, gamma_mix, sigma_mix
    F["rpc1.word"] = r.get(RPC1, "rows", "PRIMARY", "primary")
    F["rpc1.gamma_mix"] = r.get(RPC1, "rows", "PRIMARY", "gamma_mix")
    F["rpc1.gamma_mix_err"] = r.get(RPC1, "rows", "PRIMARY", "sigma_mix")

    # ---- DR4EC1 ----
    # EC1: excess/close/E, sigma; rise/value, sigma; words/close, rise
    F["ec1.close"] = r.get(EC1, "excess", "close", "E")
    F["ec1.close_err"] = r.get(EC1, "excess", "close", "sigma")
    F["ec1.wide_minus_close"] = r.get(EC1, "rise", "value")
    F["ec1.wide_minus_close_err"] = r.get(EC1, "rise", "sigma")
    F["ec1.word_close"] = r.get(EC1, "words", "close")
    F["ec1.word_rise"] = r.get(EC1, "words", "rise")

    # ---- ASX1 ----
    # ASX1: primary/alpha, s_alpha, beta, s_beta; final_word; test2/G_faint/word
    F["asx1.alpha"] = r.get(ASX1, "primary", "alpha")
    F["asx1.alpha_err"] = r.get(ASX1, "primary", "s_alpha")
    F["asx1.beta"] = r.get(ASX1, "primary", "beta")
    F["asx1.beta_err"] = r.get(ASX1, "primary", "s_beta")
    F["asx1.word1"] = r.get(ASX1, "final_word")
    F["asx1.word2"] = r.get(ASX1, "test2", "G_faint", "word")

    # ---- DR4CP1 ----
    # CP1: fit_joint/par[0], err[0]; words/<f>
    F["cp1.R0"] = r.get(CP1, "fit_joint", "par")[0]
    F["cp1.R0_err"] = r.get(CP1, "fit_joint", "err")[0]
    F["cp1.word.c"] = r.get(CP1, "words", "canonical")
    F["cp1.word.a"] = r.get(CP1, "words", "alt")

    # ---- ledger rows: criteria commit, result commit, folder ----
    # LEDGER regex per "### <ROW>" block: "- Criteria commit: <h>", "- Result commit: <h>", "- Folder: `<path>`"
    rows = _ledger_rows(r.t(LEDGER))
    for pre, row in LEDGER_ROWS.items():
        crit, res, fold = rows[row]
        F[pre + ".criteria_commit"] = crit
        F[pre + ".result_commit"] = res
        F[pre + ".folder"] = fold
    return F


if __name__ == "__main__":
    out = facts(_root_default())
    json.dump(out, sys.stdout, indent=1)
    sys.stdout.write("\n")
