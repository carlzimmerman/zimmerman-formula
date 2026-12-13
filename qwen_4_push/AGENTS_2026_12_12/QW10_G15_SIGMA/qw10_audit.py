#!/usr/bin/env python3
"""QW10_G15_SIGMA — audit of the DR4 gamma_hat systematic budget (b) and its 0.020 floor.

Frozen question and audit tests: FROZEN_CRITERIA.md (committed alone before this file).
Read-only inputs (repo-relative); no network; no catalogue refit; footings never pooled.
Writes qw10_audit.out + QW10_G15_SIGMA_results.json in the lane folder (no absolute paths).

Run from anywhere:
  python3 -B qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/qw10_audit.py audit
  python3 -B qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/qw10_audit.py controls
  python3 -B qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA/qw10_audit.py twin T1 .. T8
"""
import sys
sys.dont_write_bytecode = True
import os
import json
import math
import hashlib
import re
import subprocess
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LANE = "qwen_4_push/AGENTS_2026_12_12/QW10_G15_SIGMA"

LADDER_REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json"
SCORER_REL = "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"
PREREG_REL = "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"
NOTE_REL = "prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md"
LOG_REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log"
O12R_REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/O12r.out"

PINS = {
    LADDER_REL: "fcf81c89b0378d97",
    SCORER_REL: "f5df0243fa7d4b56",
    "dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py": "5fc753c0e24d502b",
    PREREG_REL: "20677265fdace8e1",
    NOTE_REL: "e25be2cf54bdd933",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb",
    O12R_REL: "124f8aeab7a9e92f",
    LOG_REL: "4ff43eba1e320515",
}

ANCHOR = {"canonical": 1.1614, "alt": 1.1917}
GATE = {"canonical": 0.048, "alt": 0.058}
NEWTON, K, SYS_A, GUARD = 1.000, 3.0, 0.020, 1.23
FOOTINGS = ("canonical", "alt")
FIT_RE = re.compile(r"^\s*catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = (\S+) \+- (\S+)\s+\(", re.M)


def ab(rel):
    return os.path.join(ROOT, rel)


def text(rel):
    return open(ab(rel), "rb").read().decode("utf-8")


def sha16(rel):
    return hashlib.sha256(open(ab(rel), "rb").read()).hexdigest()[:16]


def load_ladder():
    return json.load(open(ab(LADDER_REL)))


def parse_pipeline():
    """gamma_hat and sigma_fit of the registered fit, from the record's own log (the label's inputs)."""
    g, s = {}, {}
    for m in FIT_RE.finditer(text(LOG_REL)):
        f = "canonical" if m.group(1) == "canonical" else "alt"
        g[f], s[f] = float(m.group(2)), float(m.group(3))
    if set(g) != set(FOOTINGS):
        raise SystemExit("pipeline log lacks a footing fit line")
    return g, s


def entries(d):
    """The four (b) entries, named, in the ladder's own committed coordinates."""
    g0 = d["base_gamma"]
    sh = d["shifts"]
    return [("base", g0),
            ("V1 R_chance<0.001", g0 + sh["V1 ladder: R_chance < 0.001"]),
            ("V2 sep 3-20 kAU", g0 + sh["V2 ladder: sep 3-20 kAU"]),
            ("V3 NSS-off seed-mean", d["seed_mean_entry"])]


def recompute(d):
    gl = entries(d)
    vals = [v for _, v in gl]
    mx = max(vals)
    mn = min(vals)
    spread = mx - mn
    return dict(entries=gl, max=mx, min=mn, argmax=[n for n, v in gl if v == mx],
                argmin=[n for n, v in gl if v == mn], spread=spread,
                b=max(SYS_A, 0.5 * spread), b_nofloor=0.5 * spread)



def jackknife(vals):
    n = len(vals)
    loo = [sum(x for j, x in enumerate(vals) if j != i) / (n - 1) for i in range(n)]
    m = sum(loo) / n
    return math.sqrt((n - 1) / n * sum((x - m) ** 2 for x in loo))


def sig_b(sf, sysv):
    return math.sqrt(sf * sf + sysv * sysv)


def rows(g, sf, sysv, anchor):
    """The frozen label rows of dr4_outcome_map.py, verbatim in semantics."""
    s = sig_b(sf, sysv)
    lf = (anchor - g) >= K * s
    sc = (g - NEWTON) >= K * s
    if lf and sc:
        return "BOTH_EXCLUDED", s
    if lf:
        return "LAW_FIRST_EXCLUDED", s
    if sc:
        return "SCREENED_EXCLUDED", s
    return "UNDECIDED", s


def label(f, g, sf, sysv, anchor=None):
    a = ANCHOR[f] if anchor is None else anchor
    s = sig_b(sf, sysv)
    if g > GUARD:
        return "GUARD_ZONE", s
    if g <= NEWTON - K * s:
        return "SUB_NEWTON_NO_VERDICT", s
    if sysv >= GATE[f]:
        return "UNDECIDED_GATE", s
    return rows(g, sf, sysv, a)


def audit_numbers():
    """Everything the report and the results JSON use. No printing here."""
    J = load_ladder()
    G, SF = parse_pipeline()
    O = {}
    for f in FOOTINGS:
        d = J[f]
        rc = recompute(d)
        b = d["b"]
        sf0 = d["base_sigma_fit"]
        sf1 = J["fits"][f + "|V1 ladder: R_chance < 0.001"]["sigma_fit"]
        shift = d["shifts"]["V1 ladder: R_chance < 0.001"]
        t = (ANCHOR[f] - G[f]) / K
        # double-count forms
        b_indep = math.sqrt(max(0.0, b * b - 0.25 * (sf0 * sf0 + sf1 * sf1)))
        b_nested = math.sqrt(max(0.0, b * b - 0.25 * abs(sf1 * sf1 - sf0 * sf0)))
        # scenarios
        gl2 = [("base", d["base_gamma"]),
               ("V2 sep 3-20 kAU", d["base_gamma"] + d["shifts"]["V2 ladder: sep 3-20 kAU"]),
               ("V3 NSS-off seed-mean", d["seed_mean_entry"])]
        v2 = [v for _, v in gl2]
        b_no_v1 = 0.5 * (max(v2) - min(v2))
        scen = {
            "S0_filed": b,
            "S1_drop_V1": max(SYS_A, b_no_v1),
            "S2_drop_floor_only": rc["b_nofloor"],
            "S3_drop_V1_and_floor": b_no_v1,
            "S4_nested_denoise": b_nested,
            "S5_indep_denoise_floor": max(SYS_A, b_indep),
            "S6_indep_denoise_floor015": max(0.015, b_indep),
            "S7_zero_systematic": 0.0,
        }
        st = {}
        for name, sysv in scen.items():
            lab_today, sb_today = label(f, G[f], SF[f], sysv)
            if sysv > 0:
                lab_inf, sb_inf = label(f, G[f], 0.0, sysv)
            else:
                lab_inf, sb_inf = label(f, G[f], 0.0, 0.0)
            st[name] = dict(sys=sysv, sigma_b=sb_today, z_A=(ANCHOR[f] - G[f]) / sb_today,
                            z_N=(G[f] - NEWTON) / sb_today, label=lab_today,
                            sigma_b_infN=sb_inf,
                            z_A_infN=((ANCHOR[f] - G[f]) / sb_inf) if sb_inf > 0 else float("inf"),
                            z_N_infN=((G[f] - NEWTON) / sb_inf) if sb_inf > 0 else float("inf"),
                            label_infN=lab_inf, pass_at_any_N=lab_inf == "LAW_FIRST_EXCLUDED")
        # lone-law-first interval
        lo = (G[f] - NEWTON) / K
        hi = (ANCHOR[f] - G[f]) / K
        O[f] = dict(
            gamma=G[f], sigma_fit=SF[f], anchor=ANCHOR[f], target=t, t=t,
            base_gamma=d["base_gamma"], base_sigma_fit=sf0, v1_sigma_fit=sf1, shift=shift,
            entries=rc["entries"], max_name=rc["argmax"], min_name=rc["argmin"],
            max_val=rc["max"], min_val=rc["min"],
            spread=rc["spread"], b=b, b_nofloor=rc["b_nofloor"], b_single_seed=d["b_single_seed"],
            b_indep=b_indep, b_nested=b_nested,
            shift_over_sf0=shift / sf0,
            shift_over_sd_indep=shift / math.sqrt(sf0 * sf0 + sf1 * sf1),
            shift_over_sd_nested=shift / math.sqrt(abs(sf1 * sf1 - sf0 * sf0)),
            sigma_b=sig_b(SF[f], b), z_A=(ANCHOR[f] - G[f]) / sig_b(SF[f], b),
            z_N=(G[f] - NEWTON) / sig_b(SF[f], b),
            label=label(f, G[f], SF[f], b)[0],
            floor_margin=b - SYS_A, b_over_floor=b / SYS_A,
            target_over_floor=t / SYS_A, floor_over_target=SYS_A / t,
            floor015_over_target=0.015 / t, b_over_target=b / t,
            defs={"a": J[f]["a"], "b": b, "e": J[f]["e"], "g2": J[f]["g2"], "c": rc["spread"]},
            defs_sigma_b={k: sig_b(SF[f], v) for k, v in
                          {"a": J[f]["a"], "b": b, "e": J[f]["e"], "g2": J[f]["g2"]}.items()},
            defs_z_A={k: (ANCHOR[f] - G[f]) / sig_b(SF[f], v) for k, v in
                      {"a": J[f]["a"], "b": b, "e": J[f]["e"], "g2": J[f]["g2"]}.items()},
            defs_label={k: label(f, G[f], SF[f], v)[0] for k, v in
                        {"a": J[f]["a"], "b": b, "e": J[f]["e"], "g2": J[f]["g2"]}.items()},
            scenarios=st,
            lone_lf_lo=lo, lone_lf_hi=hi, lone_lf_empty=hi < lo,
            midpoint=(ANCHOR[f] + NEWTON) / 2,
            pairs_if_zero_sys=7416.0 * (SF[f] / t) ** 2,
        )
    return J, O


# ------------------------------------------------------------------ audit
class Tee:
    def __init__(self, path):
        self.lines = []
        self.fh = open(path, "w", encoding="utf-8")

    def p(self, s=""):
        print(s)
        self.lines.append(s)
        self.fh.write(s + "\n")

    def close(self):
        self.fh.close()


def run_audit(write=True):
    J, O = audit_numbers()
    out = Tee(os.path.join(HERE, "qw10_audit.out"))
    p = out.p
    p("QW10_G15_SIGMA — audit of the DR4 (b) systematic budget and its 0.020 floor")
    p("kappa = 1/2 FITTED; footings never pooled; adopts nothing; changes no gate word.")
    p("inputs (repo-relative, read-only, sha256 pinned):")
    for rel, pin in PINS.items():
        p("  %s  %s  %s" % (pin, sha16(rel), rel))
    p("label inputs (the record's own registered fit, pipeline_dr4.log):")
    for f in FOOTINGS:
        p("  [%s] gamma_hat %r  sigma_fit %r  anchor %r  target (A-g)/3 %r"
          % (f, O[f]["gamma"], O[f]["sigma_fit"], O[f]["anchor"], O[f]["target"]))

    # A1
    p("\nA1 — reproduce (b), (e), (g2) from the committed components")
    for f in FOOTINGS:
        d = O[f]
        e_re = jackknife([v for _, v in d["entries"]])
        g2_re = math.sqrt(SYS_A ** 2 + J[f]["sigma_build"] ** 2)
        p("  [%s] entries: " % f + ", ".join("%s %r" % (n, v) for n, v in d["entries"]))
        p("  [%s] spread %r  b_recomputed %r  b_filed %r  |d| %r"
          % (f, d["spread"], d["b"], J[f]["b"], abs(d["b"] - J[f]["b"])))
        p("  [%s] e_filed %r  e_recomputed %r  |d| %r" % (f, J[f]["e"], e_re, abs(J[f]["e"] - e_re)))
        p("  [%s] g2_filed %r  g2_recomputed %r  |d| %r" % (f, J[f]["g2"], g2_re, abs(J[f]["g2"] - g2_re)))
        p("  [%s] sigma_b %r  z_N %r  z_A %r  label %s"
          % (f, d["sigma_b"], d["z_N"], d["z_A"], d["label"]))

    # A2
    p("\nA2 — endpoint decomposition")
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] max = %s at %r ; min = %s at %r" % (f, "/".join(d["max_name"]), d["max_val"], "/".join(d["min_name"]), d["min_val"]))
        p("  [%s] b - 0.5*(V1 - base) = %r" % (f, d["b"] - 0.5 * d["shift"]))

    # A3
    p("\nA3 — floor activity")
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] b %r - 0.020 %r = %r ; b with max() removed %r ; |d| %r ; b/floor %.6f"
          % (f, d["b"], SYS_A, d["floor_margin"], d["b_nofloor"],
             abs(d["b_nofloor"] - d["b"]), d["b_over_floor"]))

    # A4
    p("\nA4 — reductions already applied by the record")
    v6 = {}
    for line in text(O12R_REL).splitlines():
        m = re.match(r"\[(canonical|alt)\] seed-mean NSS-off entry .*spread ([\d.]+) -> ([\d.]+)", line)
        if m:
            v6[m.group(1)] = 0.5 * float(m.group(3))
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] single-seed b %r -> seed-mean b %r (Delta %+r); V6-included b (O12r, 4-dp quoted) %r"
          % (f, d["b_single_seed"], d["b"], d["b"] - d["b_single_seed"], v6.get(f)))

    # A5
    p("\nA5 — the double count: base variance in sigma_fit (weight 1) and in the half-spread (weight 1/4)")
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] sigma_fit(base) %r  sigma_fit(V1) %r  V1 shift %r" % (f, d["base_sigma_fit"], d["v1_sigma_fit"], d["shift"]))
        p("  [%s] shift/sigma_fit(base) %.6f ; shift/sqrt(s0^2+s1^2) [independence] %.6f ; shift/sqrt(|s1^2-s0^2|) [nested, Cov=s0^2] %.6f"
          % (f, d["shift_over_sf0"], d["shift_over_sd_indep"], d["shift_over_sd_nested"]))
        p("  [%s] b_indep %r [inadmissible: rung is a subsample] ; b_nested %r [admissible bound]"
          % (f, d["b_indep"], d["b_nested"]))

    # A6
    p("\nA6 — the floor's own decomposition (PREREG §1.5)")
    p("  linear 0.015 + 0.005 = %r (0.020 %s)" % (float(Fraction('0.015') + Fraction('0.005')),
                                                 "exact" if Fraction('0.015') + Fraction('0.005') == Fraction('0.02') else "NOT exact"))
    p("  quadrature sqrt(0.015^2+0.005^2) = %r" % math.sqrt(0.015 ** 2 + 0.005 ** 2))
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] target %r ; 0.020/target %.6f ; 0.015/target %.6f" % (f, d["target"], d["floor_over_target"], d["floor015_over_target"]))

    # A7
    p("\nA7 — filed definitions vs the PASS target")
    for f in FOOTINGS:
        d = O[f]
        for k in ("a", "b", "e", "g2"):
            v = d["defs"][k]
            p("  [%s] (%s) sigma_sys %r  sigma_b %r  z_A %.6f  sigma_sys/target %.6f  above target %s  label %s"
              % (f, k, v, d["defs_sigma_b"][k], d["defs_z_A"][k], v / d["target"], v > d["target"],
                 d["defs_label"][k]))
        p("  [%s] (c) full spread %r ; (d) 0.174 ; (f) %s quoted from NOTE_2026-10-22 A2"
          % (f, d["defs"]["c"], "0.085 / 0.099 / 0.131" if f == "canonical" else "0.070 / 0.086 / 0.122"))
        e = d["defs"]["e"]
        p("  [%s] smallest filed (a)/(b)/(e)/(g2) = %r ; 0.020 is NOT the smallest filed systematic: e < 0.020 = %s"
          % (f, e, e < SYS_A))

    # A8
    p("\nA8 — scenarios (sigma_sys, sigma_b, z_A, label; the any-N limit)")
    for f in FOOTINGS:
        d = O[f]
        for name in ("S0_filed", "S1_drop_V1", "S2_drop_floor_only", "S3_drop_V1_and_floor",
                     "S4_nested_denoise", "S5_indep_denoise_floor", "S6_indep_denoise_floor015",
                     "S7_zero_systematic"):
            s = d["scenarios"][name]
            p("  [%s] %-27s sys %r  sigma_b %r  z_A %.6f  label %-18s | N->inf: sigma_b %r  z_A %.6f  z_N %.6f  label %-18s PASS-any-N %s"
              % (f, name, s["sys"], s["sigma_b"], s["z_A"], s["label"], s["sigma_b_infN"], s["z_A_infN"],
                 s["z_N_infN"], s["label_infN"], "YES" if s["pass_at_any_N"] else "NO"))

    # A9
    p("\nA9 — PASS target and the reachability algebra")
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] target %r ; pairs at zero systematic (sigma_fit/target)^2*7416 = %.3f ; any-N PASS needs sigma_sys <= target"
          % (f, d["target"], d["pairs_if_zero_sys"]))

    # A9b — exact consequence beside the frozen tests (no word change)
    p("\nA9b — beside the frozen tests: the lone-law-first interval for sigma_b at the filed gamma_hat")
    for f in FOOTINGS:
        d = O[f]
        p("  [%s] lone LAW_FIRST needs (gamma-1)/3 < sigma_b <= (A-gamma)/3: (%r, %r] ; non-empty %s ; midpoint (A+1)/2 %r vs gamma %r"
          % (f, d["lone_lf_lo"], d["lone_lf_hi"], "YES" if not d["lone_lf_empty"] else "NO",
             d["midpoint"], d["gamma"]))
    p("  Exact consequence: at the filed central values the PASS word is unreachable for EVERY sigma_b (hence every N,")
    p("  every systematic, every floor). As sigma_b falls the label moves UNDECIDED -> SCREENED_EXCLUDED -> BOTH_EXCLUDED,")
    p("  both FAIL words. Reducing the floor cannot buy G15's PASS branch; it can only reach the FAIL branch (alt first).")

    # word
    adm = {f: max(0.015, O[f]["b_nested"]) for f in FOOTINGS}
    conc = {f: max(0.015, O[f]["b_indep"]) for f in FOOTINGS}
    red = any(adm[f] <= O[f]["target"] for f in FOOTINGS)
    word = "FLOOR-REDUCIBLE" if red else "FLOOR-IRREDUCIBLE"
    p("\nWORD: %s" % word)
    for f in FOOTINGS:
        p("  [%s] largest admissible reduction: sigma_sys %r (filed %r) ; target %r ; above target %s ; z_A %.6f"
          % (f, adm[f], O[f]["b"], O[f]["target"], adm[f] > O[f]["target"],
             (ANCHOR[f] - O[f]["gamma"]) / sig_b(O[f]["sigma_fit"], adm[f])))
        p("  [%s] maximal conceivable (independence de-noise + floor 0.015): sigma_sys %r ; above target %s ; z_A %.6f ; N->inf label %s"
          % (f, conc[f], conc[f] > O[f]["target"],
             (ANCHOR[f] - O[f]["gamma"]) / sig_b(O[f]["sigma_fit"], conc[f]),
             label(f, O[f]["gamma"], 0.0, conc[f])[0]))
    p("  G15 row word, unchanged: CANNOT BE DECIDED WITH DATA IN HAND (both footings); the filed label is UNDECIDED.")
    out.close()

    res = dict(
        lane="QW10_G15_SIGMA", wave="qwen_4_push wave 2026-12-12",
        word=word, g15_row_word="CANNOT BE DECIDED WITH DATA IN HAND",
        adopted_nothing=True, changes_no_gate_word=True,
        inputs={rel: {"sha256_16": sha16(rel), "pin_frozen": pin} for rel, pin in PINS.items()},
        footings=O,
        admissible_reduction=adm, maximal_conceivable=conc,
        pass_reachable_at_any_N={f: any(s["pass_at_any_N"] for s in O[f]["scenarios"].values()) for f in FOOTINGS},
        note=("The (b) budget is ladder-driven, not floor-driven. b_indep is printed as a bound only; "
              "V1/V2 are nested subsamples of the base, so the independence subtraction is inadmissible. "
              "The lone-law-first interval is empty at the filed central values: no sigma_b yields PASS."),
    )
    with open(os.path.join(HERE, "QW10_G15_SIGMA_results.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, default=lambda x: None)
    return res


# ------------------------------------------------------------------ controls
def controls():
    out = Tee(os.path.join(HERE, "qw10_controls.out"))
    p = out.p
    checks = []

    def T(cid, ok, detail):
        checks.append((cid, bool(ok), detail))
        p("  [%s] %s  -- %s" % ("PASS" if ok else "FAIL", cid, detail))

    J, O = audit_numbers()
    G, SF = parse_pipeline()

    # C1 exact (b)
    d1 = max(abs(O[f]["b"] - J[f]["b"]) for f in FOOTINGS)
    T("C1 (b) rebuilt from components", d1 == 0.0, "max|d| = %r" % d1)

    # C2 sigma_b / edges / z exact, mirrored arithmetic
    d2 = 0.0
    for f in FOOTINGS:
        s = math.sqrt(SF[f] ** 2 + J[f]["b"] ** 2)
        ref = [s, ANCHOR[f] - K * s, 1 + K * s, 1 - K * s,
               (G[f] - 1) / s, (ANCHOR[f] - G[f]) / s]
        got = [O[f]["sigma_b"], ANCHOR[f] - K * O[f]["sigma_b"], 1 + K * O[f]["sigma_b"],
               1 - K * O[f]["sigma_b"], O[f]["z_N"], O[f]["z_A"]]
        d2 = max(d2, max(abs(a - b) for a, b in zip(ref, got)))
    T("C2 sigma_b, 4 edges, z_N, z_A from filed inputs", d2 == 0.0, "max|d| = %r" % d2)

    # C3 scorer cross-check
    scratch = os.path.join(HERE, "_scratch")
    os.makedirs(scratch, exist_ok=True)
    json_out = os.path.join(scratch, "qw10_scorer.json")
    cmd = [sys.executable, "-B", ab(SCORER_REL), "--gamma",
           "canonical=%r,alt=%r" % (G["canonical"], G["alt"]),
           "--sigma-fit", "canonical=%r,alt=%r" % (SF["canonical"], SF["alt"]),
           "--sigma-json", ab(LADDER_REL), "--tag", "QW10_C3", "--json-out", json_out]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
    ok3 = r.returncode == 0
    detail3 = "exit %d" % r.returncode
    if ok3:
        rep = json.load(open(json_out))
        d3 = 0.0
        words_ok = True
        for f in FOOTINGS:
            rr = rep["footings"][f]
            words_ok = words_ok and rr["label"] == O[f]["label"] and rr["label"] == "UNDECIDED"
            d3 = max(d3, abs(rr["sigma_b"] - O[f]["sigma_b"]),
                     abs(rr["edge_law_first_excluded_if_le"] - (ANCHOR[f] - K * O[f]["sigma_b"])),
                     abs(rr["edge_screened_excluded_if_ge"] - (1 + K * O[f]["sigma_b"])),
                     abs(rr["edge_sub_newton_le"] - (1 - K * O[f]["sigma_b"])),
                     abs(rr["z_from_newton"] - O[f]["z_N"]),
                     abs(rr["z_below_anchor"] - O[f]["z_A"]))
        ok3 = words_ok and d3 <= 1e-12
        detail3 += "; words exact %s; max|d| = %r" % (words_ok, d3)
    T("C3 record scorer run unchanged", ok3, detail3)

    # C4 scorer self-test and MUTATE
    r0 = subprocess.run([sys.executable, "-B", ab(SCORER_REL), "--self-test"], capture_output=True, text=True, cwd=ROOT)
    env = dict(os.environ); env["DP3_MUTATE"] = "1"
    r1 = subprocess.run([sys.executable, "-B", ab(SCORER_REL), "--self-test"], capture_output=True, text=True, cwd=ROOT, env=env)
    last = [x for x in r0.stdout.splitlines() if "/" in x and "checks pass" in x]
    T("C4 scorer --self-test exit 0, DP3_MUTATE=1 exit 1",
      r0.returncode == 0 and r1.returncode == 1,
      "exit %d / %d; %s" % (r0.returncode, r1.returncode, last[-1].strip() if last else ""))

    # C5 pins
    bad = [rel for rel, pin in PINS.items() if sha16(rel) != pin]
    T("C5 sha256 pins", not bad, "%d/%d match%s" % (len(PINS) - len(bad), len(PINS),
                                                    "" if not bad else "; mismatched " + ", ".join(bad)))

    # C6 PREREG 1.5 text
    txt = text(PREREG_REL)
    m1 = re.search(r"sigma_sys = 0\.02\*\* \(frozen allowance\)", txt)
    m2 = re.search(r"eccentricity-model\s+mismatch ±0\.015", txt)
    m3 = re.search(r"a0-footing spread ≤ 0\.005", txt)
    lin_ok = Fraction('0.015') + Fraction('0.005') == Fraction('0.020')
    ok6 = bool(m1 and m2 and m3) and lin_ok and math.sqrt(0.015 ** 2 + 0.005 ** 2) < 0.020
    T("C6 PREREG §1.5 floor text and arithmetic", ok6,
      "0.02 %s; 0.015 %s; 0.005 %s; linear exact %s; quadrature %r"
      % (bool(m1), bool(m2), bool(m3), lin_ok, math.sqrt(0.015 ** 2 + 0.005 ** 2)))

    # C7 endpoint identity
    ok7 = all(O[f]["max_name"] == ["V1 R_chance<0.001"] and O[f]["min_name"] == ["base"]
              and O[f]["b"] == 0.5 * O[f]["shift"] for f in FOOTINGS)
    T("C7 max = V1, min = base, b = 1/2 shift", ok7,
      "; ".join("[%s] b %r vs %r" % (f, O[f]["b"], 0.5 * O[f]["shift"]) for f in FOOTINGS))

    # C8 target identity
    d8 = 0.0
    for f in FOOTINGS:
        A = Fraction('1.1614') if f == "canonical" else Fraction('1.1917')
        g = Fraction('1.1375') if f == "canonical" else Fraction('1.1575')
        t_exact = float((A - g) / 3)
        d8 = max(d8, abs(O[f]["target"] - t_exact))
    T("C8 t = (A - gamma_hat)/3", d8 <= 1e-15, "max|d| = %r; t = %r / %r"
      % (d8, O["canonical"]["target"], O["alt"]["target"]))

    # C9 every filed definition above target; smallest named
    ok9 = True
    det9 = []
    for f in FOOTINGS:
        mins = min(O[f]["defs"]["a"], O[f]["defs"]["b"], O[f]["defs"]["e"], O[f]["defs"]["g2"])
        ok9 = ok9 and mins > O[f]["target"]
        det9.append("[%s] smallest %r > target %r: %s" % (f, mins, O[f]["target"], mins > O[f]["target"]))
    T("C9 every filed (a)/(b)/(e)/(g2) above target", ok9, "; ".join(det9))

    # C10 (e) and (g2) exact
    d10 = 0.0
    for f in FOOTINGS:
        d10 = max(d10, abs(jackknife([v for _, v in O[f]["entries"]]) - J[f]["e"]),
                  abs(math.sqrt(SYS_A ** 2 + J[f]["sigma_build"] ** 2) - J[f]["g2"]))
    T("C10 (e) jackknife and (g2) rebuilt", d10 == 0.0, "max|d| = %r" % d10)

    npass = sum(1 for _, ok, _ in checks if ok)
    p("  %d/%d controls pass" % (npass, len(checks)))
    out.close()
    return 0 if npass == len(checks) else 1


# ------------------------------------------------------------------ twins
def twin(tid):
    J, O = audit_numbers()
    G = {f: O[f]["gamma"] for f in FOOTINGS}
    c, a = O["canonical"], O["alt"]
    t_c, t_a = c["target"], a["target"]
    adm = {f: max(0.015, O[f]["b_nested"]) for f in FOOTINGS}
    conc = {f: max(0.015, O[f]["b_indep"]) for f in FOOTINGS}
    z_adm = {f: (ANCHOR[f] - G[f]) / sig_b(O[f]["sigma_fit"], adm[f]) for f in FOOTINGS}
    print("TWIN %s" % tid)
    if tid == "T1":
        claim = all(abs(O[f]["b"] - SYS_A) <= 1e-12 for f in FOOTINGS)
        print("  claim: sigma_sys(b) is the 0.020 floor on both footings")
        print("  actual: b = %r / %r ; b - 0.020 = %r / %r" % (c["b"], a["b"], c["floor_margin"], a["floor_margin"]))
    elif tid == "T2":
        claim = all(O[f]["b_nofloor"] < O[f]["b"] for f in FOOTINGS)
        print("  claim: removing the max(0.020,.) floor lowers sigma_sys(b)")
        print("  actual: b_nofloor = %r / %r ; b = %r / %r ; |d| = %r / %r"
              % (c["b_nofloor"], a["b_nofloor"], c["b"], a["b"],
                 abs(c["b_nofloor"] - c["b"]), abs(a["b_nofloor"] - a["b"])))
    elif tid == "T3":
        claim = all(O[f]["shift_over_sf0"] <= 1.0 for f in FOOTINGS)
        print("  claim: the V1 shift is within 1 sigma_fit on both footings")
        print("  actual: shift/sigma_fit = %.6f / %.6f" % (c["shift_over_sf0"], a["shift_over_sf0"]))
    elif tid == "T4":
        claim = all(O[f]["b_indep"] == 0.0 and O[f]["b_nested"] == 0.0 for f in FOOTINGS)
        print("  claim: the half-spread is pure noise, de-noising to 0 on both footings")
        print("  actual: b_indep = %r / %r ; b_nested = %r / %r"
              % (c["b_indep"], a["b_indep"], c["b_nested"], a["b_nested"]))
    elif tid == "T5":
        claim = 0.015 < t_c
        print("  claim: striking the cross-footing 0.005 brings the floor below the canonical target")
        print("  actual: 0.015 vs target %r ; 0.015/target = %.6f" % (t_c, 0.015 / t_c))
    elif tid == "T6":
        claim = any(z_adm[f] >= 3.0 for f in FOOTINGS)
        print("  claim: an A5/A6-admissible correction lifts z_A to >= 3")
        print("  actual: admissible sigma_sys %r / %r ; z_A %.6f / %.6f"
              % (adm["canonical"], adm["alt"], z_adm["canonical"], z_adm["alt"]))
    elif tid == "T7":
        claim = all(conc[f] <= O[f]["target"] for f in FOOTINGS)
        print("  claim: a PASS is reachable at any N after the maximal conceivable correction")
        print("  actual: max conceivable sigma_sys %r / %r vs targets %r / %r"
              % (conc["canonical"], conc["alt"], t_c, t_a))
    elif tid == "T8":
        claim = c["defs"]["e"] < t_c
        print("  claim: the smallest filed systematic (e) is below the canonical PASS target")
        print("  actual: (e) canonical %r vs target %r ; ratio %.6f"
              % (c["defs"]["e"], t_c, c["defs"]["e"] / t_c))
    else:
        raise SystemExit("unknown twin %s" % tid)
    if claim:
        print("  TWIN PASSES — the criteria are wrong")
        return 0
    print("  TWIN BITES (claim false on content)")
    return 1


def main(argv):
    if not argv or argv[0] == "audit":
        run_audit()
        return 0
    if argv[0] == "controls":
        return controls()
    if argv[0] == "twin":
        if len(argv) != 2:
            raise SystemExit("usage: qw10_audit.py twin T1..T8")
        return twin(argv[1])
    raise SystemExit("usage: qw10_audit.py [audit|controls|twin T#]")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
