#!/usr/bin/env python3
"""RHOC2 lane G16: pins, re-derived words, PASS reachability, commit order, planted mutations.

Read-only on the repository (reads files, runs read-only `git log` / `git grep`). Writes nothing itself;
stdout is captured to g16_check.out (normal) and g16_check_MUTATE.out (G16_MUTATE=1).
Normal run: exit 0 iff every check passes. G16_MUTATE=1: planted errors must be caught, exit 1.
Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
import subprocess
import sys

from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = os.environ.get("G16_MUTATE") == "1"
FOOT = ("canonical", "alt")
fails = []


def check(tag, ok, msg):
    print(f"{'PASS' if ok else 'FAIL'} {tag}: {msg}")
    if not ok:
        fails.append(tag)


# ---------------------------------------------------------------- A. pins (file:line excerpt)
PR = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
A1 = "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md"
D09 = "closure_2026_12_08/CARLS_DECISION_2026-12-09_G16_KILL_NEEDS_A_SURVIVOR.md"
D09B = "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md"
D07N = "closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md"
D24B = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md"
ROW = "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/G16_ROW_2026-12-07n.md"
RR = "prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21_ROUND_READING.md"
RKZ3R = "closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md"
RKZ3S = "closure_2026_12_07/RKZ3_vertical_bracket_settled_census/rkz3_stage2.out"
RKZ4R = "closure_2026_12_08/RKZ4_vertical_force_radial_profile/RESULT.md"
RKZ4S = "closure_2026_12_08/RKZ4_vertical_force_radial_profile/rkz4_stage2.out"
FRZ1 = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
QW10 = "qwen_4_push/AGENTS_2026_12_12/QW10_G16_VC/REPORT.md"
QW9 = "qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/REPORT.md"
DPSR = "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md"
DPSG = "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/dps1_grade.out"
FC = "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md"
SW19 = "deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md"
L6R = "closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/RESULT.md"
L6F = "closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/FROZEN_CRITERIA.md"
L7R = "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/RESULT.md"
L7V = "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/VALUES.md"
RTS1 = "closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md"
RH1 = "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md"
RH2F = "closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md"

PINS = [
    ("PR244", PR, 244, "## 7. G16, the Milky Way's vertical field from pulsar accelerations"),
    ("PR251", PR, 251, "Data already used: the 69 open rows"),
    ("PR252", PR, 252, "RKZ2 / RKZ3 local K_z rows; RKZ4's 43 rows of one source."),
    ("PR254", PR, 254, "**(a) Deciding data, D16 (not yet used in any grade).**"),
    ("PR255", PR, 255, "(ii) a vertical-force profile K_z(R, |z|) derived from"),
    ("PR256", PR, 256, "by a published analysis (not RKZ4's source)"),
    ("PR259", PR, 259, "Before D16's measured values are read"),
    ("PR261", PR, 261, "seals measured values as PSR1 did, opening only names, positions, distances and errors"),
    ("PR263", PR, 263, "CONSISTENT (p >= 0.05), EXCLUDED (p < 0.0027), else NEITHER."),
    ("PR267", PR, 267, "| bracket (all three readings) | predicted halo | G16, form B | like for like |"),
    ("PR275", PR, 275, "A blind CONSISTENT for RM-v does not make G16 PASSES under this table."),
    ("PR276", PR, 276, "(G16-P) allow PASSES only once an equation of the record fixes the round"),
    ("PR277", PR, 277, "shape and that one shape is graded blind on D16."),
    ("PR279", PR, 279, "The exact-field FAILS printed beside"),
    ("PR280", PR, 280, "alt-footing reading (information)."),
    ("A1_28", A1, 28, "counts only if at least one comparison model"),
    ("A1_29", A1, 29, "If every model is excluded, the set reads NOT DECIDED."),
    ("A1_32", A1, 32, "is still open."),
    ("D09_9", D09, 9, "If every model graded on that set is excluded, the set reads NOT DECIDED for G16."),
    ("D09_18", D09, 18, "This decision covers kills only."),
    ("D09b_9", D09B, 9, "now bind"),
    ("D09b_13", D09B, 13, "option G16-P. A blind pass may give PASSES only once an equation of the record fixes the round reading's shape and that shape is graded blind."),
    ("D07n_25", D07N, 25, "alone is excluded on the alt footing (4.1)"),
    ("D07n_38", D07N, 38, "NOT DECIDED for form B"),
    ("D07n_41", D07N, 41, "only one of the three was graded by PSR1."),
    ("D07n_52", D07N, 52, "No equation of the record produces a round reading."),
    ("D24b_26", D24B, 26, "**Vertical rows: form B does not fix them.**"),
    ("D24b_30", D24B, 30, "on a row if the measurement sits at d >= 3 from the whole bracket"),
    ("D24b_32", D24B, 32, "never read as support for form B."),
    ("ROW56", ROW, 56, "gives no way to PASSES"),
    ("ROW68", ROW, 68, "on alt it reads EXCLUDED (vertical) at the"),
    ("RR3", RR, 3, "form B's prediction for the vertical Milky Way rows of CFG553 is the **round reading**"),
    ("RR8", RR, 8, "is no longer form B's local prediction"),
    ("RR10", RR, 10, "**Made after the data were seen.**"),
    ("RR15", RR, 15, "It is a data-led choice of reading, not a blind prediction"),
    ("RR19", RR, 19, "MWB1's vertical kill bracket (the union of RM-v, RM-φ and PD) is unchanged."),
    ("RR25", RR, 25, "| P1 Σ(1.1), canonical | RM-φ 64.78–75.79, RM-v 68.25–79.87 | 66.0 ± 4.5 |"),
    ("RR26", RR, 26, "| P1 Σ(1.1), alt | RM-φ 66.06–77.18, RM-v 69.66–81.41 | 66.0 ± 4.5 |"),
    ("RR27", RR, 27, "| P3 ρ_dark, canonical | union 0.00647–0.00882 M☉ pc⁻³ | 0.0117 ± 0.0008 |"),
    ("RR28", RR, 28, "| P3 ρ_dark, alt | union 0.00729–0.00983 M☉ pc⁻³ | 0.0117 ± 0.0008 | 2.3σ above: NO VERDICT |"),
    ("RR32", RR, 32, "No other gate word moves."),
    ("RKZ3R53", RKZ3R, 53, "| P | alt | 0 | 0 | 1.44 | 4.14 | 0 | NO VERDICT | LEVEL, CANNOT PREFER |"),
    ("RKZ3R60", RKZ3R, 60, "**alt EXCLUDED (vertical), PREDICTED HALO PREFERRED** (4.14 at P, 3.90 at Pa)"),
    ("RKZ3R107", RKZ3R, 107, "Not blind in the strict sense: P and Pa were known before the lane opened."),
    ("RKZ3R29", RKZ3R, 29, "| H1 s- | 40.37 |"),
    ("RKZ3R37", RKZ3R, 37, "| H3 s+ | 53.17 |"),
    ("RKZ3S6", RKZ3S, 6, "bands: RMv 50.55-65.07 | EF 71.22-81.26 | RMphi 47.56-61.94 | H 52.56-69.11"),
    ("RKZ3S15", RKZ3S, 15, "bands: RMv 51.67-66.45 | EF 75.52-85.44 | RMphi 48.53-63.22 | H 52.56-69.11"),
    ("RKZ3S17", RKZ3S, 17, "W1 kill-only on the bracket: NO VERDICT for form B"),
    ("RKZ3S21", RKZ3S, 21, "W3 EF alone: EXCLUDED (vertical)"),
    ("RKZ4R13", RKZ4R, 13, "| alt | **EXCLUDED (vertical)** at E1; **NO VERDICT** at E2: **DEPENDS ON THE ERROR ADOPTED**"),
    ("RKZ4R31", RKZ4R, 31, "| RM-v (round) | 97.3 excluded | 85.7 excluded | 78.1 excluded | 69.0 |"),
    ("RKZ4R32", RKZ4R, 32, "| RM-phi (round) | 130.5 excluded | 115.7 excluded | 104.6 excluded | 92.8 excluded |"),
    ("RKZ4R33", RKZ4R, 33, "| exact field (disc-hugging) | 71.2 | 79.4 excluded | 59.0 | 66.2 |"),
    ("RKZ4R34", RKZ4R, 34, "| predicted halo (best of four masses) | 70.3 | 70.3 | 57.6 | 57.6 |"),
    ("RKZ4R35", RKZ4R, 35, "| Newton on the baryons alone | 270 excluded | 270 excluded | 216 excluded | 216 excluded |"),
    ("RKZ4S3", RKZ4S, 3, "p line 0.0027: chi2 > 73.3"),
    ("FRZ1_55", FRZ1, 55, "alt excluded at 4.1 (RKZ3)"),
    ("FRZ1_59", FRZ1, 59, "No word here reads PASSES by rewording a gate after its grade"),
    ("QW10_27", QW10, 27, "**-23.2778 / -24.3563 km/s = 4.66x / 4.87x** the frozen 5 km/s"),
    ("QW9_14", QW9, 14, "every one of those conditions is a READING, not an equation of the record"),
    ("QW9_21", QW9, 21, "**q_rho = 0.668248 canonical / 0.664038 alt** against the frozen kill `q_rho < 0.70`"),
    ("DPSR29", DPSR, 29, "| canonical | 12.4-14.3 | 12.2-13.7 | 12.8-14.3 | 12.5-14.6 | 11.8-13.1 | all three EXCLUDED | EXCLUDED |"),
    ("DPSR30", DPSR, 30, "| alt | 12.5-14.4 | 12.2-13.9 | 13.0-14.6 | 12.5-14.6 | 11.8-13.1 | all three EXCLUDED | EXCLUDED |"),
    ("DPSR33", DPSR, 33, "No equation on the record fixes the round shape, so PASSES cannot be reached under G16-P."),
    ("DPSR46", DPSR, 46, "**calibration-independent subset (J1518+4904 alone)** | nothing excluded (p 0.18 to 0.36)"),
    ("DPSG103", DPSG, 103, "RM-v alone (information) CONSISTENT"),
    ("FC19", FC, 19, "**Reachable maximum: 14/17** (14 PASSES / 1 FAIL G10c / 1 NOT DECIDED G16"),
    ("FC538", FC, 538, "**QW7D_G16_SHAPE: G16-OPEN.** No unique round shape exists."),
    ("FC544", FC, 544, "one-equation statement is shown not to be an equation of the record."),
    ("FC913", FC, 913, "| G16 | **NOT DECIDED** |"),
    ("FC970", FC, 970, "**B1 blind = NO** (unsealed 2026-12-09) and **B2 independent = NO**"),
    ("FC975", FC, 975, "**G16-P unreachable on both halves"),
    ("FC1055", FC, 1055, "**Blind independent pulsar accelerations — no new sample has arrived.**"),
    ("FC1181", FC, 1181, "**D16 NOT ARRIVED**"),
    ("SW19_252", SW19, 252, "| **G16** | **NOT ARRIVED**"),
    ("L6R49", L6R, 49, "That is 5.6σ and 6.3σ above Khoperskov's 66.0 ± 4.5."),
    ("L6R51", L6R, 51, "It matches CFG553's sealed PD band (84.6–95.5 / 89.2–100.3)."),
    ("L6R52", L6R, 52, "MWB1 reads P1_Kz11_R0 as NO VERDICT only because the kill bracket also contains the round readings"),
    ("L6F13", L6F, 13, "arXiv:2612.26826, submitted 2026-12-16"),
    ("L7R13", L7R, 13, "Σ1.1 = 64.5 ± 2.75 M⊙ pc⁻² (Khoperskov et al., Table C.1, slow) | **NO VERDICT FOR FORM B** | **NO VERDICT FOR FORM B** |"),
    ("L7R78", L7R, 78, "With the slow solution's own 68% interval the exclusion also holds on alt (3.03σ)."),
    ("L7V49", L7V, 49, "Σ1.1 [M⊙ pc−2]           64.5   61.5–67.0    68.0   65.4–70.5"),
    ("L7V53", L7V, 53, "Σ1.1 = Kz (1.1 kpc)/2πG; vc at Rref in the axisymmetric part of the potential."),
    ("RTS1_206", RTS1, 206, "so no static solution of the action yields the law in galaxies"),
    ("README30", "README.md", 30, "| G16 | NOT DECIDED | pulsar line-of-sight accelerations: every model graded is excluded, Newton included; waits a blind, independent sample |"),
    ("RH1_56", RH1, 56, "| G16 | NOT DECIDED |"),
]
if MUT:  # planted wrong excerpt: a PASS row in the frozen table
    PINS.append(("MUT_PIN", PR, 269, "| all three excluded | excluded | PASSES |"))

_cache = {}


def line_of(path, n):
    if path not in _cache:
        with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
            _cache[path] = fh.read().split("\n")
    lines = _cache[path]
    return lines[n - 1] if 0 < n <= len(lines) else ""


print("RHOC2 lane G16 check" + (" (G16_MUTATE=1: planted errors must be caught)" if MUT else ""))
print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
print("== A. pins")
npin_ok = 0
for tag, path, n, ex in PINS:
    ok = ex in line_of(path, n)
    npin_ok += ok
    if not ok:
        check(tag, False, f"{path}:{n} excerpt not found")
check("A_pins", npin_ok == len(PINS), f"{npin_ok}/{len(PINS)} excerpts found at their lines")

# ---------------------------------------------------------------- B. the frozen 7(c) table has no PASS row
print("\n== B. PRX1 7(c) outcome table (PREREG_OPEN_ROWS.md:267-273)")
rows = [line_of(PR, n) for n in range(269, 274)]
if MUT:
    rows.append("| at least one survives | not excluded | PASSES | ONE SIDE PASSES |")  # planted
words_col = [r.split("|")[3].strip() for r in rows]
for r, w in zip(rows, words_col):
    print(f"   row: {r.strip()}  -> G16 word '{w}'")
check("B_no_pass_row", all("PASS" not in w for w in words_col) and len(words_col) >= 5,
      f"G16 column values {sorted(set(words_col))}; no PASS row")


# ---------------------------------------------------------------- C. the frozen outcome function
def g16_word(ex, halo_x, newton_x, is_d16, survivor_rule=True, bracket=("RMv", "RMphi", "EF")):
    """PRX1 7(c) table, with Carl's survivor rule of 12-09 (A1:28-29) ahead of its rows."""
    if not is_d16:
        return "NOT DECIDED (no D16)"
    all_x = all(ex[k] for k in bracket)
    if not all_x:
        return "NOT DECIDED"
    if survivor_rule and halo_x and newton_x:  # every comparison model excluded too
        return "NOT DECIDED (survivor rule)"
    return "FAILS, SHARED FAIL" if halo_x else "FAILS, FORM B ONLY"


def g16p_word(base, equation_on_record, graded_blind_on_d16, shape_consistent):
    """G16-P (Carl's decision 12-09b:13): PASSES only once an equation fixes the round shape and that
    shape is graded blind on D16. 'consistent' = PRX1 7(b)'s CONSISTENT (p >= 0.05), the only frozen
    pass-like statistic for G16 (PREREG_OPEN_ROWS.md:262-263); the table itself carries no PASS row."""
    if equation_on_record and graded_blind_on_d16 and shape_consistent and not base.startswith("FAILS"):
        return "PASSES"
    return base


print("\n== C0. the PASS word is unreachable on the frozen table, for every input")
words = set()
for bits in range(64):
    ex = {"RMv": bool(bits & 1), "RMphi": bool(bits & 2), "EF": bool(bits & 4)}
    w = g16_word(ex, bool(bits & 8), bool(bits & 16), bool(bits & 32))
    words.add(g16p_word(w, equation_on_record=False, graded_blind_on_d16=bool(bits & 32), shape_consistent=True))
check("C0_codomain", not any("PASS" in w for w in words),
      f"words reachable with no equation of the record: {sorted(words)}")
w_eq = g16p_word(g16_word({"RMv": False, "RMphi": False, "EF": False}, False, False, True), True, True, True)
print(f"   flip path (information): equation on record + blind D16 grade + CONSISTENT -> {w_eq}")
check("C0_flip_path", w_eq == "PASSES", "the only route to PASSES is G16-P's two preconditions together")

EQUATION_ON_RECORD = MUT  # planted in MUTATE: pretend an equation fixes the round shape
w_now = g16p_word(g16_word({"RMv": False, "RMphi": False, "EF": False}, False, False, True),
                  EQUATION_ON_RECORD, True, True)
check("C0_today", w_now != "PASSES",
      f"today, with no equation of the record (pins D07n_52, QW9_14, FC544, DPSR33): best word '{w_now}'")

# ---------------------------------------------------------------- C1. DPS1 word set (24 pulsars), both footings
print("\n== C1. DPS1 word set, 24 pulsars (dps1_grade.out:5-16), p line 0.0027 (vector, every row)")
N24 = 24
dps = {  # smallest chi2/N over census rows (the most favourable), dps1_grade.out lines 5-9 and 12-16
    "canonical": {"RMv": 12.42, "RMphi": 12.15, "EF": 12.82, "H": 12.50, "N": 11.79},
    "alt": {"RMv": 12.49, "RMphi": 12.20, "EF": 13.01, "H": 12.50, "N": 11.79},
}
for f in FOOT:
    if MUT and f == "canonical":
        dps[f]["N"] = 1.0  # planted: Newton survives
    pv = {k: chi2.sf(v * N24, N24) for k, v in dps[f].items()}
    ex = {k: pv[k] < 0.0027 for k in ("RMv", "RMphi", "EF")}
    w = g16_word(ex, pv["H"] < 0.0027, pv["N"] < 0.0027, True)
    w_aw = g16_word(ex, pv["H"] < 0.0027, pv["N"] < 0.0027, True, survivor_rule=False)
    print(f"   {f}: max p {max(pv.values()):.2e} | survivor rule (adopted): {w} | table as written: {w_aw}")
    check(f"C1_{f}", w == "NOT DECIDED (survivor rule)" and w_aw == "FAILS, SHARED FAIL",
          "matches DPSR29/30 and decision 12-09's two printed rows")

print("\n== C2. J1518+4904 alone (dps1_grade.out:97-109), N = 1")
j = {"canonical": {"RMv": 0.96, "RMphi": 0.93, "EF": 1.43, "H": 0.99, "N": 0.85},
     "alt": {"RMv": 0.97, "RMphi": 0.94, "EF": 1.51, "H": 0.99, "N": 0.85}}
for f in FOOT:
    pv = {k: chi2.sf(v, 1) for k, v in j[f].items()}
    ex = {k: pv[k] < 0.0027 for k in ("RMv", "RMphi", "EF")}
    w = g16_word(ex, pv["H"] < 0.0027, pv["N"] < 0.0027, True)
    rmv = "CONSISTENT" if pv["RMv"] >= 0.05 else ("EXCLUDED" if pv["RMv"] < 0.0027 else "NEITHER")
    print(f"   {f}: p RMv {pv['RMv']:.3f}, Newton {pv['N']:.3f} (largest) | word {w} | RM-v alone {rmv}")
    check(f"C2_{f}", w == "NOT DECIDED" and rmv == "CONSISTENT", "matches DPSG103 / DPSR46; no power (every model p > 0.18)")


def dscal(x, s, lo, hi):
    return max(0.0, lo - x, x - hi) / s


print("\n== C3. RKZ3, scalar K_z(R0, 1.1 kpc) (rkz3_stage2.out:6,15; RESULT.md:29-37); NOT D16 (PREREG:251-252)")
bands3 = {"canonical": {"RMv": (50.55, 65.07), "EF": (71.22, 81.26), "RMphi": (47.56, 61.94), "H": (52.56, 69.11)},
          "alt": {"RMv": (51.67, 66.45), "EF": (75.52, 85.44), "RMphi": (48.53, 63.22), "H": (52.56, 69.11)}}
newton3 = (40.37, 53.17)
for meas, (x, s) in (("P", (66.4, 2.2)), ("Pa", (67.55, 2.04))):
    for f in FOOT:
        b = dict(bands3[f])
        if MUT and f == "alt" and meas == "P":
            b["RMv"] = (x + 3.3 * s, 90.0)
            b["RMphi"] = (x + 3.3 * s, 90.0)  # planted: round readings moved past the line by margin + 10 %
        d = {k: dscal(x, s, *v) for k, v in b.items()}
        dn = dscal(x, s, *newton3)
        ex = {k: d[k] >= 3 for k in ("RMv", "RMphi", "EF")}
        w_if = g16_word(ex, d["H"] >= 3, dn >= 3, True)
        print(f"   {meas} {f}: d RMv {d['RMv']:.2f} RMphi {d['RMphi']:.2f} EF {d['EF']:.2f} halo {d['H']:.2f} "
              f"Newton {dn:.2f} | EF alone {'EXCLUDED' if ex['EF'] else 'not excluded'} | word if it were D16: {w_if}")
        check(f"C3_{meas}_{f}", w_if == "NOT DECIDED", "bracket survives; one reading's exclusion is not 'all three excluded'")
d_alt_ef = dscal(66.4, 2.2, 75.52, 85.44)
check("C3_alt_EF_4.14", abs(d_alt_ef - 4.14) < 0.01, f"alt exact field alone d = {d_alt_ef:.3f} (RKZ3R60 prints 4.14)")

print("\n== C4. RKZ4, 43-row K_z(R, 1.1 kpc) profile (RESULT.md:31-35); barred from D16 (PREREG:256), information (PREREG:280)")
line43 = chi2.isf(0.0027, 43)
check("C4_line", abs(line43 - 73.3) < 0.05, f"chi2 line for 43 rows at p = 0.0027: {line43:.2f} (RKZ4S3 prints 73.3)")
rk4 = {("E1", "canonical"): (97.3, 130.5, 71.2, 70.3, 270), ("E1", "alt"): (85.7, 115.7, 79.4, 70.3, 270),
       ("E2", "canonical"): (78.1, 104.6, 59.0, 57.6, 216), ("E2", "alt"): (69.0, 92.8, 66.2, 57.6, 216)}
exp3 = {("E1", "canonical"): "NOT DECIDED", ("E1", "alt"): "FAILS, FORM B ONLY",
        ("E2", "canonical"): "NOT DECIDED", ("E2", "alt"): "NOT DECIDED"}
exp_round = {("E1", "canonical"): "FAILS, FORM B ONLY", ("E1", "alt"): "FAILS, FORM B ONLY",
             ("E2", "canonical"): "FAILS, FORM B ONLY", ("E2", "alt"): "NOT DECIDED"}
for key, (rv, rp, ef, h, nw) in rk4.items():
    ex = {"RMv": rv > line43, "RMphi": rp > line43, "EF": ef > line43}
    w_bar = g16_word(ex, h > line43, nw > line43, False)
    w3 = g16_word(ex, h > line43, nw > line43, True)
    wr = g16_word(ex, h > line43, nw > line43, True, bracket=("RMv", "RMphi"))
    print(f"   {key[0]} {key[1]}: as frozen (not D16): {w_bar} | three-reading bracket if it were D16: {w3} "
          f"| round-only bracket (rule change) if it were D16: {wr}")
    check(f"C4_{key[0]}_{key[1]}", w_bar == "NOT DECIDED (no D16)" and w3 == exp3[key] and wr == exp_round[key],
          "re-derived from the pinned chi2 values")

print("\n== C5. Khoperskov et al. Sigma(|z|<1.1 kpc) at R0 (a single point, VALUES.md:49,53); not a profile, read before any G16 grade")
pd_band = {"canonical": (84.6, 95.5), "alt": (89.2, 100.3)}  # L6R51
round_b = {"canonical": {"RMphi": (64.78, 75.79), "RMv": (68.25, 79.87)},
           "alt": {"RMphi": (66.06, 77.18), "RMv": (69.66, 81.41)}}  # RR25, RR26
vals = {"envelope (decision, DR4LIT6)": (66.0, 4.5), "slow (Table C.1)": (64.5, 2.75), "fast (Table C.1)": (68.0, 2.55)}
for name, (x0, s) in vals.items():
    for f in FOOT:
        x = x0
        if MUT and name.startswith("envelope") and f == "canonical":
            x = 64.78 - 3.3 * s  # planted: below RM-phi by margin + 10 %
        d = {k: dscal(x, s, *v) for k, v in round_b[f].items()}
        d["EF"] = dscal(x, s, *pd_band[f])
        ex = {k: d[k] >= 3 for k in ("RMv", "RMphi", "EF")}
        w_if = g16_word(ex, False, True, True)
        print(f"   {name} {f}: x {x:.2f} +- {s} | d RMphi {d['RMphi']:.3f} RMv {d['RMv']:.3f} PD band {d['EF']:.2f} "
              f"| word if it were D16: {w_if}")
        check(f"C5_{name.split()[0]}_{f}", w_if == "NOT DECIDED", "a round reading survives")
for f, x, exp in (("canonical", 91.3, 5.6), ("alt", 94.3, 6.3)):
    z = (x - 66.0) / 4.5
    check(f"C5_PDfit_{f}", abs(z - exp) < 0.05, f"DR4LIT6 PD-fit column {x} -> {z:.2f} sigma (L6R49 prints {exp})")
for f, hi, exp in (("canonical", 0.00882, 3.6), ("alt", 0.00983, 2.3)):
    z = (0.0117 - hi) / 0.0008
    check(f"C5_P3_{f}", abs(z - exp) < 0.06, f"P3 local dark density (not K_z, not D16-type): {z:.2f} sigma above the round union (RR27/28)")

print("\n== C6. RHOC1's G16 pins, per footing")
for f, vr3, band, rho in (("canonical", 203.155111, 226.4329, 0.668248), ("alt", 207.372640, 231.7289, 0.664038)):
    miss = vr3 - band
    check(f"C6_{f}", abs(abs(miss) / 5.0 - (4.66 if f == "canonical" else 4.87)) < 0.01 and rho < 0.70,
          f"R3 V_c miss {miss:.4f} km/s = {abs(miss) / 5:.3f}x the 5 km/s; R1 q_rho {rho} < 0.70 by {0.70 - rho:.6f}")


# ---------------------------------------------------------------- D. commit order (read-only git)
def git(*args):
    return subprocess.run(["nice", "-n", "10", "git", "-C", ROOT, *args], capture_output=True, text=True).stdout


def first_add(path):
    out = git("log", "--diff-filter=A", "--format=%ct %h %ci", "--", path).strip().split("\n")
    rows_ = [r.split(" ", 2) for r in out if r]
    return min(rows_, key=lambda r: int(r[0])) if rows_ else None


print("\n== D. commit order (first commit that adds each file)")
order = [("PRX1 registration", PR), ("DPS1 criteria", "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/DPS1_CRITERIA.md"),
         ("DPS1 result", DPSR), ("survivor rule 12-09", D09), ("PRX1 addendum A1", A1), ("12-09b PRX1 adopted, G16-P", D09B),
         ("RKZ3 result", RKZ3R), ("decision 12-07n", D07N), ("DR4LIT6 charter (first file naming Khoperskov)", L6F),
         ("DR4LIT7 values read", L7V), ("DR4LIT6 audit result", L6R), ("round-reading decision 12-21", RR),
         ("RHOC2 frozen criteria", RH2F)]
t = {}
for name, path in order:
    fa = first_add(path)
    t[name] = int(fa[0]) if fa else None
    print(f"   {name}: {fa[1] + ' ' + fa[2] if fa else 'NOT COMMITTED'}  ({path})")
if MUT:
    t["round-reading decision 12-21"] = t["DR4LIT7 values read"] - 3600  # planted: decision before the values
pairs = [("PRX1 registration", "DPS1 criteria"), ("DPS1 criteria", "DPS1 result"), ("DPS1 result", "survivor rule 12-09"),
         ("survivor rule 12-09", "PRX1 addendum A1"), ("PRX1 addendum A1", "12-09b PRX1 adopted, G16-P"),
         ("RKZ3 result", "decision 12-07n"), ("DR4LIT6 charter (first file naming Khoperskov)", "DR4LIT7 values read"),
         ("DR4LIT7 values read", "round-reading decision 12-21"), ("DR4LIT6 audit result", "round-reading decision 12-21")]
for a, b in pairs:
    ok = t[a] is not None and t[b] is not None and t[a] < t[b]
    check(f"D_{a[:12]}<{b[:12]}", ok, f"'{a}' committed before '{b}'")

print("\n   committed criteria files naming Khoperskov (2612.26826), and whether any grades G16:")
hits = [h for h in git("grep", "-l", "2612.26826", "--", "*.md").split("\n") if h]
crit_g16 = []
for h in hits:
    txt = open(os.path.join(ROOT, h), encoding="utf-8").read()
    is_crit = "CRITERIA" in os.path.basename(h).upper()
    if is_crit:
        # a G16 mention that is only the board tally ("2 NOT DECIDED (G15, G16)") grades nothing
        g16_lines = [ln for ln in txt.split("\n") if "G16" in ln]
        grading = [ln for ln in g16_lines if "(G15, G16)" not in ln]
        print(f"   {h}: criteria file; G16 lines {len(g16_lines)}, of them other than the board tally {len(grading)}")
        for ln in g16_lines:
            print(f"      | {ln.strip()[:150]}")
        if grading:
            crit_g16.append(h)
check("D_no_G16_grade_on_Khoperskov", not crit_g16,
      "no committed criteria file freezes a G16 statistic on Khoperskov et al. (PRX1 7(b)'s sealed look-up was never run)")

print("\n== summary")
print(f"checks failed: {len(fails)}" + (f" -> {fails}" if fails else ""))
print("G16 word re-derived, both footings: NOT DECIDED (card word unchanged); PASS unreachable today on both footings.")
print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
sys.exit(1 if fails else 0)
