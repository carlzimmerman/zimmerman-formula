#!/usr/bin/env python3
# QW5_GATE_PATHS build: assembles the gate matrix and the ranked minimal paths.
# Every number is either copied from the cited record file or computed here from copied numbers.
# No network, no fabricated value. Writes gate_paths.json and prints a human-readable capture.
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
import json
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

# ---------------------------------------------------------------------------------------------
# Rows. line / measured are the record's own numbers; gap = line - measured, ratio = line/measured
# (uniform convention: positive gap = inside the line, negative = outside). None where the record
# prints a clause instead of a number.
# ---------------------------------------------------------------------------------------------
R = []


def row(**kw):
    R.append(kw)


row(id="G0a", parent="G0", is_parent=False, status="live",
    observable="one covariant, local action written and its static weak-field limit derived",
    frozen_rule="action written; static limit derived, not assumed (ARA3 FROZEN_CRITERIA section 3, G0)",
    word_can="PASSES", word_alt="PASSES",
    measured="static-limit residual <= 7e-40 (v3s + Pi^6, JCL1)",
    line=None, m_can=None, m_alt=None,
    requirement="an action whose static weak-field limit reproduces g^2/(a0+g) = g_N with residual <= 7e-40, and G0b's delivery",
    record_file="closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md",
    beside=["QW5_P_ELIM: the signed law is PROVED (scope); the force law is PROVED MODULO the free chart constant K = a0^2 (a free normalization, not a missing equation)"])

row(id="G0b", parent="G0", is_parent=False, status="scoped",
    observable="rule-6's charge delivered by the action's own clock flow at moving R3",
    frozen_rule="G0b stays FAILS until a lane with criteria frozen first derives rule 6's charge from the action's own clock flow (PRX1 section 8); no data row",
    word_can="NO-GO (PROVEN)", word_alt="NO-GO (PROVEN)",
    measured="D_3 = 0.08570 (QW4_G0B_FLUX); phase-average D_bar = 0.025495 / 0.023443 (QW5_G0B_PHASE); whole-share A5 = 0.603236 / 0.546476 (QW5_FORMATION_NORM)",
    line=1.0, m_can=0.08570, m_alt=0.07770, direction="at_least",
    requirement="D_3 >= 1 on both footings: delivered charge >= 5.41 x M_b inside R3, with a matched donor debit and energy balance; equivalently A5 = 5.41/(C_law/M_b) >= 1",
    record_file="closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
    beside=["QW5_G0B_PHASE: D_bar 0.025495 / 0.023443 vs 1 -> 39.2x / 42.7x short",
            "QW5_G0B_SURFACE: derived-surface D_3 0.09353 / 0.00419",
            "QW5_FORMATION_NORM: A5 = 0.603236 / 0.546476 -> 1.6577x / 1.8299x short; A* = 11.3 = 2.0887x the share"])

row(id="G1", parent="-", is_parent=False, status="live",
    observable="Cassini quadrupole |Q2| at g_ext = 1.778e-10 m/s^2",
    frozen_rule="|Q2| <= 5.2e-27 s^-2 on both footings, with an independent second calculation",
    word_can="PASSES", word_alt="PASSES",
    measured="max Q2 1.9e-34 s^-2 at L* 24 pc; second route 1.60865e-34 vs 1.60875e-34 (can), 1.36859e-34 vs 1.36898e-34 (alt)",
    line=5.2e-27, m_can=1.9e-34, m_alt=1.9e-34,
    requirement="|Q2| <= 5.2e-27 s^-2",
    record_file="rebuild_2026_10_22/AX1_action_for_law/v3s/README.md")

row(id="G2", parent="-", is_parent=False, status="live",
    observable="wide-binary gamma_v through the frozen estimator, 2-30 kAU, in Arm A's band",
    frozen_rule="gamma_v in [1.1614, 1.1814] canonical, [1.1917, 1.2267] alt (PRX1 section 3)",
    word_can="FAILS", word_alt="FAILS",
    measured="gamma_v - 1 = 8.1e-6 at 20 kAU (Newtonian on both footings)",
    line=0.1614, line_alt=0.1917, m_can=8.1e-6, m_alt=8.1e-6, direction="at_least",
    requirement="gamma_v - 1 in [0.1614, 0.1814] canonical; [0.1917, 0.2267] alt",
    record_file="cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md",
    beside=["retirement option G2-R if a registered D15 sample reads LAW_FIRST_EXCLUDED (PRX1 section 3): G2 leaves the tally as RETIRED, never as PASSES",
            "MUT1best (canonical) meets the full operational G2 test: chi2 10.111, S4 1.171875, EXT 1.173906 (AUDIT.md); it is a regression target and a template, not an action",
            "Form B-G passes G2 post hoc at the edge and fails G6; its C5 lift is UNSTABLE (SFR1)",
            "QW5_G2_PATH: G2's line is a PREDICTED width, so no dataset can make it PASS; the only data-facing route is RETIREMENT",
            "QW5_G2_PATH IMPOSSIBLE (class C_M: pooled gamma = 1 + S(gamma_PQ - 1), 0 <= S <= 1): canonical bare law 1.147 vs band floor 1.1614, reachable set [1, 1.147], gap 0.0144; on alt 1.207 is inside the band but the S = 1 endpoint fails the bins chi2 (84.5 vs 14.067)",
            "QW5_G2_PATH: 12 FXG2 zero-new-constant members all FAIL G2 and BREAK G8; MUT1 survives only at a fitted 0.0583 pc length and none of its family survives a +-10% change; 0 of 5 mechanisms is a witness"])

row(id="G3", parent="-", is_parent=False, status="live",
    observable="PPN gamma, beta; planetary anomalous acceleration",
    frozen_rule="gamma - 1 <= 9.8e-14 to 10 AU (can) / 1.3e-13 (alt); beta - 1 <= 1.1e-12; Mars 0.173 of its bound",
    word_can="PASSES", word_alt="PASSES",
    measured="Mars 0.173 of its bound; gamma - 1 at the printed bound 9.8e-14 / 1.3e-13",
    line=1.0, m_can=0.173, m_alt=0.173,
    requirement="gamma - 1 <= 9.8e-14 (can) / 1.3e-13 (alt); beta - 1 <= 1.1e-12; planetary anomalous acceleration within its bound",
    record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md")

row(id="G4", parent="-", is_parent=False, status="live",
    observable="tensor speed c_T",
    frozen_rule="c_T = c within the GW170817 window, derived",
    word_can="PASSES", word_alt="PASSES",
    measured="|dv/c| <= 5.1e-32 (can) / 6.2e-32 (alt)",
    line=None, m_can=None, m_alt=None,
    requirement="c_T = c derived (|c_T/c - 1| inside the GW170817 window)",
    record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md")

row(id="G5", parent="-", is_parent=False, status="live",
    observable="lensing slip Psi_1 - Phi_1; M_lens/M_dyn",
    frozen_rule="light and matter see one potential, derived; slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5",
    word_can="PASSES", word_alt="PASSES",
    measured="slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5",
    line=None, m_can=None, m_alt=None,
    requirement="Psi_1 = Phi_1 at O(GM), derived, with no fitted slip",
    record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md")

row(id="G6", parent="-", is_parent=False, status="live",
    observable="outer globular clusters; the L* floor",
    frozen_rule="L* >= 21.7 pc (can) / 22.9 pc (alt); the L* = 25 pc column not rejected (p >= 0.0027)",
    word_can="PASSES", word_alt="PASSES",
    measured="L* = 25 pc (FITTED)",
    line=21.7, line_alt=22.9, m_can=25.0, m_alt=25.0, direction="at_least",
    requirement="L* >= 21.7 pc can / 22.9 pc alt, and the L* = 25 pc column not rejected",
    record_file="doors_push_2026_10_22/D10_native_Lstar/README.md")

row(id="G7", parent="-", is_parent=False, status="live",
    observable="no dark-matter particle",
    frozen_rule="no particle species (form B's second component is cold dark energy, a field component)",
    word_can="PASSES", word_alt="PASSES",
    measured="cold dark energy is a gravitating field component",
    line=None, m_can=None, m_alt=None,
    requirement="no particle species, or (for a particle candidate) a checked non-detection under decision 12-08b",
    record_file="closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md")

row(id="G8", parent="-", is_parent=False, status="live",
    observable="health H1-H3",
    frozen_rule="G8a, G8b (limits L1-L5), G8c by criterion B; the light-cone criterion A FAILS printed beside",
    word_can="PASSES", word_alt="PASSES",
    measured="G8a/b/c pass by criterion B; criterion A fails beside; any dynamical scalar must sit in H = {0<alpha<2 and (eps>0 or eps<-2/3)}, and the record's point (0,0) is on the degenerate line (QW5_HEALTH_SCREEN)",
    line=None, m_can=None, m_alt=None,
    requirement="G8a, G8b within limits L1-L5, G8c by criterion B, with the criterion-A failure printed beside",
    record_file="closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md")

row(id="G9", parent="-", is_parent=False, status="live",
    observable="preferred-frame PPN alpha1, alpha2",
    frozen_rule="alpha1 = alpha2 = 0 at beta = 0, within the published bounds",
    word_can="PASSES", word_alt="PASSES",
    measured="leaf tilt 1.7e-7 of the bound",
    line=1.0, m_can=1.7e-7, m_alt=1.7e-7,
    requirement="alpha1 = alpha2 = 0 derived at beta = 0, within the published bounds",
    record_file="rebuild_2026_10_22/AX1_action_for_law/v3s/README.md")

row(id="G10a", parent="G10", is_parent=False, status="live",
    observable="SPARC rotation-curve grader",
    frozen_rule="rms <= 0.0660 dex",
    word_can="PASSES", word_alt="PASSES",
    measured="rms 0.0563 dex (can) / 0.0558 dex (alt)",
    line=0.0660, m_can=0.0563, m_alt=0.0558,
    requirement="rms <= 0.0660 dex",
    record_file="closure_2026_11_06/CLOSURE_FINAL.md")

row(id="G10b", parent="G10", is_parent=False, status="data-only",
    observable="FG1 Upsilon tilt on the exact field",
    frozen_rule="|tilt| <= 0.15",
    word_can="NOT DECIDED (RED TEAM)", word_alt="PASSES",
    measured="+0.170 (bootstrap sd 0.127, printed permanently) / +0.090",
    line=0.15, m_can=0.170, m_alt=0.090,
    requirement="|tilt| <= 0.15",
    record_file="closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md")

row(id="G10c", parent="G10", is_parent=False, status="live",
    observable="LSB discs, AGC 114905, 105 HUDs: the upper 95% end of the median offset",
    frozen_rule="upper 95% end >= -0.10 dex (line); G10c PASSES only if both the HUD median and AGC 114905 reach the line",
    word_can="FAILS", word_alt="FAILS",
    measured="HCR1 joint -0.422 (can) / -0.459 (alt); AGC 114905 -0.727 / -0.765; HUD median -0.647 / -0.686; FRIDA nine rows -0.074 (can) / -0.112 (alt)",
    line=-0.10, m_can=-0.422, m_alt=-0.459, direction="at_least",
    requirement="HUD median and AGC 114905 upper 95% end >= -0.10 dex; and a central dark fraction inside R_E matching the SLACS median (60.5% Chabrier / 31.0% Salpeter)",
    record_file="closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md",
    beside=["QW5_MEMBER_VS_LENS: the full carrier member predicts f_DM(<R_E) = 1.10% (can) / 1.14% (alt) Chabrier, 0.62% / 0.65% Salpeter, vs 60.5% (50.0-67.0) / 31.0% (10.0-41.0)",
            "the Einstein radius sits 35-164x inside 0.12 x_ta, deep in the carrier hole",
            "core/RESULT.md: central redistribution at f = 1 reaches 41.89% / 42.27% Chabrier (1.44x short) and 30.19% / 30.54% Salpeter",
            "core/RESULT.md aperture bound: one shared profile gives Chabrier <= 81/161 = 50.31% when Salpeter <= 36%"])

row(id="G10d", parent="G10", is_parent=False, status="data-only",
    observable="X-ray ellipticals, 7 systems, 2-8 R_e",
    frozen_rule="|offset| <= 0.15 dex",
    word_can="NOT DECIDED (RED TEAM)", word_alt="NOT DECIDED (RED TEAM)",
    measured="+0.210 (Kroupa, can) / +0.189 (alt)",
    line=0.15, m_can=0.210, m_alt=0.189,
    requirement="|offset| <= 0.15 dex on the standing stars-only rows",
    record_file="closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md")

row(id="G11a", parent="G11", is_parent=False, status="live",
    observable="KiDS outer lensing, 0.5-1.1 Mpc, rule 6 at P9",
    frozen_rule="every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every R3 variant",
    word_can="FAILS", word_alt="FAILS",
    measured="+0.142 dex at +6.2 sigma (can) / +0.139 dex at +6.0 sigma (alt)",
    line=2.0, m_can=6.2, m_alt=6.0,
    requirement="every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL, in every R3 variant",
    record_file="closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md",
    beside=["LENSING.md: fixed-shape lower bound m >= 0.836789 (can) / 0.787286 (alt) at the 73.683 line",
            "LENSING.md: supply ceiling mF <= A gives m <= 0.78004 at z = 0.3 and 0.52262 at z = 0",
            "at m = 0.90 the positive shells pass CENTRAL c on both footings but fail variant m on both",
            "QW5_CARRIER_DYN NO-GO (scoped): the HELD carrier family cannot carry the record (64/125 <= C(x_ta)/C(0.8 x_ta) <= 1 against stored +0.2215 / +0.2210 / +0.2221 / -0.1788 / -0.1783 / -0.1793)",
            "QW5_CARRIER_NONHELD / QW5_INNER_MATCH: six W1 CENTRAL controls reproduced 6/6 (70.5911/68.4094/72.3518/71.8533/72.9159/68.4512, max|z| 1.88), on the record's own input charge; the member is NON-HELD and proved only on the annulus [0.12, 3.5] x_ta"])

row(id="G11b", parent="G11", is_parent=False, status="data-only",
    observable="KiDS stacks, rows 12 and 13",
    frozen_rule="instrument must pass its own known answer, then the frozen re-grade",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="no power (KO3: instrument NOT REPAIRED, row 12 NO POWER); early types 4.9 s_tot above rule 6's layout",
    line=None, m_can=None, m_alt=None,
    requirement="a repaired instrument and a frozen re-grade; the row then reads its own word",
    record_file="closure_2026_12_07/KO3_kids_row12_instrument_repair/RESULT.md")

row(id="G11c", parent="G11", is_parent=False, status="live",
    observable="KiDS isolated lenses: lensing amplitude = dynamics",
    frozen_rule="A consistent with 1 within its error",
    word_can="PASSES", word_alt="PASSES",
    measured="A = 1.129 +- 0.206 (can, +0.63 sigma) / 1.035 +- 0.187 (alt, +0.19 sigma); offset from 1 in units of its own error",
    line=2.0, m_can=0.62621, m_alt=0.18717,
    requirement="A consistent with 1 within its error",
    record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md")

row(id="G12", parent="-", is_parent=False, status="live",
    observable="Gaia DR4 Milky Way curve",
    frozen_rule="no row reads EXCLUDED and LFL1 does not prefer the rival",
    word_can="PASSES", word_alt="PASSES",
    measured="LFL1 chi2 7.72 (can) / 7.01 (alt) against the best predicted halo 7.24",
    line=7.24, m_can=7.72, m_alt=7.01,
    requirement="no MWB1 row EXCLUDED and LFL1 not preferring the rival halo",
    record_file="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md")

row(id="G13a", parent="G13", is_parent=False, status="live",
    observable="outer cluster shear, G-OUT-M3, 1.42-3 Mpc, 109 clusters",
    frozen_rule="|Z| <= 2 in both h cells (h 0.672 / 0.686), per footing",
    word_can="FAILS", word_alt="FAILS",
    measured="ZN4 +4.408 / +4.074 (can); +4.407 / +4.070 (alt); RTG13 red team +2.69 / +2.65 (easiest cell +2.18 / +2.15)",
    line=2.0, m_can=4.408, m_alt=4.407,
    requirement="|Z| <= 2 in both h cells on both footings",
    record_file="rebuild_2026_10_22/ZN4_cluster_resolution/README.md",
    beside=["FXG13 A3 U-shape: +0.551 / +0.328 (can), -0.299 / -0.447 (alt), all four cells inside |Z| <= 2",
            "VG13 signed interpolation 1.983 / 1.945 and the frozen offset-aware check 2.009 / 1.962 (both inside)",
            "A3 breaks G-MID-b (+2.64 / +2.72 can, +2.46 / +2.56 alt), G-OUT-all (-2.04 / -2.08 can, -2.31 / -2.34 alt) and X-COP (mean +0.192, rms 0.209 vs |mean| <= 0.05, rms <= 0.10)",
            "FXG13 A5: no dynamical realization in 144 runs"])

row(id="G13b", parent="G13", is_parent=False, status="data-only",
    observable="X-COP amount and radial shape",
    frozen_rule="retained fraction at the last radius in [0.85, 1] and the shape rows inside their lines",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="retained fraction 1.095 [0.885, 1.259] at the ceiling; rows 14 and 16 PASSES TRIVIALLY, row 15 DEPENDS ON AN UNTESTED ASSUMPTION",
    line=1.0, m_can=1.095, m_alt=1.095,
    requirement="a mass that does not assume hydrostatic equilibrium, good to better than 10 per cent, at R500 and beyond",
    record_file="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md")

row(id="G13c", parent="G13", is_parent=False, status="data-only",
    observable="the Bullet",
    frozen_rule="the peaks land within 14-22 kpc of the galaxies and the subcluster mass is consistent",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="subcluster mass inside 300 kpc 2.6 sigma low; peaks within 14-22 kpc",
    line=2.0, m_can=2.6, m_alt=2.6,
    requirement="a measured mass of the subcluster's stripped gas",
    record_file="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md")

row(id="G13d", parent="G13", is_parent=False, status="data-only",
    observable="groups at R500 and to turnaround",
    frozen_rule="a baryon census of groups out to turnaround",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="NO POWER on both rows; the census to turnaround was not reached (GO1, GO2 not evaluable)",
    line=None, m_can=None, m_alt=None,
    requirement="a baryon census of groups out to turnaround (form B's own kill line)",
    record_file="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md")

row(id="G14", parent="-", is_parent=False, status="live",
    observable="CMB era: the record's CMB rows for the framework's content",
    frozen_rule="the record's CMB rows hold for the content; the share 5.41 is fitted to the CMB",
    word_can="PASSES", word_alt="PASSES",
    measured="primary-CMB likelihood LCDM 3732.7550 vs form B 3732.7558 (Delta 0.0008)",
    line=None, m_can=None, m_alt=None,
    requirement="the CMB peak, lensing and growth rows hold for the framework's content (a fit, not an independent test)",
    record_file="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
    beside=["QW5_BOLTZ2: recombination z_rec 1089.34 vs CAMB 1090.033 (0.064%), r_s 144.30 vs 144.205, l_A 301.7 vs 301.9 (PASS)",
            "QW5_BOLTZ2 C_l floor NOT delivered: C1 134.1 vs 0.1; L3 corr 0.314 vs 0.98 (l_D 1973.9 vs 700.6); K3 1.014e-2 vs 1e-3; K-ISW corr 0.709 vs 0.95"])

row(id="G15", parent="-", is_parent=False, status="data-only",
    observable="the registered Gaia DR4 wide-binary label",
    frozen_rule="LAW_FIRST_EXCLUDED if anchor - gamma_hat >= 3 sigma_b; SCREENED_EXCLUDED if gamma_hat - 1 >= 3 sigma_b (PRX1 section 2)",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="gamma-hat 1.1375 +2.19 sigma from Newton (can) / 1.1575 +2.75 sigma (alt); label UNDECIDED; anchor - gamma-hat = 0.38 / 0.60 sigma_b",
    line=3.0, m_can=0.380, m_alt=0.598, direction="at_least",
    requirement="a registered post-DR4 sample (D15) whose label separates the law-first and screened readings at 3 sigma_b",
    record_file="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out")

row(id="G16", parent="-", is_parent=False, status="data-only",
    observable="the Milky Way's vertical field from pulsar accelerations",
    frozen_rule="kill only if all three readings are excluded at d >= 3 or p < 0.0027 and a comparator survives; no route to PASSES without an equation fixing the cold component's shape around a disc (G16-P)",
    word_can="NOT DECIDED", word_alt="NOT DECIDED",
    measured="exact-field reading alone FAILS: 2.0 errors from the K_z row (can) / 3.9 (alt); pulsars 1.9-4.8 sigma",
    line=None, m_can=None, m_alt=None,
    requirement="D16 (unused accelerations or a published K_z) plus an equation-fixed round shape and a blind pass under G16-P",
    record_file="closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md")

# parent rows, for the tally only
PARENTS = [
    dict(id="G0", word_can="NO-GO (PROVEN)", word_alt="NO-GO (PROVEN)", letter="FAILS", carries="G0b",
         record_file="closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"),
    dict(id="G10", word_can="FAILS", word_alt="FAILS", letter="FAILS", carries="G10c",
         record_file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"),
    dict(id="G11", word_can="FAILS", word_alt="FAILS", letter="FAILS", carries="G11a",
         record_file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"),
    dict(id="G13", word_can="FAILS", word_alt="FAILS", letter="FAILS", carries="G13a",
         record_file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"),
]

# ---------------------------------------------------------------------------------------------
# arithmetic
# ---------------------------------------------------------------------------------------------
def arith(r):
    out = dict(r)
    line, ca, al = r.get("line"), r.get("m_can"), r.get("m_alt")
    line_alt = r.get("line_alt", line)
    direction = r.get("direction", "at_most")
    kind = "none"
    if line is not None and ca is not None:
        g = line - ca
        if direction == "at_most":
            kind = "margin" if g >= 0 else "deficit"
        else:
            kind = "margin" if g <= 0 else "deficit"
    out["gap_kind"] = kind
    out["direction"] = direction
    out["line_alt"] = line_alt
    for foot, m, ln in (("can", ca, line), ("alt", al, line_alt)):
        g = rt = sf = mg = None
        if ln is not None and m is not None:
            g = ln - m
            rt = (ln / m) if m != 0 else None
            if direction == "at_most":
                sf = max(m - ln, 0.0)
                mg = max(ln - m, 0.0)
            else:
                sf = max(ln - m, 0.0)
                mg = max(m - ln, 0.0)
        out["gap_" + foot] = g
        out["ratio_" + foot] = rt
        out["shortfall_" + foot] = sf
        out["margin_" + foot] = mg
    return out


ROWS = [arith(r) for r in R]

# ---------------------------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------------------------
def ing(name, status, cite, params=0, falsifier="", slice_=""):
    return dict(name=name, status=status, cite=cite, params=params, falsifier=falsifier, slice=slice_)


PATHS = []

PATHS.append(dict(
    id="P1", name="P_FORMATION_DONOR",
    summary="one formation-normalisation postulate (the cosmic share as a free initial condition) + the carrier member as donor",
    ingredients=[
        ing("conserved charge amplitude fixed at 5.41 x the baryons (a free initial condition, not a derived amount)",
            "POSTULATED", "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md; "
            "QW5_FORMATION_NORM REPORT.md (the formation normalisation is TRANSPORT and selects no amount)", params=1,
            falsifier="an equation fixing the conserved charge amplitude (JCL1 section 9) or a formation run delivering a different amount"),
        ing("carrier member: the record's annulus solution plus the inner match", "DERIVED-SLICE",
            "QW5_CARRIER_NONHELD REPORT.md section 1.2; QW5_INNER_MATCH REPORT.md section 1",
            slice_="the record's reduced static equations, Q prescribed, mu = 198/Mpc, annulus [0.12, 3.5] x_ta; "
                   "the HELD family is a scoped no-go (QW5_CARRIER_DYN), and the tau > 0 continuation is PROVED "
                   "MODULO ShortTimeCoupledSolution (QW5_CHAIN5)"),
        ing("matched, spatially assigned donor debit", "POSTULATED",
            "astra_63_push/CLOSURE.md section 1.4 (assignment and overlap); Supply.lean (necessary checks only); "
            "QW5_FORMATION_ENERGY (A5 7.43e-4 vs 1e-4 and A6 4.62e-3 vs 1e-4 FAIL; the continuation itself is regularized 1,344x)", params=1,
            falsifier="the supply ceiling mF <= A (m <= 0.78004 at z = 0.3) and the 91.4%/93.1% summed volume"),
    ],
    gates_moved=[],
    near_moves=[dict(gate="G11a", what="six W1 CENTRAL controls reproduced 6/6 (70.5911/68.4094/72.3518/71.8533/72.9159/68.4512, max|z| 1.88); "
                     "the charge is the record's own input, so this is a control, not a prediction")],
    passes_at_risk=[],
    row_conflicts=[dict(row="G10c", direction="worsens", number="f_DM(<R_E) 1.10% vs 60.5% Chabrier (55.0x)")],
    n_postulates=2,
    falsifier="the supply ceiling m <= 0.78004 at z = 0.3 against the G11a fixed-shape requirement m >= 0.836789 (1.0728x over); and SLACS f_DM 1.10% vs 60.5% (55.0x)",
    falsifiability=2))

PATHS.append(dict(
    id="P2", name="P_CENTRAL_Q2NEG",
    summary="a record-supplied central charge profile (the q2 < 0 class) + the carrier member",
    ingredients=[
        ing("central charge profile Q_in below 0.12 x_ta, q2 = -0.02 witness", "POSTULATED",
            "QW5_Q2NEG REPORT.md sections 1 and 11 (the central charge profile is a DATA INPUT the record does not supply)", params=1,
            falsifier="a measured central dark-mass profile; N1: {q2 < 0} INTERSECT {Q_u >= 0} is EMPTY"),
        ing("carrier member: the record's annulus solution plus the inner match", "DERIVED-SLICE",
            "QW5_CARRIER_NONHELD REPORT.md section 1.2; QW5_Q2NEG REPORT.md section 5",
            slice_="the record's reduced static equations, Q prescribed, mu = 198/Mpc"),
    ],
    gates_moved=[],
    near_moves=[dict(gate="G10c", what="Salpeter half only: at f = 1 central redistribution 30.19% vs 31.0% (1.027x), "
                     "but Chabrier 41.89% vs 60.5% (1.444x short); q2 < 0 changes the charge-density sign, not the enclosed carrier at R_E (K5 fixes Q at 0.12 x_ta)")],
    passes_at_risk=[],
    row_conflicts=[dict(row="G10c", direction="partial", number="Chabrier 1.444x short at the f = 1 ceiling")],
    n_postulates=1,
    falsifier="SLACS f_DM 60.5% needs C(R_E) = 1.5316 M_b (from 0.605 = C/(C+M_b)) against the member's 1.10% (55.0x); the aperture bound gives Chabrier <= 50.31% when Salpeter <= 36%",
    falsifiability=2))

PATHS.append(dict(
    id="P3", name="P_SYMMETRISER",
    summary="a definite boundary form / Kreiss symmetriser with a uniform lower bound on |Delta|, making class J a theorem",
    ingredients=[
        ing("definite boundary form (Kreiss symmetriser) supplying the multiplier slot and a uniform lower bound on |Delta|",
            "POSTULATED", "QW5_J_DERIVE REPORT.md section 1 (the missing ingredient is named; (A) supplies neither)", params=0,
            falsifier="det B = 0 at a physical (s, eta); the kinetic diagonal has a 2-D kernel for every state and every e"),
    ],
    gates_moved=[],
    near_moves=[dict(gate="G0a", what="converts the carrier's status from numerical split to admissible solution; J is not a gate row")],
    passes_at_risk=[],
    row_conflicts=[],
    n_postulates=1,
    falsifier="the kinetic diagonal (-2a, 0, 0, -sigma_E/8K) = (-1, 0, 0, -1/8) at S* has a 2-D kernel for every state and every e; three admissible families already fail J (F1 rank 2<=2<4, F2 rank 4<5, F3 |Delta| = 0); the thinnest certified margin is 2.189e-05",
    falsifiability=1))

PATHS.append(dict(
    id="P4", name="P_ACTION_TERM",
    summary="a new action term outside the conserved-charge class that supplies G0b's flux",
    ingredients=[
        ing("a term that sources the law without the conserved charge, holds two lengths, pays the switch and carries energy away",
            "POSTULATED", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md section 9 (the specification); "
            "OCS1 (no action in the 13-clue class is both outside the class and switches the law on)", params=2,
            falsifier="OCS1's no-go; or the term renormalises into the conserved-charge class (G0b's letter still fails)"),
    ],
    gates_moved=[dict(gate="G0b", from_word="NO-GO (PROVEN)", to_word="PASSES",
                      number="D_3 >= 1: must beat 0.08570 / 0.07770 by 11.67x / 12.87x, and A5 >= 1 (currently 0.603236 / 0.546476, 1.66x / 1.83x)")],
    near_moves=[],
    passes_at_risk=[
        dict(row="G0a", level="row", number="static-limit residual currently <= 7e-40", why="the new term must be added to the one action and its static limit re-derived"),
        dict(row="G1", level="row", number="1.9e-34 vs 5.2e-27 (margin 2.74e7x)", why="a new long-range term is exactly what makes a quadrupole"),
        dict(row="G3", level="row", number="gamma - 1 <= 9.8e-14; Mars 0.173 of its bound", why="a fifth force at 10 AU"),
        dict(row="G4", level="row", number="c_T = c", why="new derivative couplings can break c_T"),
        dict(row="G5", level="row", number="slip <= 5.9e-15", why="a new stress can source a slip"),
        dict(row="G9", level="row", number="alpha1 = alpha2 = 0", why="a new frame can source preferred-frame terms"),
        dict(row="G8", level="row", number="H = {0<alpha<2 and (eps>0 or eps<-2/3)}; record at (0,0) degenerate", why="the new sector must be healthy and P14/P16 select nothing"),
    ],
    row_conflicts=[],
    n_postulates=2,
    falsifier="OCS1's no-go already fires for the 13-clue class; otherwise Q2 >= 5.2e-27 or gamma - 1 >= 9.8e-14",
    falsifiability=2))

PATHS.append(dict(
    id="P5", name="P_G2_DATA",
    summary="the G2-specific data-side reaudit: a registered post-DR4 sample, G2-R retirement, G15 pass",
    ingredients=[
        ing("D15: a post-DR4 wide-binary sample, selection frozen before its astrometry is read", "DATA",
            "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md section 2 (not on disk); "
            "QW5_G2_PATH: DATA-SIDE CANNOT MOVE G2 TO A PASS, the only data-facing route is retirement", params=0,
            falsifier="the label can read SCREENED_EXCLUDED"),
        ing("G2-R: retire G2 as data-contradicted (a record decision, never a pass)", "RECORD-DECISION",
            "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md section 3", params=0,
            falsifier="the owner may choose G2-K instead (G2 stays FAILS)"),
    ],
    gates_moved=[dict(gate="G2", from_word="FAILS", to_word="RETIRED", number="not a pass: the row leaves the tally as RETIRED"),
                 dict(gate="G15", from_word="NOT DECIDED", to_word="PASSES",
                      number="LAW_FIRST_EXCLUDED: anchor - gamma_hat >= 3 sigma_b; form B predicts gamma_v - 1 = 8.1e-6")],
    near_moves=[],
    passes_at_risk=[dict(row="G6", level="row", number="L* = 25 pc vs the 21.7 pc floor", why="Form B-G's G2 pass is post hoc at the edge and fails G6; a screen that lifts the binaries can move G6")],
    row_conflicts=[],
    n_postulates=0,
    falsifier="D15 label SCREENED_EXCLUDED -> G2 FAILS and G15 FAILS; D15 is not on disk",
    falsifiability=1))

PATHS.append(dict(
    id="P6", name="P_TWO_LENGTH",
    summary="a second length in the screen, so the boost switches on between 10 AU and 2 kAU and off above 21.7 pc",
    ingredients=[
        ing("a second length plus a switch width in the screen", "POSTULATED",
            "JCL1 section 9 ('hold two lengths'); ALT1 (no one-switch one-variable screen passes G2 and G6 together)", params=2,
            falsifier="ALT1's no-go; or the quadrupole/planetary bounds"),
    ],
    gates_moved=[dict(gate="G2", from_word="FAILS", to_word="PASSES",
                      number="gamma_v - 1 from 8.1e-6 to >= 0.1614: 19,926x")],
    near_moves=[dict(gate="G2", what="MUT1best (canonical) already meets the full operational test (chi2 10.111, S4 1.171875, EXT 1.173906) as a template; the missing object is an ACTION that keeps G6")],
    passes_at_risk=[
        dict(row="G1", level="row", number="1.9e-34 vs 5.2e-27", why="the quadrupole is made by the same anisotropic phantom density at 0.3-3 r_M"),
        dict(row="G3", level="row", number="gamma - 1 <= 9.8e-14", why="a screen at 10 AU"),
        dict(row="G5", level="row", number="slip <= 5.9e-15", why="a second length can source a slip"),
        dict(row="G9", level="row", number="alpha1 = alpha2 = 0", why="a second length is a preferred frame unless the action protects it"),
    ],
    row_conflicts=[],
    n_postulates=2,
    falsifier="class C_M is already PROVED impossible on the canonical S4 leg (bare law 1.147 vs floor 1.1614, gap 0.0144); 12 FXG2 members fail G2 and break G8; MUT1 survives only at a fitted 0.0583 pc length (+-10% kills it); the G2-passing filter at 6.978 kAU is 641x below the G6 floor",
    falsifiability=2))

PATHS.append(dict(
    id="P7", name="P_CLUSTER_U",
    summary="the cluster U-profile plus a dynamical realization of its inward transfer",
    ingredients=[
        ing("U-shape C_S(r) = min(M_b Mph(min(r, r_ta)/r_M), C_rec)", "DERIVED-SLICE",
            "closure_2026_12_10/FXG13_g13a_fix/A3/RESULT.md (exact total, 0 relative error over 1318 cluster calls; Lean cyl_inside, sigma_invisible)",
            slice_="the record's cluster chain at fixed total charge"),
        ing("dynamical realization of the inward transfer at f = 1", "POSTULATED",
            "FXG13 A5 (no dynamical realization in 144 runs); FDP1 bounds f <= 1", params=1,
            falsifier="A5's 144-run family; FDP1's f <= 1 bound"),
    ],
    gates_moved=[dict(gate="G13a", from_word="FAILS", to_word="PASSES",
                      number="+4.408 / +4.074 -> +0.551 / +0.328 (can); -0.299 / -0.447 (alt); all four cells |Z| <= 2")],
    near_moves=[dict(gate="G11a", what="improves to 192.63 / 170.86 but still FAILS (G1M +5.6 sigma, G3M +6.2 sigma)")],
    passes_at_risk=[
        dict(row="G-MID-b", level="key", number="+2.64 / +2.72 (can), +2.46 / +2.56 (alt)", why="breaks under U-shape"),
        dict(row="G-OUT-all", level="key", number="-2.04 / -2.08 (can), -2.31 / -2.34 (alt)", why="overshoots under U-shape"),
        dict(row="X-COP", level="key", number="mean +0.192, rms 0.209 vs |mean| <= 0.05, rms <= 0.10", why="U's inner profile, inside r_s"),
        dict(row="G-MID-T1", level="key", number="-2.22 (alt)", why="breaks on alt"),
    ],
    row_conflicts=[],
    n_postulates=1,
    falsifier="A5: no dynamical realization in 144 runs; X-COP mean +0.192 / rms 0.209; G-MID-b +2.64; G-OUT-all -2.04",
    falsifiability=2))

PATHS.append(dict(
    id="P8", name="P_DISC_SHAPE",
    summary="an equation fixing the cold component's shape around a disc, graded blind on D16",
    ingredients=[
        ing("an equation fixing the round (RM-v) cold-component shape around a disc", "POSTULATED",
            "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md section 7 ('no route to PASSES without an equation fixing the cold component's shape around a disc')",
            params=1, falsifier="the blind RM-v grade on D16"),
        ing("D16: unused pulsar accelerations or a published K_z", "DATA",
            "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md section 7 (not on disk)", params=0,
            falsifier="D16 excludes all three readings at d >= 3 or p < 0.0027"),
    ],
    gates_moved=[dict(gate="G16", from_word="NOT DECIDED", to_word="PASSES",
                      number="conditional on a blind pass under G16-P (an equation-selected shape)")],
    near_moves=[],
    passes_at_risk=[
        dict(row="G12", level="row", number="LFL1 7.72 vs 7.24", why="a disc-shaped cold component moves the MW curve"),
        dict(row="G10a", level="row", number="rms 0.0563 vs 0.0660", why="the shape change propagates to SPARC"),
    ],
    row_conflicts=[],
    n_postulates=1,
    falsifier="D16 excludes all three readings at d >= 3 or p < 0.0027; D16 is not on disk",
    falsifiability=1))

PATHS.append(dict(
    id="P9", name="P_ALL17",
    summary="the maximal named set: P1 + P2 + P3 + P4 + P5 + P6 + P7 + P8",
    ingredients=[
        ing("P1 formation amplitude + carrier donor", "POSTULATED", "P1 ingredients (2 postulates)", params=2, falsifier="P1's falsifier"),
        ing("P2 central q2 < 0 profile", "POSTULATED", "P2 ingredients (1 postulate)", params=1, falsifier="P2's falsifier"),
        ing("P3 Kreiss symmetriser", "POSTULATED", "P3 ingredients (1 postulate)", params=1, falsifier="P3's falsifier"),
        ing("P4 action term", "POSTULATED", "P4 ingredients (2 postulates)", params=2, falsifier="P4's falsifier"),
        ing("P6 two-length screen", "POSTULATED", "P6 ingredients (2 postulates)", params=2, falsifier="P6's falsifier"),
        ing("P7 cluster U + dynamical realization", "POSTULATED", "P7 ingredients (1 postulate)", params=1, falsifier="P7's falsifier"),
        ing("P8 disc-shape equation", "POSTULATED", "P8 ingredients (1 postulate)", params=1, falsifier="P8's falsifier"),
        ing("P5 D15 data + G2-R decision", "DATA", "PRX1 sections 2-3 (not on disk)", params=0, falsifier="P5's falsifier"),
    ],
    gates_moved=[dict(gate="G0b", from_word="NO-GO (PROVEN)", to_word="PASSES", number="P4; D_3 >= 1"),
                 dict(gate="G2", from_word="FAILS", to_word="RETIRED", number="P5; not a pass"),
                 dict(gate="G13a", from_word="FAILS", to_word="PASSES", number="P7; +0.551 / +0.328"),
                 dict(gate="G15", from_word="NOT DECIDED", to_word="PASSES", number="P5"),
                 dict(gate="G16", from_word="NOT DECIDED", to_word="PASSES", number="P8")],
    near_moves=[dict(gate="G10c", what="STILL FAILS: no ingredient fills R_E (1.10% vs 60.5%)"),
                dict(gate="G11a", what="STILL FAILS: the supply ceiling 0.78004 vs the requirement 0.836789")],
    passes_at_risk=[
        dict(row="G0a", level="row", number="residual <= 7e-40", why="P4"),
        dict(row="G1", level="row", number="1.9e-34 vs 5.2e-27", why="P4 and P6"),
        dict(row="G3", level="row", number="9.8e-14", why="P4 and P6"),
        dict(row="G4", level="row", number="c_T = c", why="P4"),
        dict(row="G5", level="row", number="5.9e-15", why="P4 and P6"),
        dict(row="G8", level="row", number="H domain; record at (0,0)", why="P4"),
        dict(row="G9", level="row", number="alpha1 = alpha2 = 0", why="P4 and P6"),
        dict(row="G6", level="row", number="25 pc vs 21.7 pc", why="P6"),
        dict(row="G12", level="row", number="7.72 vs 7.24", why="P8"),
        dict(row="G10a", level="row", number="0.0563 vs 0.0660", why="P8"),
    ],
    row_conflicts=[dict(row="G10c", direction="still fails", number="1.10% vs 60.5% (55.0x)"),
                   dict(row="G11a", direction="still fails", number="0.78004 vs 0.836789 (1.0728x)")],
    n_postulates=10,
    falsifier="the first of G1/G3/G9 to fire; the G11a supply ceiling (1.0728x); the G10c central hole (55.0x)",
    falsifiability=2))

# ---------------------------------------------------------------------------------------------
# rank: (-coverage, n_postulates, len(passes_at_risk), -falsifiability, id)
# coverage = gates moved to PASSES and delivered; RETIRED never counts
# ---------------------------------------------------------------------------------------------
for p in PATHS:
    p["coverage"] = sum(1 for g in p["gates_moved"] if g["to_word"] == "PASSES")
    p["n_conflicts"] = len(p["passes_at_risk"])

PATHS.sort(key=lambda p: (-p["coverage"], p["n_postulates"], p["n_conflicts"], -p["falsifiability"], p["id"]))
for i, p in enumerate(PATHS, 1):
    p["rank"] = i
    p["rank_key"] = [-p["coverage"], p["n_postulates"], p["n_conflicts"], -p["falsifiability"]]

# ---------------------------------------------------------------------------------------------
# tally on the 17 top rows
# ---------------------------------------------------------------------------------------------
TOP = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
words = {p["id"]: p["word_can"] for p in PARENTS}
words.update({r["id"]: r["word_can"] for r in ROWS if r["parent"] == "-"})
tally = dict(PASSES=0, FAILS=0, NOT_DECIDED=0, NO_GO=0, total=0)
for g in TOP:
    w = words[g]
    tally["total"] += 1
    if w == "PASSES":
        tally["PASSES"] += 1
    elif w == "FAILS":
        tally["FAILS"] += 1
    elif w.startswith("NOT DECIDED"):
        tally["NOT_DECIDED"] += 1
    elif w.startswith("NO-GO"):
        tally["NO_GO"] += 1
    else:
        raise SystemExit("unclassified word for " + g + ": " + w)

# ---------------------------------------------------------------------------------------------
# verdict
# ---------------------------------------------------------------------------------------------
VERDICT = dict(
    word="INCOMPATIBILITY",
    pairs=[
        dict(name="G10c central mass vs the carrier's positive-cusp class",
             a="SLACS median f_DM(<R_E) = 60.5% Chabrier (50.0-67.0) / 31.0% Salpeter (10.0-41.0)",
             b="the full carrier member predicts 1.10% / 1.14% Chabrier, 0.62% / 0.65% Salpeter",
             number="55.0x / 53.1x short (Chabrier); 50.0x / 47.7x (Salpeter); the strongest central redistribution (f = 1) reaches 41.89% / 42.27%, 1.444x / 1.431x short",
             extra="the aperture bound: one shared nonnegative profile gives Chabrier <= 81/161 = 50.31% when the Salpeter median is <= 36%",
             scope="the record's reduced static carrier equations and the q2 <= 0 positive-cusp class (QW5_CARRIER_NONHELD, QW5_INNER_MATCH, QW5_Q2NEG); the SLACS estimator of QW5_MEMBER_VS_LENS"),
        dict(name="G11a added mass vs the supply accounting",
             a="the fixed-shape solution needs m >= 0.836789 (can) / 0.787286 (alt) at the 73.683 chi^2 line",
             b="the supply ceiling mF <= A gives m <= 0.78004 at z = 0.3 and 0.52262 at z = 0",
             number="1.0728x over at z = 0.3 (can); 1.5064x over at z = 0 (can)",
             extra="at m = 0.90 the positive shells pass CENTRAL c on both footings but fail variant m on both",
             scope="FDP1's population accounting and the fixed profile shape (LENSING.md section 3)"),
        dict(name="G2 boost vs G6 floor (two lengths)",
             a="a wide-binary boost at 2-30 kAU needs a switch between 10 AU and 2 kAU",
             b="G6 needs L* >= 21.7 pc = 4.48e6 AU; the G2-passing filter is at 6.978 kAU",
             number="641x below the G6 floor",
             extra="ALT1: no one-switch one-variable screen passes G2 and G6 together; QW5_G2_PATH: G2's line is a PREDICTED width (no dataset can pass it), class C_M is IMPOSSIBLE on canonical S4 (bare law 1.147 vs floor 1.1614, gap 0.0144), and MUT1 escapes only at a fitted 0.0583 pc length while breaking G8",
             scope="one-switch one-variable screens (ALT1); form-B-class screens (HHG1)"),
    ],
    coverage_note="no path reaches the 6 framework-movable rows: the maximum is 3 of 6 (P9: G0b, G13a, G16) plus one data row (G15); G10c and G11a are reached by no named ingredient",
    open_steps=["a term outside the conserved-charge class that is not OCS1-excluded (P4)",
                "a central charge profile that admits a positive carrier AND reaches 60.5% at R_E (none on record)",
                "a two-length screen that keeps the Cassini quadrupole below 5.2e-27 (P6)",
                "D15 and D16 (not on disk)"],
    single_path_exists=False,
)

DOC = dict(
    lane="QW5_GATE_PATHS",
    wave="2026-12-12",
    frozen_criteria="qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/FROZEN_CRITERIA.md",
    footings=dict(canonical_a0="9.3603e-11 m/s^2", alt_a0="1.1312e-10 m/s^2", pooled=False),
    kappa="1/2 FITTED", share="5.41 FITTED", lstar="L* FITTED",
    tally=tally,
    rows=ROWS,
    parents=PARENTS,
    paths=PATHS,
    verdict=VERDICT,
    termination=TERM,
)

with open("gate_paths.json", "w") as f:
    json.dump(DOC, f, indent=1, sort_keys=False)
    f.write("\n")

# ---------------------------------------------------------------------------------------------
# capture
# ---------------------------------------------------------------------------------------------
print("QW5_GATE_PATHS build -- gate matrix and ranked minimal paths")
print("footings separate: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2")
print("")
print("GATE MATRIX (26 leaf rows; shortfall = amount outside the line, positive = short)")
print("%-6s %-22s %-22s %11s %11s %11s %10s" % ("id", "word can", "word alt", "line", "measured can", "shortfall can", "ratio can"))
for r in ROWS:
    print("%-6s %-22s %-22s %11s %11s %11s %10s" % (
        r["id"], r["word_can"], r["word_alt"],
        "-" if r["line"] is None else "%.6g" % r["line"],
        "-" if r["m_can"] is None else "%.6g" % r["m_can"],
        "-" if r["shortfall_can"] is None else "%+.6g" % r["shortfall_can"],
        "-" if r["ratio_can"] is None else "%.6g" % r["ratio_can"]))
print("")
print("TALLY (17 top rows, adopted words, per footing): %d PASSES / %d FAILS / %d NOT DECIDED / %d NO-GO"
      % (tally["PASSES"], tally["FAILS"], tally["NOT_DECIDED"], tally["NO_GO"]))
print("")
print("PATHS, ranked (-coverage, postulates, conflicts, -falsifiability, id)")
for p in PATHS:
    print("%d  %-20s coverage %d  postulates %2d  conflicts %d  falsifiability %d"
          % (p["rank"], p["name"], p["coverage"], p["n_postulates"], p["n_conflicts"], p["falsifiability"]))
    for g in p["gates_moved"]:
        print("      moves %-5s %s -> %s  [%s]" % (g["gate"], g["from_word"], g["to_word"], g["number"]))
print("")
print("VERDICT: %s" % VERDICT["word"])
for pair in VERDICT["pairs"]:
    print("  pair: %s" % pair["name"])
    print("    a: %s" % pair["a"])
    print("    b: %s" % pair["b"])
    print("    number: %s" % pair["number"])
print("")
print(TERM)
