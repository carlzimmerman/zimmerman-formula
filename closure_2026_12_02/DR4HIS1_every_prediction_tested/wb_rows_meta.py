"""DR4HIS1 wide-binary rows: the 38 rows of DR4TL1's wide-binary inventory, each with its class (A / B / C / D, criteria
section 1), the seal's deciding sentence(s) (file, line, exact text on that line), the prediction and the rule. Data only;
wb_score.py prints and checks it (H1). kappa = 1/2 FITTED; footings never pooled; not theory closed.

scored_by: 'lane'   = scored here by the seal's own rule (class A) or compared (class B);
           'chain'  = scored by the registered release-day chain (headline or chain step); NOT rescored here, only read;
           'none'   = not scored (class C / D)."""

PRE = "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"
DEC = "prep_2026/gaia_dr4_prep/"
V11 = "closure_2026_11_28/DR4LP1_last_predata_items/DR4OC1_v1_1_addendum_2026.tex"
OC10 = "closure_2026_11_25/DR4OC1_outcome_complete_paper/DR4OC1_outcome_complete_registration_2026.tex"
MAP = "closure_2026_11_12/DR4MAP_gaia_dr4_registry_map/DR4_MAP.md"

ROWS = [
 dict(id="P0", cls="A", scored_by="lane", status="SUPERSEDED (targets); z-rule and error model still bind",
      prediction="2026-07-16 targets: framework-MI 1.09 (band 1.05-1.10), framework-as-MG 1.137, MOND benchmark 1.33, Newton 1.00",
      rule="section 1.5: z_H = (g - H)/sigma_tot, sigma_tot = sqrt(sigma_fit^2 + 0.02^2); 'Consistent with H' |z|<2; 'H disfavored' |z|>3; "
           "'supports H over H'' both; guard zone g > 1.20 = no hypothesis verdict; any non-Newtonian verdict needs the stability "
           "requirements (ladder shifts < 1 sigma_fit, kappa in [0.95, 1.05], NSS-off probe toward the verdict) else "
           "'systematic-limited, no verdict'; canonical footing decides, alt reported",
      decide=[(PRE, 626, "requires |z_H| < 2"), (PRE, 649, "Stability requirements for any non-Newtonian verdict")],
      readings="Later Amendment 7(e) (line 457) forbids a single verdict word for the 1.0310 target; this row is scored for the "
               "version that sealed it (section 1.5 as frozen 2026-07-16), whose rule carries label words."),
 dict(id="P1", cls="B", scored_by="lane", status="WITHDRAWN (Amendment 6)",
      prediction="Amendment 1 gated branch: gamma_v 1.0004-1.0006 at 2-30 kAU; p = 3 excess beyond ~50 kAU; five falsifiers",
      rule="falsifiers (i)-(iv) need pairs beyond 30-50 kAU (class C part); falsifier (v) 'gamma_v ~ 1.09 detected inside 30 kAU' "
           "states no threshold for 'detected' or '~': compared, no label",
      decide=[(PRE, 105, "(v) γ_v ≈ 1.09 detected *inside* 30 kAU"), (PRE, 475, "AMENDMENT 1's BASIS IS WITHDRAWN")],
      needs="falsifiers (i)-(iv): a contamination-controlled sample of pairs beyond 30 kAU (the registered catalogue stops at 30 "
            "kAU by cut 6; ESA's DR4 holds the raw pairs; a second catalogue build and a binned slope fit, method not fixed by A1)"),
 dict(id="P2", cls="B", scored_by="lane", status="SUPERSEDED (A8, A9, A10)",
      prediction="ungated alpha=2 1.0310 (range 1.0218-1.0472, A4(d)/A7(b)); Route A MI 1.1582 (1.1311-1.1964 radial / "
                 "1.1339-1.2007 magnitude, A8(b)); MG provisional 1.2139 / 1.2592 (A9(b))",
      rule="A7(e), A8(k), A9(f): report raw gamma-hat with sigma_fit and the distances, never a single verdict word",
      decide=[(PRE, 457, "never a single verdict word"), (PRE, 792, "Amendment 7(e)'s requirement already forbids"),
              (PRE, 891, "never a single verdict word — REAFFIRMED")]),
 dict(id="P3", cls="A", scored_by="lane", status="IN FORCE (row or information, no verdict weight)",
      prediction="Arm A (A10): 1.1614-1.1814 canonical / 1.1917-1.2267 alt; no-verdict edge 1.23",
      rule="A11(d): 'Falsified' = > 3 sigma_tot on the wrong side of the arm's edge (floor 1.1614 / 1.1917), sigma_tot = "
           "sqrt(sigma_fit^2 + 0.02^2); g > 1.23 no verdict; A10(e): in-band with kappa outside [0.95, 1.05] = 'systematic-limited, no verdict'",
      decide=[(PRE, 1139, "Falsified\" = > 3σ_tot on the wrong side of the arm's edge")],
      readings="A11(d)'s table, drawn at sigma_tot 0.028, puts the falsified edge at 1.056 (canonical) and calls 1.056-1.084 "
               "'disfavored (2.8-3.8 sigma_tot)', which overlaps the sentence's '> 3 sigma_tot' (= 1.0774 at 0.028). The sentence is "
               "applied; the table edge is printed beside it. The headline chain's law-first line (S2) uses sigma_sys(b) and is separate."),
 dict(id="P4", cls="A", scored_by="lane", status="IN FORCE (row or information, no verdict weight)",
      prediction="Arm B corrected (A12): 1.0000 +- 0.0025 both footings (1.0025 +- 0.0037 sunward gate only)",
      rule="A12(d): killed from above at gamma-hat >= 1.084 (both footings); otherwise not killed, 'indistinguishable from Newton by "
           "this estimator' (A12(g)), never confirmed",
      decide=[(PRE, 1244, "≥ 1.129 → ≥ 1.084"), (PRE, 1268, "Arm B is not a testable arm of this preregistration")]),
 dict(id="P5", cls="A", scored_by="lane", status="IN FORCE as information (11-15); DR4OC1 v1.1 section 4 lists 'Embedded systems Newtonian' as retired",
      prediction="Arm C (A13): gamma_v = 1.000 exactly, pooled, both footings",
      rule="A13(d): z_C = (g - 1)/sigma_tot; consistent |z|<2; disfavored |z|>3 (z <= -3 sub-Newtonian); z >= 3 falsified IF the "
           "stability requirements pass, else 'systematic-limited, no verdict'; g > 1.23 no verdict; survival never confirmation",
      decide=[(PRE, 1324, "The frozen verdict rule is unchanged: \"consistent\" means"), (PRE, 1327, "The z-rule is operative.")]),
 dict(id="P6", cls="A", scored_by="lane", status="IN FORCE (row or information, no verdict weight)",
      prediction="A14(b) derivation chain: 1.000 <= gamma_v <= 1.0725 canonical / 1.0900 alt",
      rule="A14(d): <= ceiling consistent; ceiling to 1.157 (1.174 alt) not a kill; >= 1.157 (1.174) falsified at every allowed xi IF "
           "the stability requirements pass, else 'systematic-limited, no verdict'; > 1.23 no verdict",
      decide=[(PRE, 1473, "falsified at every allowed ξ")],
      readings="The edges 1.157 / 1.174 are the table's numbers (stated in sigma_tot 0.028); the 3-sigma_tot-above-ceiling "
               "distance at the measured sigma_tot is printed beside them."),
 dict(id="P7", cls="A", scored_by="lane", status="IN FORCE (row or information, no verdict weight)",
      prediction="sample-level anisotropy perpendicular-dominant, +0.0013 to +0.0046 in boost units (A10(d2)); an Arm-A rule (A11(b))",
      rule="A2(f)/A11(d2): an opposite-sense split at >= 3 sigma falsifies the derived EFE; A20: quoted only if MEASURABLE (neither "
           "projected fit on the grid edge 0.90 or 1.50), else NOT QUOTED",
      decide=[(PRE, 994, "A measured anisotropy of the opposite sense at ≥3σ falsifies the"),
              (PRE, 1763, "the anisotropy split is **MEASURABLE** only if")]),
 dict(id="P8", cls="A", scored_by="lane", status="IN FORCE as information (11-15)",
      prediction="A21 settling working model: gamma = 1.000",
      rule="A21(c): Arm C's rows unchanged; 1.084-1.23 with stability passing falsifies the settling model with Arm C; survival never confirmation",
      decide=[(PRE, 1789, "Arm C's decision rows score it unchanged")]),
 dict(id="P9", cls="A", scored_by="chain", status="IN FORCE; R rule beside the headline",
      prediction="CFG800 R statistic, scored for CFG740's stiffness construction only",
      rule="A22: KILLED iff R - 1 >= 0.01 and >= 3 sigma_R; CONSISTENT unreachable; CFG816 contamination-limited rule; run once at G14",
      decide=[(PRE, 1809, "requires both R − 1 ≥ 0.01 and R − 1 ≥ 3σ_R")]),
 dict(id="P10", cls="D", scored_by="none", status="VOID (A5)",
      prediction="section 2 s^TX boost dipole (Earth-Saturn ranging template)",
      rule="section 2.3 bands, voided",
      decide=[(PRE, 399, "VOID under α = 2")],
      needs="Not a Gaia DR4 quantity (a planetary-ephemeris range residual), and its bands are void by Amendment 5."),
 dict(id="S1", cls="A", scored_by="chain", status="IN FORCE (headline for the adopted theory)",
      prediction="CQ2: v3s wide binaries screened and Newtonian (gamma_r - 1 = 4.45e-5 / 4.01e-5 at 30 kAU); through the pipeline = Newton",
      rule="no rule of its own; scored by S2's D2 rows (and the R rule beside it) at O15",
      decide=[("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", 5, "this seal adds no rule"),
              (DEC + "OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md", 4, "The 11-05 rows")]),
 dict(id="S2", cls="A", scored_by="chain", status="IN FORCE (headline for the adopted theory)",
      prediction="D2 fork rows: screened excluded iff g - 1 >= 3 sigma; law-first excluded iff anchor - g >= 3 sigma; sigma with sigma_sys(b)",
      rule="dr4_outcome_map.py frozen order (guard, sub-Newton, gate, rows, robustness)",
      decide=[(DEC + "NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md", 30, "law-first excluded")]),
 dict(id="S3", cls="A", scored_by="chain", status="IN FORCE (illustrative arithmetic on S2)",
      prediction="11-05 outcome-map bands (edges move with N and sigma_sys)",
      rule="S2's 3-sigma rule is operative; the bands are its arithmetic",
      decide=[(DEC + "OWNER_DECISION_2026-11-05_DR4_FORKS.md", 8, "Every band below is arithmetic on rules already frozen")]),
 dict(id="S4", cls="B", scored_by="lane", status="IN FORCE (information, 11-05 D2 (a))",
      prediction="CW1 through the pipeline: N 1.002 / 1.010, PQ (bare law) 1.149 +- 0.027 / 1.208 +- 0.007, LOC3 0.986 / 0.981, "
                 "LOC1 0.989 / 0.979, E55 1.214 / 1.276, HALF 1.219 / 1.266 (canonical / alt); Q_pred per form (DR3 geometry)",
      rule="no data rule: section 4's labels are pre-data separations; section 5 'rules out' with no threshold; Q's z is defined "
           "against DR3's Q_obs only. Compared: (g - gamma_inf)/sigma_fit and (Q_obs - Q_pred)/sigma_Q, sigma_Q = sqrt(sigma_stat^2 + 0.020^2)",
      decide=[("cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/SEALED_PREDICTION.md", 146, "A Newtonian result (γ_inf about 1.00) rules out"),
              ("cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/SEALED_PREDICTION.md", 99, "DR4 runs the same estimator on its own pairs.")]),
 dict(id="S5", cls="A", scored_by="lane", status="IN FORCE (description, not adopted)",
      prediction="FN6 window points (gamma_inf per (p, L_MW)); Newton through the same pipeline 0.9919 / 0.9794",
      rule="sigma_tot = sqrt(0.0276^2 + spread^2); EXCLUDED if |g - gamma_inf| > 3 sigma_tot; CONSISTENT if <= 2; TENSION otherwise; "
           "the window is EXCLUDED on a footing only if every point is",
      decide=[("finish_2026_11_04/FN6_powerlaw_screening/SEALED_PREDICTION_DR4.md", 8, "EXCLUDED if abs(gamma_hat - gamma_inf) > 3 sigma_tot")]),
 dict(id="S6", cls="A", scored_by="chain", status="IN FORCE (row; scored only through R)",
      prediction="CFG740 envelope gamma_v - 1 <= 1/2 (s/5.754 pc)^2 (8.9e-4 at 50 kAU); falsifiers gamma_v >= 1.01 at s <= 50 kAU; log-slope 2",
      rule="scored only through R (A22(c)4); D7 N7: falsifier 1 beyond ~37 kAU and falsifier 2 not scored; the envelope line has no error model",
      decide=[(PRE, 1811, "in CFG800 means"),
              ("campaign_fresh_gravity/CFG740_sealed_wb_slope2/FROZEN_CRITERIA.md", 33, "γ_v ≥ 1.01 at s ≤ 50 kAU kills the construction")]),
 dict(id="S7", cls="B", scored_by="lane", status="IN FORCE (information row, 11-15b Q7)",
      prediction="G018 binned gamma_v(s): table 1.0020 (1-3), 1.0134 (3-6), 1.0287 (6-10), 1.0386 (10-15), 1.0440 (15-22), 1.0467 "
                 "(22-30 kAU); its reading: ~1.06 at 1-3 rising to ~1.10-1.11 at 20-30 kAU (registered bracket 1.095-1.111 at 20 kAU)",
      rule="no numeric rule ('DR4's binned profile decides between Newton (kill the field half), the identification (confirm)'); "
           "the observed estimator is not defined; the period-separation half needs orbital periods",
      decide=[("glm53_push/G018_dr4_binned_prediction.out", 71, "DR4's binned profile decides between Newton (kill the"),
              (DEC + "OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md", 40, "are not scored for the adopted theory")],
      needs="period-separation half: per-pair orbital periods (not a Gaia DR4 quantity at 2-30 kAU)",
      readings="G018's own table (1.002-1.047) and its own reading paragraph (~1.06 to ~1.10-1.11) disagree; both are printed."),
 dict(id="S8", cls="B", scored_by="lane", status="IN FORCE (information row, 11-15b Q7)",
      prediction="Falsifier matrix row 1, the DR4 ridge: gamma_v plateau in [1.047, 1.11] at 10-30 kAU; P-s excess +18.4 % at 30.7 sigma; break at 7.4 kAU",
      rule="kill = Newtonian ridge level AND Newtonian P-s ridge; the P-s half needs per-pair orbital periods P_yr (dr4_scorer.py input), "
           "so the kill cannot be evaluated; the level half is compared",
      decide=[("deepseek_push/FALSIFIER_MATRIX.md", 14, "Newtonian ridge level AND a Newtonian P–s ridge"),
              ("deepseek_push/dr4_scorer.py", 11, "rows of (P_yr, s_kAU, gamma_v)")],
      needs="P-s ridge: orbital period per pair (10^4-10^6 yr at 2-30 kAU; no 66-month baseline measures it) and a per-pair "
            "Newtonian control gamma_newton at the same geometry, which the frozen pipeline does not produce",
      readings="Row 1 still quotes Arm B killed at >= 1.129, corrected to 1.084 by A12 a week before the matrix row was written."),
 dict(id="S9", cls="D", scored_by="none", status="STALE-UNRESOLVED",
      prediction="Matrix row 13 K1: the DR4 ridge at the RAR scale kills a0_DE-alone",
      rule="rests on row 1's P-s ridge",
      decide=[("deepseek_push/FALSIFIER_MATRIX.md", 26, "K1 = **the DR4 ridge at the RAR scale**")],
      needs="Rests on the period-separation ridge, which needs per-pair orbital periods: not a Gaia DR4 quantity."),
 dict(id="S10", cls="D", scored_by="none", status="NOT A REGISTRATION (its own record); 11-15b Q7 lists E6/E7 for one information sentence",
      prediction="deepseek E6: gamma_v rising 1.002 -> 1.047 to 30 kAU; E7: 7.4 kAU P-s break",
      rule="none of its own",
      decide=[(MAP, 61, "must not be represented as registered"), ("deepseek_push/PREDICTIONS.md", 15, "1.002 → 1.047")],
      needs="Not a registration by its own record (G026). E7 also needs orbital periods. Q7's information sentence is printed."),
 dict(id="S11", cls="C", scored_by="none", status="IN FORCE as information (CZ1 defect noted by CW1)",
      prediction="KT20 filter: gamma = g/g_N suppressed below 5-8 kAU, plain QUMOND above ~15 kAU (1D, spherical average)",
      rule="'PREDICTION, nothing graded'",
      decide=[("rebuild_2026_10_22/KT20_filter_wide_binaries/README.md", 25, "the projection onto observed velocities isn't done"),
              ("rebuild_2026_10_22/KT20_filter_wide_binaries/README.md", 1, "PREDICTION, nothing graded")],
      needs="Its gamma is a 3D force ratio; turning it into the observed velocity statistic needs the projection and population "
            "method the seal does not fix (CW1 did a successor version, carried as S4's forms). ESA's DR4 holds the raw data; the "
            "work is a CW1-size solve per form, and no rule exists to grade it."),
 dict(id="S12", cls="D", scored_by="none", status="NOT A REGISTRATION (owner quarantine)",
      prediction="gemini38: 1.116-1.135 at 20 kAU", rule="none",
      decide=[(MAP, 63, "owner quarantine of that exercise")],
      needs="Not a registration by its own record: a quarantined exercise."),
 dict(id="W1", cls="A", scored_by="chain", status="IN FORCE (headline scoring rule)",
      prediction="not a prediction: sigma_sys(b) with the seed-mean NSS-off entry", rule="gate 0.048 / 0.058; chain steps G11, G11S, O12",
      decide=[(DEC + "OWNER_DECISION_2026-11-05c_DR4_SEED_MEAN_NSS_OFF.md", 1, "the NSS-off entry of σ_sys(b) as a seed mean")]),
 dict(id="W2", cls="A", scored_by="chain", status="IN FORCE (headline label rule)",
      prediction="not a prediction: UNDECIDED if the seed-mean entry or the NSS-off rung is unavailable", rule="11-24 / 12-01",
      decide=[(DEC + "OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md", 32, "UNDECIDED here means the registered error could not be measured")]),
 dict(id="W3", cls="D", scored_by="none", status="IN FORCE (reporting rule, only if the chain stops)",
      prediction="not a prediction: the stopped-chain rule (11-28 D3)", rule="a branch named only if every allowed label gives the same branch",
      decide=[(DEC + "OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md", 86, "A branch is named only if every such label gives the same branch.")],
      needs="Not a prediction: a reporting rule for a stopped chain, run by hand by the lead only if the chain stops at G11S/O12."),
 dict(id="W4", cls="A", scored_by="lane", status="IN FORCE (row or information; a branch name is never a verdict)",
      prediction="DR4BR1 branches per footing: BN Newton 1.000; BS chain up to 1.0725 / 1.0900; BL bare law 1.1875-1.1950 / "
                 "1.2375-1.2425; BM the gap; dead if its own template is rejected",
      rule="DR4BR1 profile rule (A3): templates with one free offset |c| <= 0.05; order BS, BN, BL with Delta chi2 >= 9; rejected at "
           "p < 0.0027; compatible with the frozen label else split; BS/BL need the NSS-off rung's 20-30 kAU bin within 1 sigma",
      decide=[(OC10, 87, "The chain is named if it beats both others by"),
              ("closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md", 5, "a branch name is never a")]),
 dict(id="W5", cls="B", scored_by="lane", status="IN FORCE (report-only, 11-15b Q8)",
      prediction="A14(c) r_b per s_proj bin [2,3,5,7,10,15,20,30] kAU; xi-hat by chi2 against the chain's templates; forecast "
                 "sigma(ln xi) 0.20 / 0.15-0.16 at xi <= 0.04 pc, N 30,000",
      rule="a measurement conditional on the chain's law, not a verdict statistic; r_b flat at zero is Newton's and Arm C's signature",
      decide=[(PRE, 1449, "measurement conditional on the chain's law, **not** a verdict statistic")]),
 dict(id="W6", cls="D", scored_by="none", status="IN FORCE (pre-data, labelled MARGIN HOLDS, UNCHANGED)",
      prediction="CQB1: CQ2's screening margin under the Pi^6 blend", rule="pre-data label",
      decide=[("closure_2026_11_15/CQB1_cq2_under_blend/RESULT.md", 3, "MARGIN HOLDS, UNCHANGED")],
      needs="Not a Gaia DR4 quantity: a pre-data theory check, labelled before the data."),
 dict(id="W7", cls="C", scored_by="none", status="IN FORCE (information vetoes; GO lines absent)",
      prediction="VET1 information-only contamination vetoes on the primary catalogue", rule="VET1 section 5 words; no verdict weight",
      decide=[("closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md", 12, "V1 has no reading (NEEDS OWNER)"),
              ("closure_2026_12_01/VET1_dr4_information_vetoes/FROZEN_CRITERIA.md", 13, "VET1 has no verdict weight for any theory")],
      needs="A per-star DR4 fetch (RV jitter and spurious-signal columns) that needs GO VET1 (absent), GO VET1 DR3 for its K2 check "
            "(absent) and the owner's V1 reading. ESA's DR4 holds the columns; the work is VET1's own lane."),
 dict(id="W8", cls="A", scored_by="chain", status="IN FORCE (reporting label on every gamma-hat row)",
      prediction="not a theory prediction: A18 'seed-sensitive' label", rule="chain step G10 (seed_label.py --evaluate)",
      decide=[(PRE, 1708, "with the label **\"seed-sensitive\"**")]),
 dict(id="W9", cls="D", scored_by="none", status="IN FORCE (sample definition)",
      prediction="not a prediction: cut-12 placement (A17, 12-02, 12-02b)", rule="sample definition",
      decide=[(PRE, 1620, "THIS AMENDMENT FIXES HOW CUT 12")],
      needs="Not a prediction: a sample definition applied by the chain at G5."),
 dict(id="W10", cls="D", scored_by="none", status="IN FORCE (reported sample variants)",
      prediction="not a prediction: A15(c), A16(a)/(b), CFG825 variant catalogue", rule="reported beside the primary, never substituted",
      decide=[(PRE, 563, "never substituted"), (PRE, 1529, "MAPS THE FROZEN CUT LIST")],
      needs="Not a prediction: reported sample variants (no wrapper command; by hand or 'not run')."),
 dict(id="W11", cls="C", scored_by="none", status="NOT A REGISTRATION (listed in DR4OC1 v1.1 section 4)",
      prediction="wide-binary orbit shape: mean cos^2 gamma raised by 0.012-0.019 beyond 2 kAU", rule="none; its lane: NOT SEPARABLE in practice",
      decide=[(V11, 181, "Wide-binary orbit shape."), (V11, 155, "None of these is form B's, and none is scored for form B.")],
      needs="The angle between each pair's relative velocity and its separation: the registered catalogue carries |v_perp| and the "
            "separation's position angle, not the velocity direction. ESA's DR4 holds both stars' proper motions; a new catalogue "
            "column and the hunt lane's estimator (file not located) would be needed. Also not a registration by DR4OC1 v1.1."),
 dict(id="W12", cls="D", scored_by="none", status="SUPERSEDED (August, retired)",
      prediction="Oort-cloud comets and wide binaries moving together (conditional joint EFE signature)", rule="conditional; nothing frozen",
      decide=[(V11, 174, "Oort-cloud comets and wide binaries moving together."),
              ("opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md", 120, "No detection is claimed and nothing is frozen.")],
      needs="Not a Gaia DR4 quantity (comet aphelia), and nothing was frozen by its own text."),
 dict(id="W13", cls="D", scored_by="none", status="STALE-UNRESOLVED",
      prediction="Arm A target under a local a0: a conditional 'charge meter'", rule="none (a note about the registration)",
      decide=[("opus_48_extended_research/papers/DR4_TARGET_UNDER_LOCAL_A0.md", 14, "the registration itself is untouched")],
      needs="Not a registration by its own record: a note about Amendment 10's target, conditional on an unmeasured local charge."),
 dict(id="W14", cls="C", scored_by="none", status="WITHDRAWN (v6)",
      prediction="July cubic separation law: gamma_v - 1 ~ s^3 beyond ~50 kAU (p = 3); five falsifiers", rule="its own; branch withdrawn",
      decide=[("opus_48_extended_research/papers/WB_CUBIC_GATE_LAW.md", 58, "this law is already falsified without any new observation."),
              (PRE, 110, "this test cannot be run on DR3")],
      needs="The shape test needs ~2000 clean pairs per bin beyond 50 kAU; the registered catalogue stops at 30 kAU (cut 6). ESA's "
            "DR4 holds the raw pairs; a separate wide-separation build and slope fit (method not fixed) would be needed. Its own v6 "
            "text records falsifier #5 as reached from the theory's side."),
 dict(id="W15", cls="D", scored_by="none", status="NOT A REGISTRATION (their own text)",
      prediction="NLX1 / L3K1 candidate-action wide-binary boosts", rule="none",
      decide=[("closure_2026_11_30/NLX1_nonlocal_metric_candidate/RESULT.md", 185, "this is not a registered prediction"),
              ("closure_2026_12_01/L3K1_l3_norm_khronon/RESULT.md", 168, "Reported, not graded")],
      needs="Not a registration by its own text; any comparison is post hoc."),
]
