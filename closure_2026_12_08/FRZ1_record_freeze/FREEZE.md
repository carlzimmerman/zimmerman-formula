# FRZ1: record freeze, 2026-12-08 (a dated snapshot of every word and hash, not a stop)

**Snapshot time:** 2026-12-08, about 02:55 UTC. **Pin:** origin/main `15b1412480` (committed 2026-12-08T02:50:48Z,
"ARM2 RESULT"). Every origin commit and every sha256 in this file is read from the pin with `git show <pin>:<path>`.
Lanes that push after the pin are not in this snapshot.

**What this is.** The freeze lane of owner decision 2026-12-08a, part 3
(`closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md`, "Yes, freeze and kit"). Read
with that decision's answer 1 ("No, keep pushing"), the freeze is a dated snapshot of every word and hash. It is not a
stop and not a closing word: the record stays open and BOUNDED SURVIVAL (BCS1, adopted 2026-11-15) stays the standing
state.

**What this is not.** A record lane: it computes nothing new, changes no gate word, edits no other lane's file and
adopts nothing. kappa = 1/2 and 5.41 are FITTED. Footings are never pooled (canonical a0 = 9.3603e-11, alt a0 =
1.1312e-10 m/s^2). Form B's second component is cold dark energy, a gravitating field component, never a particle.
Form B, rule 6 and P9 stay ADOPTED.

**Hashes.** `FREEZE_HASHES.txt` holds the sha256 of every file this snapshot cites (at the pin), and of the 231 lane
RESULT files. `frz1_inventory.py` regenerates the lane inventory (`frz1_inventory.tsv`) from the pin;
`frz1_hashes.py` regenerates `FREEZE_HASHES.txt` from this file and the inventory.

**Certificate.** `FRZ1.lean` (exit 0, `FRZ1_lean.out`) states the seventeen row words per footing, derives the five
parent words from their sub-rows, and proves the tally 10 / 5 / 2 on each footing by `decide`. `FRZ1_MUTATE.lean`
flips one word (G16 canonical NOT DECIDED -> PASSES) and exits 1 (`FRZ1_MUTATE_lean.out`). The certificate checks the
step from the copied words to the counts only; it does not check a number, the physics, the data or the code.

## 1. Sources, in order of authority (latest wins per row)

1. Owner decision files that set a gate word:
   - `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` (origin 1005946f33): form B as graded; its row
     words were carried into ARA3's frozen table.
   - `closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md` (origin d1ed99a3c1): P9; changes no row
     word by itself.
   - `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md` (origin 21f11e37cc): **G8 FAILS -> PASSES**.
   - `closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md` (origin a65f045012): **G16 added
     and read NOT DECIDED** (supersedes 12-07l).
   - `closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md` (origin 5a82cde42d):
     **G10b canonical and G10d FAILS -> NOT DECIDED (RED TEAM)**; G10 still FAILS through G10c.
     Its G10d information bullet is corrected forward by
     `closure_2026_12_08/CORRECTION_2026-12-08_TO_DECISION_12-08a_G10D_GAS_ROWS.md` (origin 48d33a41ce, after the pin;
     see section 8b).
   - `closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md` (origin ca07a5f3ac, last
     95b17cca44): changes no gate word (section 4).
   - No other owner decision file of `closure_2026_11_*` or `closure_2026_12_*` sets a G0-G16 word after the frozen
     table (decisions 12-05b/12-05c, CQ2 MOVE adopted then withdrawn, leave G2 as frozen).
2. `closure_2026_12_08/CLX2_closure_decision_batch/DECISION_BATCH.md` (origin 504e7a0968, last 449e89e9c6), read
   with its dated **G11a CORRECTION** block: G11a WAS graded with rule 6 at P9 by FBR1 and FAILS; the section 2 text
   "short by 0.68-0.77 dex ... never graded" is stale and is not used here.
3. KIT1's row file `closure_2026_12_03/RTG10_red_team_g10_rows/G10BD_ROW_2026-12-08a.md` (origin a4766ff93f), the
   12-08a reading of G10b canonical and G10d.
4. The frozen table `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` (origin 61005c16df),
   graded against `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md` (origin 542fde448b), for every
   word no later decision moved. It is left as committed (it still prints G8 FAILS and G10b canonical / G10d FAILS).

## 2. Every gate row's word (form B, both footings)

Origins are the commit that first added the cited file on origin/main. "Set by" names the act that fixed the word:
"frozen grade" means ARA3's grade against its frozen criteria, unmoved by any later decision.

| row | what | word, canonical | word, alt | deciding number, canonical | deciding number, alt | deciding lane (RESULT / source, origin) | set by |
|---|---|---|---|---|---|---|---|
| **G0** (via G0b) | one covariant action | **FAILS** | **FAILS** | G0a PASSES (v3s + Pi^6, residuals <= 7e-40); G0b: the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge | same (not footing-dependent) | JCL1 `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` (444884c68c); FORM6 `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` (11a8754087) | frozen grade (ARA3) |
| **G1** | Cassini quadrupole, line 5.2e-27 s^-2 | **PASSES** | **PASSES** | max Q2 1.9e-34 s^-2 at L* 24 pc; second route 1.60865e-34 vs 1.60875e-34 | second route 1.36859e-34 vs 1.36898e-34 | AX1 `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md` (0c5f1cb613) | frozen grade |
| **G2** | wide binaries in Arm A's band (1.1614-1.1814 can, 1.1917-1.2267 alt) | **FAILS** | **FAILS** | gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc): Newtonian | same: Newtonian on both footings | CQ2 `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` (95303af61c); C6 `covariant_push_2026_10_22/C6_literal_cassini/README.md` (ae428dc252); information: HHG1 `closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/RESULT.md` (c90957c1d0): a planet-clean form-B-class screen keeps the field below the law out to 28.59 kAU (can) / 30.92 kAU (alt) | frozen grade |
| **G3** | PPN gamma, beta; planets | **PASSES** | **PASSES** | gamma - 1 <= 9.8e-14 to 10 AU; Mars 0.173 of its bound | gamma - 1 <= 1.3e-13; beta - 1 <= 1.1e-12 | V3W `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` (17d7b7ecdc) | frozen grade |
| **G4** | c_T = c | **PASSES** | **PASSES** | \|dv/c\| <= 5.1e-32 | <= 6.2e-32 | V3W (17d7b7ecdc) | frozen grade |
| **G5** | lensing slip | **PASSES** | **PASSES** | Psi_1 = Phi_1 at O(GM); slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5 | same | V3W (17d7b7ecdc) | frozen grade |
| **G6** | outer globular clusters | **PASSES** | **PASSES** | L* >= 21.7 pc (D10 floor 21.68) | L* >= 22.9 pc (22.85) | D10 `doors_push_2026_10_22/D10_native_Lstar/README.md` (3ac0573063); information: PAL1 (3dfe052207) Pal 4 FORM B CONSISTENT, Pal 14 NOT EVALUABLE (TIDES); P4R1 (95a814004c) unscreened-law rejection NOT ROBUST (Delta -0.92 can / -0.62 alt) | frozen grade |
| **G7** | no dark-matter particle | **PASSES** | **PASSES** | cold dark energy is a gravitating field component | same | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` (1005946f33) | frozen grade; 12-08b keeps it (form B has no particle) |
| **G8** | health H1-H3 | **PASSES** | **PASSES** | G8a PASSES; G8b PASSES (with limits L1-L5); G8c PASSES by criterion B, **light-cone criterion A FAILS printed beside** | same | H2N3 `closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md` (8ab0a4fab3); H2N5 RESULT (895076942f) | decision 2026-12-04 (21f11e37cc) |
| **G9** | alpha1 = alpha2 = 0 | **PASSES** | **PASSES** | alpha1 = alpha2 = 0 at beta = 0; leaf tilt 1.7e-7 of the bound | same | AX1 (0c5f1cb613); `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md` (2980841b43) | frozen grade |
| **G10** (via G10c) | rotation curves and the RAR | **FAILS** | **FAILS** | see sub-rows | see sub-rows | RTG10 `closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md` (c5e13cc266); row file (a4766ff93f) | frozen grade; sub-rows by 12-08a |
| G10a | SPARC grader | PASSES | PASSES | rms 0.0563 dex, line 0.0660 | rms 0.0558 | `closure_2026_11_06/CLOSURE_FINAL.md` (1d1059a07e) | frozen grade |
| G10b | FG1 Upsilon tilt, exact field | **NOT DECIDED (RED TEAM)** | PASSES | +0.170 against 0.15 (bootstrap sd 0.127), printed permanently | +0.090 | RTG10 (c5e13cc266); QX11 / CLOSURE_FINAL (1d1059a07e) | decision 2026-12-08a (canonical); frozen grade (alt) |
| G10c | LSB discs, AGC 114905, 105 HUDs | **FAILS** | **FAILS** | AGC 114905 -0.727 dex at i 31 deg; HUD median -0.647 [-0.736, -0.570]; Malin 1 FAILS by rule | AGC -0.765; HUD -0.686 [-0.774, -0.609] | RTG10 `rtg10_g10c.out` (c5e13cc266) | frozen grade; RTG10 still FAILS |
| G10d | X-ray ellipticals, 7 systems, 2-8 R_e | **NOT DECIDED (RED TEAM)** | **NOT DECIDED (RED TEAM)** | +0.210 dex (Kroupa) against 0.15, printed permanently | +0.189 | RTG10 (c5e13cc266); information EIM1 (af1248996e) stars-only +0.084 / +0.142 (see note a) | decision 2026-12-08a |
| **G11** (via G11a) | galaxy-galaxy lensing | **FAILS** | **FAILS** | see G11a | see G11a | | frozen grade |
| G11a | KiDS outer lensing with rule 6 at P9 | **FAILS** | **FAILS** | 0.5-1.1 Mpc short by +0.142 dex (+6.2 sigma) after FBR1's A2 fix (central +0.077, +3.3 sigma before it; favourable +0.139) | +0.139 (+6.0 sigma) after the fix (central +0.074; favourable +0.135) | FBR1 `closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md` (e5a27bfff3), `fbr1_g11a_audit.out` | frozen grade; graded with rule 6 per CLX2's correction |
| G11b | KiDS stacks, rows 12, 13 | NOT DECIDED | NOT DECIDED | NO POWER (owner); KO3 (48a5ed5f4a): instrument NOT REPAIRED, row 12 NO POWER | same | KO3 RESULT (48a5ed5f4a) | frozen grade |
| G11c | KiDS isolated, lensing = dynamics | PASSES | PASSES | A = 1.129 +- 0.206 | A = 1.035 +- 0.187 | V3W (17d7b7ecdc) | frozen grade |
| **G12** | DR4 Milky Way curve | **PASSES** | **PASSES** | every MWB1 row NOT DIAGNOSTIC; LFL1 chi2 7.72 vs halo 7.24 (LEVEL) | 7.01 vs 7.24 | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md` (731ad48284); information: MWK2 (dea5289917) corner words HOLD on the law | frozen grade |
| **G13** (via G13a) | clusters | **FAILS** | **FAILS** | see G13a | see G13a | | frozen grade |
| G13a | outer cluster shear (row 20) | **FAILS** | **FAILS** | ZN4 G-OUT-M3 +4.41 at f* 0.034 (+4.13 at f* 0.0615), statistics only; +3.0 to +3.5 with systematics; RTG13 red team +2.69 (easiest cell +2.18), line Z <= 2 | the frozen table quotes ZN4's +4.41 for both footings; RTG13 +2.65 (easiest cell +2.15) | ZN4 `rebuild_2026_10_22/ZN4_cluster_resolution/README.md` (beb7848376); RTG13 RESULT (44a4a13245) | frozen grade; RTG13 FAILS / FAILS |
| G13b-d | X-COP, Bullet, groups | NOT DECIDED | NOT DECIDED | as ARA3 TABLE lines 65-67 | same | `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` (76634be68d) | frozen grade |
| **G14** | CMB era | **PASSES** | **PASSES** | by construction (5.41 fitted to the CMB); primary-CMB likelihood LCDM 3732.7550, form B 3732.7558 | same | CJ1 SCORECARD (76634be68d) | frozen grade |
| **G15** | registered DR4 wide-binary label | **NOT DECIDED** | **NOT DECIDED** | gamma-hat 1.1375, sigma_b 0.0629, +2.19 sigma from Newton; label UNDECIDED | gamma-hat 1.1575, sigma_b 0.0572, +2.75 sigma; UNDECIDED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` (c0fc9548db, last 7d2a7cb80a) | frozen grade |
| **G16** | MW vertical field, pulsar accelerations | **NOT DECIDED** | **NOT DECIDED** | exact-field (disc-hugging) reading alone FAILS, printed beside: 2.0 errors from the local K_z row (RKZ2); 1.9-4.8 sigma from the pulsars (both footings together, as 12-07n quotes it) | same reading 3.9 errors from the K_z row (RKZ2); alone excluded on alt at 4.1 (RKZ3) | PSR1 RESULT (61b3371eaf); RKZ2 (18eaa5ab53); RKZ3 (3157ab0999) | decision 2026-12-07n (a65f045012) |

Notes:
- (a) G10d information: EIM1's "gas as read" rows are void and are not quoted here (EIM2 found those gas masses 7 to
  28 times too large); see the forward correction `closure_2026_12_08/CORRECTION_2026-12-08_TO_DECISION_12-08a_G10D_GAS_ROWS.md`
  (origin 48d33a41ce) and decision 12-08b's own correction (bc0868f2a5, time note 95b17cca44). The rows that stand are
  EIM1's stars-only rows, canonical / alt against the 0.15 line: G +0.084 / +0.065 (measured central IMF), C +0.142 /
  +0.122 (measured gradient); with Humphrey's own gas, C +0.140 / +0.120; at 8 R_e +0.23 to +0.29, above the line in
  every row (EIM2 8268189dd2: the 8 R_e points are measured; EIM3 053176a2ac: REPRODUCED). G10d's word is unchanged:
  NOT DECIDED (RED TEAM). KIT1's row file and decision 12-08a still print the void rows as information; both are
  frozen files and are not edited here.
- (b) G16 is always shown with the four lines of decision 12-07n (the exact-field FAILS; the round reading read on the
  pulsars only after the result; NOT DECIDED is not PASSES; the row was made a gate after it had been graded). PSR1's
  raw D is never quoted as a size.
- (c) G8 is always shown with the light-cone FAILS beside it, and with the note that criterion B was chosen after the
  row had been graded under criterion A.

## 3. The tally by decision (verified)

| footing | PASSES | FAILS | NOT DECIDED |
|---|---|---|---|
| canonical | **10** (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14) | **5** (G0, G2, G10, G11, G13) | **2** (G15, G16) |
| alt | **10** (same rows) | **5** (same rows) | **2** (same rows) |

**Verified: 10 PASSES / 5 FAILS / 2 NOT DECIDED on each footing, as expected. My count does not differ on any row.**
Certified in `FRZ1.lean` (`tally_canonical`, `tally_alt`, `fails_are`, `not_decided_are`, `passes_are`), with the five
parent words derived from their sub-rows by the parent rule. On the sixteen frozen gates alone (without G16) the counts
are 10 / 5 / 1 by decision (9 / 6 / 1 as frozen).

Naming: the five FAILS are carried by G0b, G2, G10c, G11a and G13a; the parents G0, G10, G11, G13 fail through them.

## 4. Decision 2026-12-08b, as it stands in the record

`closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md` (origin ca07a5f3ac; correction
bc0868f2a5; time note 95b17cca44):
- **The core** is two statements: the law g^2 / (a0 + g) = g_N, i.e. nu(y) = 1/2 + sqrt(1/4 + 1/y), and
  a0 = kappa c sqrt(G rho_DE) on the two footings, never pooled ("Yes, that's the core"). Everything else (form B's
  action, the screen and L*, mu_K, rules 5 and 6, the share 5.41) is free to change in a proposal.
- **The no-particle rule is removed for candidates.** A candidate completion may carry a dark particle or medium and
  must state a checked reason it has not been detected.
- **It adopts nothing and changes no gate word.** Form B, rule 6 and P9 stay adopted; the table and the tally 10 / 5 / 2
  are unchanged; form B has no particle, so G7 keeps its word. The recording session's reading (a non-detection row in
  place of G7 for a particle candidate) is PROPOSED, not adopted.
- At that decision's time no candidate in the record passes every row, with or without a particle.

## 5. Lanes running at the snapshot (no word)

| lane | folder | criteria origin (on origin/main) | state at the pin |
|---|---|---|---|
| HCR1 | `closure_2026_12_08/HCR1_hud_joint_corner/` | 6a8f40b3ae | criteria only on origin; code committed locally (86c9925bdf) before its first run; no number, no RESULT |
| LFX1 | `closure_2026_12_08/LFX1_like_for_like_fail_ledger/` | cd49321020 | criteria only on origin; outputs on disk, no RESULT |

Other folders dated 12-02 to 12-08 with criteria and no `RESULT*.md` are not running:
- Their results sit in other files: reviews (H2N3, KFR2, MVS2, BL2D3, FCG2, HSG2 `REVIEW.md`); notes and deposits
  (DR4FIRST1, FBL1, KHS1, OORT1E, GLN1, KIL1, WBD1); and lanes whose result commit wrote README or `.out` files
  (DR4BLK1 `m1_RESULT.md`, DR4HIS1, ARA2, ARA7, DR4EA1, KFP1, A0ZB1, A0ZB2, BMX1, D0PN1-3, SDC1, CQ2X1, ESM1, LPF1, MAS3,
  MDS1, MIN1, QMD1, SPD1, THK1, VKZ1).
- NCR1 was WITHDRAWN before any number (5b5cfb82ac).
- KPR1 is a pre-registration with no test run (86a5c6c34d, departure c47534aa03).
- RENP1 is parked by decision 12-07h and is not on origin/main at the pin.
- ARM2 landed at the pin itself (RESULT, NOT EVALUABLE / UNPOWERED).

## 6. Open items at the snapshot

1. **G2's open door.** HHG1 (c90957c1d0): no form-B-class screen at the wide-binary scale was found to keep the planets
   clean, and none is excluded at the gate level; the cheapest flip (moving reading) clears Mars but removes the
   binaries' boost. The remaining door is an embedded 3-D solve of the Sun in the Galaxy's field, which is not
   lane-sized here.
2. **G10c.** HCR1 (running) asks whether the HUD low survives when the red teams' corners are taken jointly.
3. **G0b.** No action yields rules 5 and 6 (JCL1: not constructible in form B's family). Candidate completions graded and
   closed this push: CAN1, CAN2, FQ1, NLW1, FPP2's cells, O6C1, SBC1 / SBN1, RGR1. None is named that passes.
4. **G11a's radial shape.** Too little lensing mass at 0.5-1.1 Mpc in every corner (+0.135 to +0.145 dex after the
   fix) and an over-prediction at 1.3-2.7 Mpc that depends on the neighbour term. A rule-6 layout change is free under
   12-08b; none is graded.
5. **G13a.** RTG13 FAILS / FAILS; the generous carriers would have to be 1.09 to 1.40 times their stated size to reach
   the line. Nothing on the record moves it.
6. **PA5's fermion window (Path A) is not recomputed since G10d moved.** PA5's lower edge came from the X-ray
   ellipticals (10.5 / 9.49 eV) against SPARC's upper edge (8.79 / 8.56 eV). With G10d now NOT DECIDED (RED TEAM) and
   only EIM1's stars-only rows quotable, whether the window opens has not been computed.

## 7. Proposed tag (NOT created, NOT pushed)

**Proposed: `record-2026-12-08-bounded-survival`, on the commit that carries this FREEZE.md** (FRZ1's commit on
origin/main).

- It fits the snapshot: the standing state at the pin is BOUNDED SURVIVAL (the record is open, "No, keep pushing"); the
  date is the decision date; and the name makes no closing claim.
- FRZ1's commit descends from the built v1.9 kit (bc4b1f8c0e, an ancestor of the pin), so one tag on FRZ1's commit
  marks the v1.9 kit and every word and hash of this freeze together. KIT1 proposed the same name for the v1.9 build
  commit. If the owner prefers the tag there, this freeze would take `record-2026-12-08-freeze` on its own commit
  (KIT1's README already anticipates that pattern).
- Creating or pushing any tag is the owner's call. Nothing is deposited without the owner's separate "publish".

## 8. Hash-quoting discrepancy found while reading (reported, not fixed)

The task note quoted VKZ2 stage 3's RESULT origin as 71acf0f50c. That is the local commit hash. On origin/main the
same RESULT_STAGE3.md was added by **f4bd35f7a8**. Local main and origin/main have diverged by the cherry-pick
convention: about 2,676 local commits are not ancestors of origin, and origin has 2,680 not in local. This snapshot
quotes origin hashes throughout. Similarly RTG10's RESULT is 8823a9be04 locally and c5e13cc266 on origin (the decision
files quote the origin hash correctly).

## 8b. Dated addendum, 2026-12-08 about 03:01 UTC (after the pin; the snapshot above is otherwise unchanged)

Added at the coordinating session's request. Both files below are on origin/main after the pin 15b1412480; their hashes
are in `FREEZE_HASHES.txt` section D, read at origin/main 8e4671fe4e.
- `closure_2026_12_08/CORRECTION_2026-12-08_TO_DECISION_12-08a_G10D_GAS_ROWS.md` (origin 48d33a41ce): a forward
  correction to decision 12-08a's G10d bullet. The "gas as read" EIM1 rows are void; the stars-only rows stand (note
  (a) in section 2). It changes no word: G10d stays NOT DECIDED (RED TEAM).
- Decision 12-08b's forward fixes: the correction section (bc0868f2a5) and the time note (95b17cca44), both already
  inside the pin.
- `closure_2026_12_08/CARLS_DECISION_2026-12-08c_NAME_AND_CLOSURE_FOCUS.md` (origin 9a27f020af): Carl's decision on
  naming ("Carl's" in place of "owner" in new files and commit messages, going forward only) and the focus on
  closing every row under one stated theory. It adopts nothing and changes no gate word. Decision files are now read
  under both prefixes, `OWNER_DECISION_*` and `CARLS_DECISION_*`; no other `CARLS_DECISION_*` file exists on origin at
  this addendum. **The tally is unchanged: 10 / 5 / 2 on each footing.**
- Correction to my own text above: section 2's note (a) quoted the void rows' range when first pushed (8e4671fe4e). It
  is rewritten here so that no void number is quoted. The other words and numbers of the snapshot are not changed.

## 9. Every lane result since 2026-12-02

### 9a. Main record (closure_2026_12_02 to closure_2026_12_08)

Word / headline = the file's first heading line, verbatim and truncated (FRZ1 assigns no word). Origin = the commit that first added the file on origin/main.

| lane | RESULT file | origin | sha256 (first 16) | word / headline (verbatim, truncated) |
|---|---|---|---|---|
| BMS1 | `closure_2026_12_02/BMS1_binary_mass_scale_and_veto/RESULT.md` | c59caa83c0 | 7aad71f90fff1e48 | BMS1 result (2026-12-02): DR4 binary mass scale and the nss_multiplicity companion veto |
| DR4AN1 | `closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md` | bc781073b3 | 133c2b36a135051b | DR4AN1 result -- is the orientation split tied to the external-field direction? |
| DR4PAR1 | `closure_2026_12_02/DR4PAR1_parallel_execution/RESULT.md` | b6bea802f8 | d33c24c453a57ea8 | DR4PAR1 RESULT: running the offline steps of the DR4 wide-binary chain in parallel, with identical results |
| DR4SF1 | `closure_2026_12_02/DR4SF1_needed_pairs_route/RESULT.md` | 6cf519a710 | 8adf22e45f2b8a50 | DR4SF1 RESULT: the chance-alignment score for the pairs the cuts can keep, by the builder's own calls |
| KAP1 | `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md` | 8dc871c7a6 | 63bbca675b2fb9d9 | KDR4 RESULT (folder KAP1_kappa_from_dr4_mw_curve; cite as KDR4, see ID_NOTE.md): kappa from the Gaia DR4 Milky Way curve |
| KZD1 | `closure_2026_12_02/KZD1_vertical_force_self_built/RESULT.md` | 7402e3ec54 | 5d64e3b5c209c1f1 | KZD1 RESULT: a self-built vertical Jeans K_z from Gaia DR4 (2026-12-02/03) |
| LNG1 | `closure_2026_12_02/LNG1_lcdm_no_go/RESULT.md` | 50d3fc2621 | 6a6abcb5e546b3ad | LNG1 RESULT (2026-12-02): RAR low-acceleration slope. LCDM reads TENSION (consistent): z_local +1.47, z_glob 0.12. Form B PASSES on both footings |
| LNG2 | `closure_2026_12_02/LNG2_rar_joint_sim_suites/RESULT.md` | be1123f43b | 42050e94cc096cd8 | LNG2 RESULT (2026-12-03): joint RAR slope + scatter. LCDM reads TENSION (consistent), FRAGILE; z_joint 3.23 local against FIRE-2, 1.92 after look-e... |
| LSR1 | `closure_2026_12_02/LSR1_local_steradian_law/RESULT.md` | 7b13a8317a | e9f01a3ae9f3431a | LSR1 RESULT: is there a law that counts rho over one local steradian? |
| OCR1 | `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md` | 7b61219860 | ffd9f16aed383879 | OCR1 RESULT (DR4, run before the BHB cross-match landed; DEPARTURES D6) |
| QAC1 | `closure_2026_12_02/QAC1_quasar_solar_acceleration/RESULT.md` | 42c023a3c1 | 80437bb1c2ce93ca | QAC1 RESULT: the Sun's acceleration from the Gaia DR4 quasar glide |
| RPC1 | `closure_2026_12_02/RPC1_resolved_pair_newtonian_control/RESULT.md` | dd8b86a7fc | cf70d5c37db8c21d | RPC1 result: DR4 resolved-pair Newtonian control |
| RPS1 | `closure_2026_12_02/RPS1_relativistic_parameter_search/RESULT.md` | 8104001d5b | c9603819cd88dd93 | RPS1 RESULT: form B's relativistic parameter space against data combinations |
| TWV1 | `closure_2026_12_02/TWV1_hidden_triple_veto_variant/RESULT.md` | f7dc9cc9ee | a1f7056b1852033a | TWV1 result (V0-V3 and A1 R1-R4; A2 pending its fetch) |
| ARA1 | `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/RESULT.md` | c1d0b11afc | 3661c33d05329a36 | ARA1 — RESULT |
| ARA3 | `closure_2026_12_03/ARA3_action_search_all_gates/RESULT.md` | 84c73d32b3 | 29f500595a05e2da | ARA3 — result: no action passes every gate G0-G15 |
| ARA3 | `closure_2026_12_03/ARA3_isotropic_external_field/RESULT.md` | cae7730220 | ec2808601c582734 | The models |
| ARA4 | `closure_2026_12_03/ARA4_modified_inertia/RESULT.md` | d1c044f7d6 | 2bf1e3c1d8aabfcb | ARA4 result — the modified-inertia family on the bare law |
| ARA5 | `closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md` | 05f74cbda8 | a0dcbe5e655be0ee | ARA5 result: which separation-dependence the DR4 wide binaries allow (POST HOC, information only) |
| ARA6 | `closure_2026_12_03/ARA6_form_b_screen_moved/RESULT.md` | 6b19a2bec5 | fa0f4892a03b38dd | ARA6 result: moving the registered screen length does not fit DR4 and keep the Solar System and globular clusters |
| AST1 | `closure_2026_12_03/AST1_astra_ideas_against_dr4/RESULT.md` | 154af786f4 | 875feb9d7086aac3 | AST1 result: Astra's ideas against the Gaia DR4 wide-binary result |
| ASX1 | `closure_2026_12_03/ASX1_angle_vs_au_excess/RESULT.md` | ba7a311a06 | a9b124fb46c82861 | ASX1 result: the DR4 wide-binary excess against angle, AU and star properties |
| AZT1 | `closure_2026_12_03/AZT1_a0_of_z_consistency/RESULT.md` | 0614c766ec | 751872c4a7682a46 | AZT1 result: form B's a0 is constant; the evolving a0(z) is the law's, and no healthy action carries it |
| CRL1 | `closure_2026_12_03/CRL1_correlated_component_g11a/RESULT.md` | 512073be37 | bb26480afd13db96 | CRL1 result: G11a FAILS EVEN AT THE UPPER BOUND (canonical / alt) |
| DR4AN2 | `closure_2026_12_03/DR4AN2_direction_split_union/RESULT.md` | b3a7449b61 | d3e699e1851244f7 | DR4AN2 result: frame-consistent direction split on both Gaia DR4 samples |
| DR4BF1 | `closure_2026_12_03/DR4BF1_bright_versus_faint_pairs/RESULT.md` | 1739908c6d | 9041f916151902ac | DR4BF1 result: bright versus faint Gaia DR4 wide-binary pairs |
| DR4BT1 | `closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md` | ee5160c013 | 3f14934f334251ac | DR4BT1 result: does the DR4 wide-binary excess follow acceleration or astrometric quality? |
| DR4CP1 | `closure_2026_12_03/DR4CP1_clean_pairs_rise_test/RESULT.md` | 3f7eee355e | f7c082aaba11ef85 | DR4CP1 result: does the rise of the excess with separation survive in pairs with no contamination? |
| DR4CS1 | `closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md` | 395f188704 | 7d524432384987fb | DR4CS1 result: the 250-500 pc Gaia DR4 wide-binary shell |
| DR4CT1 | `closure_2026_12_03/DR4CT1_angular_contamination_map/RESULT.md` | ff87b6a69a | 61c76cc590a461d8 | DR4CT1 result: does the DR4 wide-binary excess follow angular separation or physical separation? |
| DR4EC1 | `closure_2026_12_03/DR4EC1_eccentricity_law_from_angles/RESULT.md` | 73270b55b8 | 935718197c10537e | DR4EC1 result: the eccentricity law measured from separation-velocity angles, and the excess r_b against it |
| DR4ERR1 | `closure_2026_12_03/DR4ERR1_error_calibration_and_the_rise/RESULT.md` | 07aebb7eab | 56ef7956d189ee53 | DR4ERR1 result: are the DR4 errors understated, and does that carry the far sample's rise? |
| DR4EST1 | `closure_2026_12_03/DR4EST1_estimator_anatomy/RESULT.md` | 49a981c022 | 215a77dd304a0d5a | DR4EST1 result: the anatomy of the two wide-binary estimators, gamma-hat and r_b |
| DR4FR1 | `closure_2026_12_03/DR4FR1_magnitude_frame_term/RESULT.md` | 7dd295ed55 | 84dfc7c1f3714598 | DR4FR1 result: is there a magnitude-dependent proper-motion frame term in the Gaia DR4 wide-binary pairs? |
| DR4HC1 | `closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md` | cf0c0456fb | f603eca6a893b534 | DR4HC1 result: does the DR4 wide-binary excess behave like contamination by unseen close companions? |
| DR4HIS2 | `closure_2026_12_03/DR4HIS2_every_prediction_on_new_data/RESULT.md` | 5a178e0094 | b9bd46570296254b | DR4HIS2 result: every wide-binary prediction of the record, on every DR4 measurement now available |
| DR4JM1 | `closure_2026_12_03/DR4JM1_joint_boost_companion_model/RESULT.md` | e62bc6c36a | 17cb86b83ed9ee3f | DR4JM1 result: one per-pair model with a flat scale, an eccentricity law, hidden companions free per RUWE tercile and a gravity boost common to all... |
| DR4KN1 | `closure_2026_12_03/DR4KN1_mass_scaling_of_the_rise/RESULT.md` | 1c7e074837 | 9812263d08478b92 | DR4KN1 result: does the excess scale with acceleration (G M / s^2) or with orbital speed squared (G M / s)? |
| DR4MJ1 | `closure_2026_12_03/DR4MJ1_milky_way_joint_odds/RESULT.md` | 9e8882a4aa | 4d70476af303b5d7 | DR4MJ1 RESULT: joint odds, form B against LCDM's halo predicted in advance, four Gaia DR4 Milky Way probes |
| DR4ML1 | `closure_2026_12_03/DR4ML1_mass_scale_self_calibration/RESULT.md` | 52f3b58168 | ae5411219f5235ef | DR4ML1 result: a mass scale by mass class, self-calibrated on close pairs |
| DR4NF1 | `closure_2026_12_03/DR4NF1_near_far_split/RESULT.md` | 4ffe6c2f7e | 9349fe216c9ae682 | DR4NF1 result: the DR4CS1 shell's near and far halves |
| DR4NZ1 | `closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md` | a929e6f3fd | 637374d802814a17 | DR4NZ1 result: how much of the DR4 wide-binary excess is Gaia measurement noise? |
| DR4OF1 | `closure_2026_12_03/DR4OF1_flat_offset_anatomy/RESULT.md` | d7851097db | 1eb5ad22cb8138cf | DR4OF1 result: anatomy of the flat DR4 wide-binary velocity offset |
| DR4PMA1 | `closure_2026_12_03/DR4PMA1_motion_change_companion_test/RESULT.md` | 89980463ec | 001f96dc67c2a7e5 | DR4PMA1 result: does the DR4 wide-binary excess follow the change of proper motion between Gaia DR3 and DR4? |
| DR4PZ1 | `closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/RESULT.md` | da0a938419 | 090e9c5dce739a19 | DR4PZ1 result: the DR4 parallax zero point propagated through the real wide-binary samples U and V |
| DR4RC1 | `closure_2026_12_03/DR4RC1_chance_alignments_and_the_rise/RESULT.md` | b3926b8d7f | 7dc2a75be60aad84 | DR4RC1 result: do residual chance alignments carry the far sample's rise of the excess? |
| DR4RV1 | `closure_2026_12_03/DR4RV1_radial_velocity_offset_check/RESULT.md` | 418e86a96d | ea6fc080cc998243 | DR4RV1 result: NO POWER (twin TW3 failed) in all three pools |
| DR4SC1 | `closure_2026_12_03/DR4SC1_between_sample_scatter/RESULT.md` | 400a70fe50 | 5503981870208ae2 | DR4SC1 result: why gamma-hat scatters between sub-samples |
| DR4SR1 | `closure_2026_12_03/DR4SR1_slight_rise_templates/RESULT.md` | aad798c07e | 27f15f78eafb8893 | DR4SR1 result: rise-with-separation shapes on top of a free baseline |
| DR4SX1 | `closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md` | 99d19911ec | 1f17244144c1f10d | DR4SX1 result: the DR4 excess r_b outside the registered 2-30 kAU window |
| DR4TGT1 | `closure_2026_12_03/DR4TGT1_companion_screen_targets/RESULT.md` | a7df97cf4f | c4c8bcaf6a576884 | DR4TGT1 result: a companion-screening target list for clean, bright Gaia DR4 wide binaries |
| DR4TR1 | `closure_2026_12_03/DR4TR1_hidden_triples_forward_model/RESULT.md` | 40baa2653a | 3f0eb04bb9f484eb | DR4TR1 result: can ordinary unresolved inner binaries, with Newtonian gravity, reproduce the DR4 wide-binary excess? |
| DR4TS1 | `closure_2026_12_03/DR4TS1_third_shell_forecast/RESULT.md` | 407322dfbd | 696a741f10710854 | DR4TS1 power forecast: a third Gaia DR4 wide-binary distance shell beyond 500 pc |
| DR4UG1 | `closure_2026_12_03/DR4UG1_combined_gamma_empirical_error/RESULT.md` | f0ddbace87 | 959577c6fef1cc5c | DR4UG1 result: one combined gamma from all Gaia DR4 pairs, with an empirical error |
| DR4UX1 | `closure_2026_12_03/DR4UX1_union_rise_with_separation/RESULT.md` | 53a523200c | 455bc2e029e9d51e | DR4UX1 result: does the excess r_b rise with separation? The 250 pc sample, the 250-500 pc shell, and both combined |
| DR4UX2 | `closure_2026_12_03/DR4UX2_far_pool_30_100_kau/RESULT.md` | 3b908b73d8 | dfaf3eb6a3ec266f | DR4UX2 result: the far pool (30-100 kAU) with the chance-alignment cut, shell V and 250 pc sample U |
| DR4VAR1 | `closure_2026_12_03/DR4VAR1_registered_reported_variants/RESULT.md` | eda4a15d68 | 82b2fee47e7698c6 | DR4VAR1 result: the registration's reported sample variants on Gaia DR4 |
| DR4ZX1 | `closure_2026_12_03/DR4ZX1_rise_versus_contamination_level/RESULT.md` | dad05ac190 | 6e9fd09fb8c6cb8e | DR4ZX1 result: does the rise of the excess go to zero together with its level as the stars get cleaner? |
| DR5F1 | `closure_2026_12_03/DR5F1_dr5_forecast_and_design/RESULT.md` | 6cfc9dac3d | 7d3cb2a77ee328f6 | DR5F1 result: what can Gaia DR5 do for the rise test in clean pairs? |
| ESC1 | `closure_2026_12_03/ESC1_local_escape_speed_design/RESULT.md` | 062fecc616 | 7a1eccb2abbeeb5f | ESC1 RESULT: the Milky Way escape speed, form B against LambdaCDM's own predicted halo (predictions and a design only) |
| FBR1 | `closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md` | e5a27bfff3 | 62d3b0e94a6c5644 | FBR1 RESULT: form B's open gate rows at the adopted stiffness P9, with rule 6 |
| FTG1 | `closure_2026_12_03/FTG1_footing_comparison_across_record/RESULT.md` | 6fca4ca7b7 | 9be6e7a4ea7c473d | FTG1 RESULT: which footing sits nearer the data across the record, at kappa = 1/2 |
| GFC1 | `closure_2026_12_03/GFC1_globular_field_contrast/RESULT.md` | a8080beeca | 70331302bddd0079 | GFC1 result: globular-cluster outer dispersion excess against the Galactic field strength |
| ISO1 | `closure_2026_12_03/ISO1_g11a_isolation_selection/RESULT.md` | f9fbfb427d | a35750cafde8807f | ISO1 — RESULT: G11a with the model's inputs conditioned on B21's isolation selection |
| JSS1 | `closure_2026_12_03/JSS1_joint_ingredient_screen/RESULT.md` | c2bf1df6d8 | ff2ab71c3e4baa42 | JSS1 RESULT: one-ingredient extensions of form B's action for the joint, at P9 |
| KAV1 | `closure_2026_12_03/KAV1_action_vacuum_energy/RESULT.md` | 8bb0e12d49 | 4729fa48d092a508 | KAV1 result: ACTION SUPPLIES NO RULE |
| KME1 | `closure_2026_12_03/KME1_premise_mutation_engine/RESULT.md` | cca0c5a46e | ad2e2f4a56b94bcc | KME1 RESULT: a mutation engine on premise A |
| KSI1 | `closure_2026_12_03/KSI1_kids_spectroscopic_isolation/RESULT.md` | c3bccb9fee | 02be81615b9b7246 | KSI1 result: NO VERDICT (frozen) / NO POWER (would-be word), both footings |
| KSI2 | `closure_2026_12_03/KSI2_where_the_gap_lives/RESULT.md` | 39ba4d3987 | c85deedf4cd3ad92 | KSI2 result: the 0.5-1.1 Mpc gap is THE SAME IN BOTH HALVES of every split (canonical / alt) |
| KSY1 | `closure_2026_12_03/KSY1_kids_outer_systematics/RESULT.md` | 8499183abb | 1e5c2ffb7b80cdf5 | KSY1 result: the 0.5-1.1 Mpc gap closes around host-free lenses (canonical / alt) |
| KVR1 | `closure_2026_12_03/KVR1_vacuum_energy_rules/RESULT.md` | 9b038e58ca | e844ed04917654fb | KVR1 RESULT: independent physical rules for the vacuum energy, and the kappa each implies |
| L189Z1 | `closure_2026_12_03/L189Z1_highz_btfr_zero_point/RESULT.md` | 78217ef521 | 7cf282117e761e3d | L189Z1 RESULT: form B's own BTFR zero point at z = 2.0 to 2.5 |
| MWD1 | `closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md` | efef4dd3dc | 334239295e83dd54 | MWD1 RESULT: Gaia DR4 does not decide the Milky Way between form B and the predicted halo with design B; the distance scale beyond about 13 kpc is ... |
| OORT1 | `closure_2026_12_03/OORT1_oort_cloud_efe_test/RESULT.md` | 13018fc070 | f7456848bcb1132e | OORT1 result: the Oort-cloud external-field test on new-comet aphelia |
| OORT3D | `closure_2026_12_03/OORT3D_comet_selection_design/RESULT.md` | 89b8c9b4e1 | bfb78de461041a25 | OORT3D result: a handle on disk for discovery selection versus tidal memory? |
| OORT4 | `closure_2026_12_03/OORT4_first_observation_selection_test/RESULT.md` | 38f396134e | d19dac2942ea9bcf | OORT4 result: comet positions at first observation (handle H2) |
| OSK1 | `closure_2026_12_03/OSK1_outskirts_one_parameter/RESULT.md` | 994bed817a | f33e655cf28bf196 | OSK1 result: ONE NUMBER CANNOT FIT KIDS (canonical / alt) |
| RTG10 | `closure_2026_12_03/RTG10_red_team_g10_rows/RESULT.md` | c5e13cc266 | ddbf2aa50eaa3607 | RTG10 RESULT (2026-12-03): red team of the source-data assumptions behind form B's failing G10 rows |
| RTG13 | `closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md` | 44a4a13245 | e247931a34db8bd7 | RTG13_red_team_cluster_shear: FAILS / FAILS (canonical / alt) |
| STF1 | `closure_2026_12_03/STF1_stiffness_point_repair/RESULT.md` | 26217ef873 | f7e78b8ec3e7bc3f | STF1 RESULT: can form B's adopted stiffness point be repaired? |
| STF2 | `closure_2026_12_03/STF2_stiffness_head_to_head/RESULT.md` | 85268a7e18 | d6a6f547843e7ace | STF2 RESULT: form B's two stiffness points, head to head |
| TAE1 | `closure_2026_12_03/TAE1_turnaround_edge_g11a/RESULT.md` | 9d310f9d8c | 08afb13dc8663a79 | TAE1 result: G11a FAILS WITH ANY EDGE (canonical / alt), under departure D1 |
| WMC1 | `closure_2026_12_03/WMC1_wide_binary_mass_calibration/RESULT.md` | 1244d0a30d | 059fb317d167d62e | WMC1 result: DR4's own mass calibration against the low-mass wide-binary excess |
| BL2D1 | `closure_2026_12_04/BL2D1_blend_nonspherical_switch_crossing/RESULT.md` | b164c46ab6 | 3e6612c54c7f0d07 | BL2D1 result: NOT DECIDED (KNOWN ANSWER FAILED: T0, the first J <= 0 event, in the window after the J <= 1/2 event) |
| BL2D2 | `closure_2026_12_04/BL2D2_angular_growth_artefact_or_continuum/RESULT.md` | 550679f568 | a864bcb25f7e5f63 | BL2D2 result: NOT DECIDED (route A's twin did not bite in the frozen window; route B: no stabiliser of the frozen family passed its coefficient rule) |
| DR4FA1 | `closure_2026_12_04/DR4FA1_faintness_or_acceleration/RESULT.md` | c28e1a411a | 9db34001ee8b7e93 | DR4FA1 result: does the faint-companion excess follow the fainter star's magnitude or the pair's acceleration? |
| DR4FA2 | `closure_2026_12_04/DR4FA2_near_far_difference_replication/RESULT.md` | bd01ff5ac5 | a462835350102b72 | DR4FA2 result: DR4FA1's near-far difference D_UV, replicated and stress-tested |
| DR4PG1 | `closure_2026_12_04/DR4PG1_most_precise_gamma/RESULT.md` | 96d77fe33f | d930bef1a7d18430 | DR4PG1 result: the most precise gamma the Gaia DR4 pairs on disk allow, and why it gets no word |
| DR4PG2 | `closure_2026_12_04/DR4PG2_per_pair_companion_likelihood/RESULT.md` | 5929acfd1b | 936fd1046052a2fb | DR4PG2 result: a per-pair companion likelihood from DR4TR1's forward model |
| DR4RS1 | `closure_2026_12_04/DR4RS1_what_the_chance_rung_selects/RESULT.md` | 1568de2aaa | 8672ee010e303585 | DR4RS1 result: what the chance rung R < 0.0001 selects among wide-pool pairs |
| DR4TD1 | `closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md` | 37d44fadf7 | 4aff4615e31650c9 | DR4TD1 result: does the ordinary-companion model predict the distance climb, and what is left at zero distance? |
| DR4TD2 | `closure_2026_12_04/DR4TD2_matched_distance_profile/RESULT.md` | 12098d9b15 | 78dfa20ec978f177 | DR4TD2 result: the Gaia DR4 wide-binary distance profile and its zero-distance limit at one common cell mix |
| G9P1 | `closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md` | 540dc64060 | e8998ef51406e4c7 | G9P1 RESULT: G9 stays CERTIFIED UNDER STATED HYPOTHESES. h2 REMOVED IN A STATED SETTING (alpha1 = alpha2 = 0 derived directly at beta = 0, residual... |
| GFC2 | `closure_2026_12_04/GFC2_globular_field_contrast_refrozen/RESULT.md` | af14b19ba7 | 573da88e0b80298f | GFC2 result: globular-cluster outer dispersion excess against the Galactic field, re-frozen |
| GTL1 | `closure_2026_12_04/GTL1_gate_table_in_lean/RESULT.md` | eaed892754 | 92ac1016170e4897 | GTL1 RESULT: form B's gate table in Lean. 19 of 36 rows per footing certified, 17 not arithmetic, 0 mismatches; 6 of the 9 PASSES gates carry a cer... |
| GTL2 | `closure_2026_12_04/GTL2_uncertified_passing_gates/RESULT.md` | 647177aa74 | a00ce6b548ab426f | GTL2 RESULT: G5 CERTIFIED (record's scope), G9 alpha1 CERTIFIED, G14 PARTLY CERTIFIED, G7 NOT A MATHEMATICAL ROW; 7 of form B's 9 PASSES gates now ... |
| GTL3 | `closure_2026_12_04/GTL3_every_passing_row_in_lean/RESULT.md` | 5c27df068b | eb686de3673f7066 | GTL3 RESULT: form B's PASSES rows after the G8 decision. Per footing, 17 PASSES rows and sub-rows: 14 carry a certificate (9 CERTIFIED, 1 aggregati... |
| GTL4 | `closure_2026_12_04/GTL4_every_failing_row_in_lean/RESULT.md` | 9f4e582ee7 | ac28fffe0599e317 | GTL4 RESULT: every FAILS and NOT DECIDED row of form B's gate table, in Lean. 9 of 10 rows (canonical) and 10 of 11 (alt) carry a certificate with ... |
| H2N1 | `closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/RESULT.md` | 84022c4c5f | cc6c30a930df6e1f | H2N1 RESULT: G8b (H2) step 2, the Pi^6 blend's non-radial test, at P9 and at mu_K = 0 |
| H2N2 | `closure_2026_12_04/H2N2_h2_step2_analytic_bound/RESULT.md` | 6d581a8491 | 10d0c0f95cd4edae | H2N2 RESULT: G8b (H2) step 2 by an analytic lower bound on the gradient operator, at P9 and at mu_K = 0 |
| H2N4 | `closure_2026_12_04/H2N4_h2_bound_in_lean/RESULT.md` | ed199fa3ca | 6812cdda046b7923 | H2N4 RESULT: the operator step of G8b (H2) in Lean |
| H2N5 | `closure_2026_12_04/H2N5_g8b_chain_certificate/RESULT.md` | 895076942f | 2789873b164c08d4 | H2N5 RESULT: the chain certificate of G8b (H2) |
| HFG1 | `closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md` | 8e3fb67737 | 0f2f0c1c367dc5da | HFG1 result: G11a FAILS around host-free lenses even with the measurement's own errors; isolation has converged |
| HSG1 | `closure_2026_12_04/HSG1_hosted_systems_under_frame_convention/RESULT.md` | 997c7d4921 | 2fe1f2e651238179 | HSG1 RESULT: no hosted row's word would change under the PROPOSED frame convention at the primary settings; one is FRAGILE (row 37, canonical), and... |
| JDB1 | `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md` | c9c273a42b | 4c5f8b7272a3c74e | JDB1 RESULT: what form B's dust band at P9 predicts, and whether any measurement sees it |
| KFR1 | `closure_2026_12_04/KFR1_khronon_rest_frame_at_the_sun/RESULT.md` | 1e6266d1ed | 08960c0a141c66f8 | KFR1 RESULT: the action does not put the Sun at rest in its own clock. At the planets the Sun moves through its host's clock; which host frame that... |
| KLP1 | `closure_2026_12_04/KLP1_kernel_linear_programme/RESULT.md` | 4e0b024306 | 2f776293c9f68da1 | KLP1 -- the kernel linear programme: RESULT |
| KLP2 | `closure_2026_12_04/KLP2_survivor_audit/RESULT.md` | c882f4a9e4 | af9e440f20102f85 | KLP2 -- audit of KLP1's survivor kernels: RESULT |
| KSC1 | `closure_2026_12_04/KSC1_khronon_strong_coupling_scale/RESULT.md` | 51850ce84f | 1aef57fed5d1ccf2 | KSC1 RESULT: the strong-coupling scale of v3s's khronon scalar |
| MSC1 | `closure_2026_12_04/MSC1_moving_sun_inner_core_at_p9/RESULT.md` | 5d906d0f8e | 99a5eb91b8ce7326 | MSC1 RESULT: the moving Sun's inner core at P9. Frozen words: NOT DECIDED (KNOWN ANSWER FAILED) everywhere. The core's l >= 2 part stays 1e2 to 1e7... |
| MVS1 | `closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md` | 7d05041a8f | c01c4bc9efd92b2f | MVS1 RESULT: which passing rows rest on a static solution, and does the answer change for a moving source at P9 |
| MWK1 | `closure_2026_12_04/MWK1_kernel_census_and_milky_way_regrade/RESULT.md` | 16fdeda4fb | 149c039513c52fcd | MWK1 RESULT: which kernel each of form B's gate rows used, and the Gaia DR4 Milky Way rows re-graded with form B's own law |
| MWR1 | `closure_2026_12_04/MWR1_milky_way_rar_from_dr4/RESULT.md` | 38e43279fa | 58348a02f04a1e1a | MWR1 RESULT: the Milky Way as a radial acceleration relation from the self-built Gaia DR4 curve |
| QAC2 | `closure_2026_12_04/QAC2_where_the_glide_excess_lives/RESULT.md` | 54955d3d7d | a3e536f3708d0141 | QAC2 RESULT: where does the excess of the DR4 quasar glide live? |
| AFS1 | `closure_2026_12_05/AFS1_symbolic_search_across_gates/RESULT.md` | 1964f139ca | 833bedf11c45f43d | AFS1 result: NO HIT IN THIS GRAMMAR. Nothing any engine found does better than scrambled data at the same complexity |
| AFS2 | `closure_2026_12_05/AFS2_layout_law_held_out_read/RESULT.md` | 8986dad575 | 2f26430b023339e3 | AFS2 result: NO POWER. The held-out systems cannot test where AFS1's layout laws act |
| DF3D1 | `closure_2026_12_05/DF3D1_df2_df4_in_3d_efe/RESULT.md` | 67c7c92f73 | 3e0825c5b4b51a19 | DF3D1 result: with the external field solved natively, static form B does not host DF2 or DF4, at any distance the literature allows |
| DOF1 | `closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md` | 9e6eec3c6c | d94c8f3cb7c746b4 | DOF1 RESULT: constraint structure and degrees of freedom of form B (2026-12-05) |
| DR4FM1 | `closure_2026_12_05/DR4FM1_companion_model_fit_in_the_newtonian_window/RESULT.md` | adec9c89ca | 2416b695c147bf24 | DR4FM1 result: the companion model calibrated in the Newtonian window does not describe the window, and the chain fails its own mock calibration |
| DR4LA1 | `closure_2026_12_05/DR4LA1_lcdm_assumptions_in_dr4_papers/RESULT.md` | 1ac71abe30 | f7886529d0fdfca8 | DR4LA1 RESULT: LCDM and dynamical assumptions inside published Gaia DR4 numbers |
| DR4PG3 | `closure_2026_12_05/DR4PG3_planted_density_template/RESULT.md` | b9e85dbb3a | aa4b9f30b13c0eb9 | DR4PG3 result: per-pair planted densities on a grid in A, in DR4PG2's companion likelihood |
| DR4PG4 | `closure_2026_12_05/DR4PG4_per_pair_gamma_with_faults_fixed/RESULT.md` | c3d037773e | 01055f34210975f8 | DR4PG4 result: DR4PG3's per-pair estimator with its two named faults fixed |
| DR4PG5 | `closure_2026_12_05/DR4PG5_node_table_scaling_test/RESULT.md` | 9424e4f836 | 4295e2420b704cb2 | DR4PG5 result: does the slight-boost template's planted-sky bias keep falling with more node skies? |
| DR4RVV1 | `closure_2026_12_05/DR4RVV1_epoch_rv_stability_veto_prereg/RESULT.md` | 77cfaa3f9e | 5435c2abb404dc43 | DR4RVV1 result: pre-registration of the multi-epoch RV stability veto, and its forecast |
| DR4RW1 | `closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4/RESULT.md` | 30dff19a04 | 484366c192ef84a0 | DR4RW1 RESULT: a velocity-free RUWE model recalibrated on DR4 |
| DR4TIA1 | `closure_2026_12_05/DR4TIA1_blind_triple_injection_audit/RESULT.md` | 4586396cd2 | e4660bd0ad119c07 | DR4TIA1 result: hidden companions injected into Newtonian DR4 skies and run through the registered pipeline |
| DR4TIA2 | `closure_2026_12_05/DR4TIA2_velocity_free_companion_fit_then_blind_gamma/RESULT.md` | c3d3b37961 | 191596f8ea828e08 | DR4TIA2 result: companions fitted without pair velocities, then (not) a blind gamma-hat |
| DR4TS1 | `closure_2026_12_05/DR4TS1_companion_fingerprint_splits/RESULT.md` | 9ccbf0029c | 93bcbc5b91cdbb85 | DR4TS1 result: companion fingerprints inside the DR4 wide-binary pipeline (eight split tests) |
| DR4TS2 | `closure_2026_12_05/DR4TS2_dynamical_signature_splits/RESULT.md` | 1165d1220d | 7cd621069fdf25d1 | DR4TS2 result: dynamical signatures that could split a gravity boost from hidden companions |
| DR4TS3 | `closure_2026_12_05/DR4TS3_edge_with_measured_eccentricities/RESULT.md` | 63954d74fa | ef27c3ff2100b686 | DR4TS3 result: the escape-speed edge with measured eccentricity laws |
| EFT1 | `closure_2026_12_05/EFT1_external_field_versus_tides_on_sparc/RESULT.md` | 7b9da9ecfc | 0c7f30a267c658c2 | EFT1 RESULT: outer SPARC curves against the uniform external field and a tidal proxy: NO POWER on the primary test, both footings |
| EFT2 | `closure_2026_12_05/EFT2_sparc_efe_vs_tides_pipeline/RESULT.md` | 17c920a90b | d1fc57773bc40928 | EFT2 RESULT: the pasted external-field-versus-tides pipeline on SPARC: UNDECIDED (collinearity) on every footing |
| FCG1 | `closure_2026_12_05/FCG1_frame_convention_sparc_group_members/RESULT.md` | 451613e976 | e55ad1f6e4654bd0 | FCG1 RESULT: the PROPOSED frame convention against the 45 SPARC group members, on the record's exact G10a grader |
| FMC1 | `closure_2026_12_05/FMC1_form_c_first_build/RESULT.md` | 006ec0baa5 | 2f84c0e5485439c5 | FMC1 result: form C's first build. NO VERDICT as frozen (a check could not be met as designed); under D1, the core idea clears form B's energy wall... |
| FMC2 | `closure_2026_12_05/FMC2_law_clock_on_the_web/RESULT.md` | b84d7cbce6 | aea3f742d36b9aeb | FMC2 result: form C version 0's law-clock is geodesic on the linear web, and for the same reason the law never switches on. Form C v0 fails at the ... |
| FMC3 | `closure_2026_12_05/FMC3_form_c_phantom_charge_compensation/RESULT.md` | 6793d8ad42 | 3cea9d05fafc7e56 | FMC3 result: form C's law-clock does not keep its phantom charge away from the law. W1 reads NOT BYPASSED: the compensation cuts the law inside 3 M... |
| FMC4 | `closure_2026_12_05/FMC4_law_on_a_constraint_defined_clock/RESULT.md` | a4d7d8408d | 93549c99ceff5384 | FMC4 result: the law on a cuscuton clock. Frozen word NO VERDICT (the second route misses its line, D2); the would-be word is EMPTY at Q1: the cusc... |
| FMC5 | `closure_2026_12_05/FMC5_keep_out_keys_health_and_hysteresis/RESULT.md` | 36bd03183e | 7b5e924f9aadf850 | FMC5 result (POST HOC, information only): the polarization key is healthy, fails the web line at FMC1's p_b, and in the hysteresis model every gala... |
| FMC6 | `closure_2026_12_05/FMC6_kids_line_for_form_c_layouts/RESULT.md` | 3f92025ac3 | 7d461e2cf2733e96 | FMC6 result: KiDS lensing around host-free lenses admits rule 6's own structure and near copies of it: the law inside R_3, the cold reference from ... |
| G9H1 | `closure_2026_12_05/G9H1_strong_field_sensitivity/RESULT.md` | b4c21838d2 | 438de1b48d26b9aa | G9H1 RESULT: h1 STANDS AS ASSUMED (as frozen: KA1's \|a\| check failed its 1e-8 line in both graded runs, 7.8e-7 then 1.11e-8). What the lane did c... |
| GTL5 | `closure_2026_12_05/GTL5_remaining_lean_gaps/RESULT.md` | 30443f2357 | 688478416bdf1d3a | GTL5 RESULT: GTL4's leftovers certified (row 36's NGC 147 and IC 1613; G11b row 13 on alt; the HUD sub-claim), and one checked index: per footing 1... |
| KDL1 | `closure_2026_12_05/KDL1_kappa_first_principles_long_form/RESULT.md` | 57f96cd095 | 7c1c45dd808422c9 | KDL1 RESULT: NONE: KAPPA STAYS FITTED |
| KESC1 | `closure_2026_12_05/KESC1_kappa_from_escape_speed_and_lmc/RESULT.md` | 0995f93f7e | e2db829a450d23e5 | KESC1 RESULT: kappa from the Milky Way's escape speed and from the LMC, a forecast. Neither beats the rotation curve |
| LCG1 | `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/RESULT.md` | fce7de0c04 | 7ff9fac84f8e9183 | LCG1 RESULT: LCDM on form B's sixteen gates |
| LCT1 | `closure_2026_12_05/LCT1_tests_that_split_the_law_from_lcdm/RESULT.md` | c466f60fe7 | 5468f05f52b84b57 | LCT1 RESULT: of ten tests said to split the law from LCDM, the record has worked nine; the one open and runnable on disk (RAR residuals) finds only... |
| MVG1 | `closure_2026_12_05/MVG1_hosted_rows_under_move/RESULT.md` | f9a5946fef | bb9ecdde4cb805e2 | MVG1 result: under CQ2 = MOVE the swept hosted dwarfs read as Newton on their stars, and rows 37 and 35 fail by over a dex |
| NIS1 | `closure_2026_12_05/NIS1_new_ingredient_for_lstar/RESULT.md` | fd6f116b12 | f1cc07072d599be3 | NIS1 result: no measured ingredient fixes L*; two ultralight quanta could relabel it |
| P5T1 | `closure_2026_12_05/P5T1_pal5_tail_asymmetry_forecast/RESULT.md` | 97429fd1f0 | ace548a2469a9b70 | P5T1 result: form B does not make Pal 5's two escape points measurably lopsided (stage 1 of the Pal 5 lane) |
| RMF1 | `closure_2026_12_05/RMF1_junction_conditions_and_moving_front/RESULT.md` | a295c25fe5 | 0ff0ad76c0bc6cea | RMF1 result: the junction conditions of form B's action, and the moving front |
| SHK1 | `closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/RESULT.md` | bbb0d2b5df | 1fcbce146b411d74 | SHK1 result: 1-D NOT CONVERGED in all six (row, closure) cells (no breakdown); 2-D NOT DECIDED (TWIN BLIND), with every graded configuration readin... |
| SHR1 | `closure_2026_12_05/SHR1_shock_ladders_resolved_and_biting_twins/RESULT.md` | 0e64bd57f9 | 6b8ea02abe411f49 | SHR1 result: 1-D NOT CONVERGED (m6 converges under both closures; the form rows' young-shock strength still drifts, and b0.4 A's edge shock breaks ... |
| SIV1 | `closure_2026_12_05/SIV1_scale_invariant_vacuum_on_the_gates/RESULT.md` | e082eeee33 | 6b1c0c576bb64811 | SIV1 RESULT: the scale-invariant vacuum (SIV) on the record's gates. DEAD AT item 3 (the Solar System) |
| SKA1 | `closure_2026_12_05/SKA1_sweep_key_blind_audit/RESULT.md` | 5fa87ecc49 | 875222b3b4a96511 | SKA1 result: the SKM2 sweep key fails its blind audit |
| SKM1 | `closure_2026_12_05/SKM1_sweep_key_mutation_search/RESULT.md` | cadb2530cd | b6e550030407bd75 | SKM1 result: no monomial sweep key separates DF2, DF4 and NGC 147 from the systems that keep the boost |
| SKM2 | `closure_2026_12_05/SKM2_sweep_key_tides_environment/RESULT.md` | b6eecfbf9b | 5183e82ca68fb7e7 | SKM2 result: "tidally disturbed AND high gpar" separates the swept systems; it is a candidate, not blind, and the first out-of-sample case leans ag... |
| X14B | `closure_2026_12_05/X14B_fold_completions_clebsch_solid_vector/RESULT.md` | 79d98dbd2c | ed7e19c986520c35 | X14B RESULT: every pasted fold completion FAILS in the form graded (2026-12-05) |
| XF2 | `closure_2026_12_05/XF2_moving_disc_own_clock/RESULT.md` | 1d66b1d459 | ce87bd33fecc612e | XF2 RESULT: a SPARC-mass disc arriving with its own standing clock, moving through its host's clock: NOT DECIDED |
| DR4PG6 | `closure_2026_12_06/DR4PG6_bare_law_cells_large_tables_and_companion_density/RESULT.md` | 9db1dce1f6 | 43bd566b2b89f72a | DR4PG6 result: bare-law cells with large tables and planted companion densities |
| HOLD1 | `closure_2026_12_06/HOLD1_holding_mechanism_tie_a0_to_lambda/RESULT.md` | 5aec09fa8e | e2685545713761a2 | HOLD1 RESULT: NONE: KAPPA STAYS FITTED |
| KLN1 | `closure_2026_12_06/KLN1_kappa_chain_in_lean_one_postulate/RESULT.md` | 754863c048 | 4023c113537f08d5 | KLN1 RESULT |
| OCT1 | `closure_2026_12_06/OCT1_octonionic_structure_on_form_b_fields/RESULT.md` | 9702368b00 | 45071b200d32c6e1 | OCT1 RESULT: NONE: KAPPA STAYS FITTED AND G0 STAYS FAILS |
| TKB1 | `closure_2026_12_06/TKB1_two_d_screen_loop_factor/RESULT.md` | d344cf3b1a | 59762c23b939641d | TKB1 RESULT: NONE: KAPPA STAYS FITTED |
| A0ZB3 | `closure_2026_12_07/A0ZB3_a0z_on_halo_free_baryons/RESULT.md` | 3514d69957 | 9fc72345626f9599 | A0ZB3 RESULT: A0ZB1's a0(z) branches on halo-free baryons, slope and level (2026-12-07) |
| A0ZB4 | `closure_2026_12_07/A0ZB4_level_gap_diagnostic_split/RESULT.md` | d92a69fe3b | b50ccb4fc5c660ee | A0ZB4 RESULT: A0ZB3's level gap, split by pressure support and by baryon-mass shape (2026-12-07) |
| AOC1 | `closure_2026_12_07/AOC1_a0_out_of_a_calculation/RESULT.md` | c38b0d957f | 6d8373271fb3bfc5 | AOC1 RESULT: one-ingredient changes that would make a0 come out of a calculation |
| AOC2 | `closure_2026_12_07/AOC2_horizon_boundary_on_a_regular_foliation/RESULT.md` | 16e5592bb4 | 266e46ff6762c87c |  |
| BEO1 | `closure_2026_12_07/BEO1_occupation_number_reading/RESULT.md` | 1f12633e83 | d62887dd00e97328 | BEO1 RESULT: reading the law's boost as an occupation number of field modes, and the fugacity family |
| CAN1 | `closure_2026_12_07/CAN1_candidate_covariant_action/RESULT.md` | 239e2482e5 | b0864ab4a3991ca5 | CAN1 RESULT: the candidate covariant action S[g, Phi], graded as one action |
| CAN2 | `closure_2026_12_07/CAN2_pi_ratio_screen/RESULT.md` | 2bb803f895 | 1899eee413ffb83d | CAN2 RESULT: the Pi-ratio screen (Neon's c_T-safe replacement for form B's blend) |
| CAP1 | `closure_2026_12_07/CAP1_what_produces_the_cap/RESULT.md` | f675c58e5e | f70927498fb7f980 | CAP1 RESULT: SHAPE CLASS FOUND, a0 INPUT. Hard exclusion driven linearly by the size of the total field gives the cap exactly; it does not say what... |
| DR4RVV2 | `closure_2026_12_07/DR4RVV2_revised_epoch_rv_veto_prereg/RESULT.md` | d8078d5fae | 8319a5e3a54768ad | DR4RVV2 result: NO WORD (the known-multiples control fails); the numbers are printed as information |
| EIM1 | `closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade/RESULT.md` | af1248996e | 206a75d74f0ffc46 | EIM1 RESULT: NOT EVALUABLE on both footings (the frozen gas-subtraction twin does not bite on row G + gas); as INFORMATION, both graded rows read b... |
| EIM2 | `closure_2026_12_07/EIM2_elliptical_outer_radii_data_reach/RESULT.md` | 8268189dd2 | 12f0fa91dd47a374 | EIM2 RESULT: the 8 Re points are MEASURED (6 of 7 galaxies, both readings); NGC 4649's 8 Re point sits just past the end of its data |
| EIM3 | `closure_2026_12_07/EIM3_elliptical_other_xray_masses/RESULT.md` | 053176a2ac | a7e1742395027434 | EIM3 RESULT: REPRODUCED. Other X-ray analyses give the same mass as Humphrey+2006 for the three carriers at 8 Re; the elliptical row's outward grow... |
| FPP2 | `closure_2026_12_07/FPP2_open_cells_O3_O6/RESULT.md` | 186c529563 | 597b05d9ceb483e5 | FPP2 RESULT: FPP1's open cells O3-O6, one word per representative |
| FQ1 | `closure_2026_12_07/FQ1_fq_route/RESULT.md` | 544b7ea7ef | 2176412d669898c5 | FQ1 RESULT: the f(Q) route (FPP2's surviving cell O5b) graded at items 1-5 |
| FTG2 | `closure_2026_12_07/FTG2_footing_retally/RESULT.md` | b4b3d08eda | be45ea5e1f153ecb | FTG2 RESULT: which footing sits nearer the data across the record, at kappa = 1/2 (FTG1 re-tallied, 2026-12-07) |
| GDS1 | `closure_2026_12_07/GDS1_gradient_dispersion_term/RESULT.md` | 72060f1adc | be195390f32da6e5 | GDS1 RESULT: Neon's gradient-of-expansion term on form B's clock is GRADIENT UNSTABLE at P9 (stage 2 FAILS; stages 3 not run) |
| HRC1 | `closure_2026_12_07/HRC1_hud_resolved_curves/RESULT.md` | 8613bec0dc | 0b0bbac9a6516983 | HRC1 RESULT (2026-12-07): resolved HI rotation speeds of gas-rich ultra-diffuse galaxies. Frozen word NOT EVALUABLE on both footings (tilt-safe n =... |
| INV1 | `closure_2026_12_07/INV1_residual_source_tomography/RESULT.md` | e3c66086ab | 311db73b53ed3098 | INV1 RESULT: (c) NEITHER on both footings. The residual has no common phase-space ceiling, and it is not proportional to the gas across ellipticals... |
| KO3 | `closure_2026_12_07/KO3_kids_row12_instrument_repair/RESULT.md` | 48a5ed5f4a | cfd8de859ddf3236 | KO3 RESULT: KO2's instrument repaired? Row 12 (KiDS by type) under form B |
| MAS1 | `closure_2026_12_07/MAS1_mass_arrangement_search/RESULT.md` | 1bab1d43ea | cc0d0e791bf3ab37 | MAS1 RESULT: how much extra acceleration can any arrangement of ordinary mass make under the unscreened law? |
| MAS2 | `closure_2026_12_07/MAS2_many_masses_and_nested_scales/RESULT.md` | 69b52a166e | 4be3b7d2497249fa | MAS2 RESULT: more masses, or structure nested across scales: does the extra acceleration grow? |
| MGMI1 | `closure_2026_12_07/MGMI1_mixed_gravity_inertia/RESULT.md` | 782ca25ac0 | 18374c93ed6fb883 | MGMI1 RESULT: the mixed MG-MI family has no lensing window beyond pure AQUAL; the KiDS lensing RAR rejects eta = 0.01 on both footings, so stage 3 ... |
| MWC1 | `closure_2026_12_07/MWC1_milky_way_census_bracket/RESULT.md` | 67ecde62ec | fe21333347cee7c0 | MWC1 RESULT: the Milky Way census bracket for G12 |
| MWH1 | `closure_2026_12_07/MWH1_halo_free_mw_census/RESULT.md` | f12f8d0e33 | 2279680229a2ed39 | MWH1 RESULT: one halo-free Milky Way stellar census, graded |
| MWK2 | `closure_2026_12_07/MWK2_census_corners_on_the_law/RESULT.md` | dea5289917 | 5b53e4b0dfcba05d | MWK2 RESULT: on form B's own law, no halo-free census corner of G12 moves |
| MWK3 | `closure_2026_12_07/MWK3_g12_along_disc_scale_length/RESULT.md` | 521b1eec7c | 0358dd4786f41bda | MWK3 RESULT: the rotation curve and the vertical rows want different discs, for form B and for the halo alike |
| MWS1 | `closure_2026_12_07/MWS1_milky_way_stellar_mass_census/RESULT.md` | 3784a52349 | bf3b0ab1add84d2f | MWS1 RESULT: the Milky Way rows on a halo-free stellar census |
| MWS2 | `closure_2026_12_07/MWS2_lian_profile_milky_way/RESULT.md` | 3cbbfd1abc | 3f411c6aa990fcbb | MWS2 RESULT: the Milky Way rows on Lian+2025's own stellar profile |
| NLW1 | `closure_2026_12_07/NLW1_nonlocal_woodard/RESULT.md` | 008670fb2b | 4d1f88b085d7391b | NLW1 RESULT: the Ricci-tensor nonlocal cell (Deffayet-Woodard, arXiv:2512.10513, JCAP 04 (2026) 081) at stage 1 |
| O6C1 | `closure_2026_12_07/O6C1_o6a_selfforce_convergence/RESULT.md` | ad8ea895e3 | 9597d8501e3e20e0 | O6C1 RESULT: FPP2's O6a all-space self-force, carried to convergence |
| ODS1 | `closure_2026_12_07/ODS1_outer_distance_scale/RESULT.md` | 5b185f55ce | f57a5b311de9278a | ODS1 RESULT: the outer distance scale is not what stops the Milky Way decision |
| PAL1 | `closure_2026_12_07/PAL1_outer_halo_globulars/RESULT.md` | 3dfe052207 | ffb3d6b08e5dd665 | PAL1 RESULT: Pal 4 and Pal 14 under form B, with law-field orbits, tides and motion (NGC 2419 control) |
| PSR1 | `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md` | 61b3371eaf | 78d2cb77ebd8cde9 | PSR1 RESULT: pulsar line-of-sight accelerations, the law's field against the predicted halo |
| RCR1 | `closure_2026_12_07/RCR1_rc100_raw_refit/RESULT.md` | 7140811447 | e0ec1a5fcd1a2548 | RCR1 RESULT: RC100 with halo-free baryons and the law, no NFW halo |
| RCZ1 | `closure_2026_12_07/RCZ1_rc100_constant_a0_test/RESULT.md` | 88d1ff6d88 | 34f5154c75b423cc | RCZ1 RESULT: RC100 read with constant a0 (p = 0) against a0 proportional to E(z) (p = 1) |
| RGE2 | `closure_2026_12_07/RGE2_g7_bound_on_the_band/RESULT.md` | 2edbb66888 | cc1c21147b5444b6 | RGE2 RESULT: scorecard row 40, RGE1's G7 bound re-graded on the right column |
| RGR1 | `closure_2026_12_07/RGR1_regulated_clock_fold/RESULT.md` | 13da374a6a | dc2bd714e2adb3e2 | RGR1 RESULT (full write-up: README.md) |
| RKZ2 | `closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/RESULT.md` | 18eaa5ab53 | f91c572bdbf884a3 | RKZ2 RESULT: form B's vertical bracket on halo-free baryons |
| RKZ3 | `closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md` | 3157ab0999 | 134a926d00be4f9d | RKZ3 RESULT: form B's vertical bracket at the settled local column |
| RSM1 | `closure_2026_12_07/RSM1_rigid_span_reading_of_the_law/RESULT.md` | 310f9a2b1a | cc18522d6ec97022 | RSM1 RESULT: the rigid-span (Rindler) reading of the law |
| SBC1 | `closure_2026_12_07/SBC1_smooth_convex_screen/RESULT.md` | 7e682e1f37 | 9da9cbeba60fecaf | SBC1 RESULT: a smooth (C-infinity) rational screen in place of form B's Pi^6 blend |
| SVO1 | `closure_2026_12_07/SVO1_second_variable_ordering/RESULT.md` | 2542081fa5 | 9b720f87ae9a6a42 | SVO1 RESULT: no listed second variable puts the class misses on one line; the frozen word is NOT EVALUABLE (control) |
| TTA1 | `closure_2026_12_07/TTA1_tidal_tail_asymmetry/RESULT.md` | 6704b61f63 | 85f47ac196f690f4 | TTA1 result: in form B's static field the tidal-tail asymmetry does not switch on across L*, and no prediction describes the open-cluster counts |
| VKZ2 | `closure_2026_12_07/VKZ2_public_hi_cubes_flaring/RESULT.md` | 3512df8ec9 | f27ed03adcb8d963 | VKZ2 RESULT (stage 1): GATE REACHED, exactly 5 AVAILABLE edge-on public HI cubes (4 HALOGAS + 1 Apertif DR1). Stage 2 CAN BE PROPOSED (not opened) |
| VKZ2 | `closure_2026_12_07/VKZ2_public_hi_cubes_flaring/RESULT_STAGE2.md` | dc3d63152e | 768964a794c33b43 | VKZ2 stage 2 RESULT: frozen word AQUAL PREFERRED on both footings (sample), every row flagged NEITHER DESCRIBES THE DATA |
| VKZ2 | `closure_2026_12_07/VKZ2_public_hi_cubes_flaring/RESULT_STAGE3.md` | f4bd35f7a8 | 8a3e29b85f10faa7 | VKZ2 stage 3 RESULT: frozen word DEPENDS ON THE DISPERSION CORRECTION on both footings. Stage 2's AQUAL PREFERRED survives only at the uncorrected ... |
| ARM1 | `closure_2026_12_08/ARM1_spiral_arm_number/RESULT.md` | e6d7ddc05a | ea8b04ca913e299e | ARM1 RESULT: spiral arm number under the law vs a dark halo |
| ARM2 | `closure_2026_12_08/ARM2_counted_arms_savchenko/RESULT.md` | 15b1412480 | ec2511a2fdc394f3 | ARM2 RESULT: do counted spiral arms follow the law's boost? |
| HHG1 | `closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/RESULT.md` | c90957c1d0 | 9ca04665a99bd05d | HHG1 result: no form-B-class screen at the wide-binary scale was found to keep the planets clean, and none is excluded at the gate level |
| P4R1 | `closure_2026_12_08/P4R1_pal4_robustness/RESULT.md` | 95a814004c | 6b91cfe343bd4526 | P4R1 RESULT: Pal 4's rejection of the unscreened law is NOT ROBUST (both footings) |
| RKZ4 | `closure_2026_12_08/RKZ4_vertical_force_radial_profile/RESULT.md` | b39feafff0 | 79a321cc49873d38 | RKZ4 RESULT: the radial profile of the Milky Way's vertical force at 1.1 kpc |
| RKZ5 | `closure_2026_12_08/RKZ5_disc_scale_length_from_kz_rows/RESULT.md` | b3fe6004c9 | b37e2d1928059705 | RKZ5 RESULT: the disc scale length each reading needs to fit the vertical-force rows |

### 9b. Path A (quarantined; `particle_path_a/`, decision 2026-11-30; not the framework's theory)

Word / headline = the file's first heading line, verbatim and truncated (FRZ1 assigns no word). Origin = the commit that first added the file on origin/main.

| lane | RESULT file | origin | sha256 (first 16) | word / headline (verbatim, truncated) |
|---|---|---|---|---|
| PA10 | `particle_path_a/PA10_self_interacting_grader_repair/RESULT.md` | e300d5bb48 | dff9396a4156e3fc | PA10 result: the DS grader repair did not pass its trust checks |
| PA11 | `particle_path_a/PA11_occupation_number_medium/RESULT.md` | 25696b1512 | d6ae9bdf3c41542b | PA11 result (target = the RAR fitting function 1/(1 - exp(-sqrt y)), which is NOT the record's law): no dark medium in the list gives its occupatio... |
| PA12 | `particle_path_a/PA12_self_interacting_grader_second_repair/RESULT.md` | b5e208a1e3 | 47080bb689f3e9d0 | PA12 result: the second DS grader repair fixed T2 (for DS2), T5 and the solver, but T6 still does not bite |
| PA13 | `particle_path_a/PA13_exothermic_two_state_medium/RESULT.md` | 0cd2a96e1b | 0941983d0cc9ea3f | PA13 result: cold-born two-state dark medium with exothermic down-scattering (kick depletion) |
| PA14 | `particle_path_a/PA14_medium_halo_formation/RESULT.md` | 0824937ab9 | 5031287c53ab5890 | PA14 result: dark-medium halos from the medium's own formation physics fail G* on SPARC half A |
| PA15 | `particle_path_a/PA15_exothermic_medium_gstar_regrade/RESULT.md` | 7af75260f6 | 4c36d390082fdf07 | PA15 result: PA13's exothermic two-state dark medium, re-graded with a converged grid and PA12's joint gate G* |
| PA16 | `particle_path_a/PA16_visible_glow_of_a_dark_medium/RESULT.md` | 6017a69078 | 8101e2cb804f0b4f | PA16 RESULT: a dark medium that passes through ordinary matter cannot glow visibly at today's bounds, but the halo's sodium-yellow window is only a... |
| PA17 | `particle_path_a/PA17_sodium_notch_closure/RESULT.md` | 58b24fa617 | 5a7c2ecdbe727f92 | PA17 RESULT (Stage 0): the sodium notch is CLOSED by a published bound; Stage 1 not needed |
| PA1 | `particle_path_a/PA1_phonon_sector_triage/RESULT.md` | 8a14a4d6bb | fbbb8a2b5d64cc46 | PA1 result: Neon's phonon sector does not give the a0 law, and lensing does not match dynamics. It FAILS at G1, G5 and G6 on both footings; G2, G3 ... |
| PA2 | `particle_path_a/PA2_local_phase_rule/RESULT.md` | 49d7c14cf2 | 7e70b29a1667aaa3 | PA2 result: NO SINGLE MASS on either footing. A local T < T_c(rho) rule cannot pass the ellipticals, X-COP and groups together |
| PA3 | `particle_path_a/PA3_two_phase_day_one_gates/RESULT.md` | 1c5057082c | 60bfe6fdb34362dd | PA3 result: NO RULE IN THIS FAMILY SORTS THEM, on both footings. X-COP is the wall: no layout of the two phases passes it |
| PA4 | `particle_path_a/PA4_vacuum_scale_coincidence/RESULT.md` | 37d997368c | 4319f55b8c211f53 | PA4 result: CONTRADICTED / CONTRADICTED. Setting the superfluid scale equal to the dark-energy scale reproduces none of the record's other numbers |
| PA5 | `particle_path_a/PA5_pauli_limited_fermion_medium/RESULT.md` | eab1774a4e | 7f61e031ce541524 | PA5 result: a light fermion dark medium limited only by the Pauli ceiling |
| PA6 | `particle_path_a/PA6_action_grammar_kill_cascade/RESULT.md` | 20339a84ae | d6c4e4522dd0e816 | PA6 result: a typed action grammar pushed through a tiered kill cascade |
| PA7 | `particle_path_a/PA7_forward_halo_compiler_sparc/RESULT.md` | 23ea1db49e | f9913a5152057463 | PA7 result: forward halo compiler for the dark medium, graded by the record's SPARC grader (half A) |
| PA8 | `particle_path_a/PA8_self_interacting_halo_regrade/RESULT.md` | c8cf815945 | c16df8ed204f1fd3 | PA8 result: self-interacting dark medium (DS) re-graded on SPARC half A with a shared D / DS path |
| PA9 | `particle_path_a/PA9_kinetic_polarization_kill_test/RESULT.md` | 1584a4d6bc | efeef23339399589 | PA9 RESULT: the simplest kinetic-polarization forms are KILLED on both footings; Part 1 is NOT EVALUABLE (control) |

Counts: 214 main-record RESULT files, 17 Path A RESULT files, at pin 15b1412480.

