# RHOC2 lane G16 — RESULT

**G16 — canonical: NEEDS DATA (D16, blind and independent); alt (critical density): NEEDS DATA (D16, blind and independent).**
On both footings a PASS also needs an equation of the record that fixes the round shape. That is the precondition of
option G16-P, which Carl adopted on 2026-12-09 (decision 12-09b). The equation is not on record. It is a theory
item: no datum and no decision supplies it. No PASS-AVAILABLE and no NO-GO on either footing. A route by decision
alone exists only post hoc (NEEDS DECISION, priced in §6). It would rewrite frozen lines in three places (`D09b:13` and
`PR:276-277`, plus DPS1's word-set rule) and give a pass that every model, Newton included, also gets.

**Card word (unchanged): NOT DECIDED / NOT DECIDED** (`README.md:30`; `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:913`; `closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md:56`).

Check: `g16_check.py` gives 0 FAIL (`g16_check.out:110`; 87/87 pins at `:5`). `G16_MUTATE=1` exits 1 with 9 planted
errors caught (`g16_check_MUTATE.out`). Every number below is recomputed from stored outputs: no field was rebuilt
and nothing was downloaded. No web page was read.

Abbreviations: `PR` = `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`; `A1` = its
`PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md`; `D09` / `D09b` = `closure_2026_12_08/CARLS_DECISION_2026-12-09_G16_KILL_NEEDS_A_SURVIVOR.md` /
`CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md`; `D07n` = `closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md`;
`RR` = `prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21_ROUND_READING.md`; `FC` = `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md`.

## 1. Can G16 pass at all under the frozen rules? (question 1)

**Under PRX1's §7(c) table as written: no, on either footing.** The table's G16 column holds only FAILS and NOT
DECIDED (`PR:269-273`, parsed at `g16_check.out:13`). Its header is `PR:267` "| bracket (all three readings) | predicted halo | G16, form B | like for like |".
`PR:275` says "A blind CONSISTENT for RM-v does not make G16 PASSES under this table."
Carl's survivor rule (`A1:28-29`, `D09:9`) only adds NOT DECIDED rows. `D09:18`: "This decision covers kills only."

**Correction to the brief: the G16-H / G16-P choice is not open.** `A1:32` (committed 2026-12-08 21:15) still says
"is still open.". Three minutes later Carl's decision 12-09b (09bcc0b94f, 21:18) settled it, `D09b:13`: "option G16-P. A blind pass may give PASSES only once an equation of the record fixes the round reading's shape and that shape is graded blind."
So a PASS route is admissible, gated by two conditions taken together:
1. **An equation of the record fixes one round shape.** None does:
   - `D07n:52` "No equation of the record produces a round reading."
   - `FC:538` "**QW7D_G16_SHAPE: G16-OPEN.** No unique round shape exists."
   - `FC:544` "one-equation statement is shown not to be an equation of the record."
   - `qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/REPORT.md:14` "every one of those conditions is a READING, not an equation of the record".
   - `closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md:33` "No equation on the record fixes the round shape, so PASSES cannot be reached under G16-P."
2. **That shape is graded blind on D16** (§4 below).

The check script runs every input combination through the frozen table plus the survivor rule. With no equation on
record the reachable words are {FAILS, SHARED FAIL; FAILS, FORM B ONLY; NOT DECIDED (three variants)}, and none is
PASSES (`g16_check.out:16`). Setting both G16-P conditions true gives PASSES; no other path does (`:17-19`).

**What "NOT DECIDED → PASSES" needs, both footings:** (a) the equation; (b) a D16 datum; (c) a grade of that one
shape, frozen per footing before a sealed look-up is opened (`PR:259-261`); (d) a written PASS line. On (d):
12-09b allows "a blind pass" but no PASS row was ever written. The only frozen pass-like statistic is `PR:263`
"CONSISTENT (p >= 0.05), EXCLUDED (p < 0.0027), else NEITHER." It must be fixed before D16 is opened, or any line
chosen afterwards is post hoc.

A note on DR4 decision 11-24b, which reads its vertical rows kill-only because "**Vertical rows: form B does not fix
them.**" (`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md:26`) and which "never read as
support for form B." (`:32`): an equation that fixes the shape removes that premise. G16-P, the later G16-specific
rule, is consistent with 11-24b.

## 2. Does today's round-reading decision, or Khoperskov et al.'s DR4 vertical profile, change G16? (question 2)

**Carl's decision of 2026-12-21 (`RR`, commit 65905cefaa, 14:14) changes nothing in G16's word or its rules, on either footing.**
- **Scope.** It covers CFG553's vertical rows only: `RR:3` "form B's prediction for the vertical Milky Way rows of CFG553 is the **round reading**", for P1, P3 and P4 (`RR:4-6`). It does not name G16, the pulsars, PRX1 §7 or the bracket of decision 12-07n.
- **Its own limits.** `RR:19` "MWB1's vertical kill bracket (the union of RM-v, RM-φ and PD) is unchanged."; `RR:32` "No other gate word moves."
- **Post hoc.** `RR:10` "**Made after the data were seen.**"; `RR:15` "It is a data-led choice of reading, not a blind prediction". So it is not the equation G16-P needs (`D09b:13`). It also names two shapes (RM-v and RM-φ), not one, and it makes no datum blind.
- **Its effect on G16's printed context (information).** G16's beside-lines are PSR1's exact-field FAILS (`PR:279`) and RKZ3's alt-only 4.1σ. Both concern the flattened reading that `RR:8` moves to information for CFG553's rows ("is no longer form B's local prediction"). They stay beside G16, because the decision is not extended to G16.
- **If it were extended to G16.** That would need a rule change: `PR:267` "bracket (all three readings)" would read the round readings only, and likewise 11-24b:28-31 and `D07n:41`. No word would reach PASS on data in hand:
  - DPS1's 24 pulsars stay NOT DECIDED by the survivor rule;
  - J1518+4904 alone stays NOT DECIDED (no PASS row);
  - RKZ3's round readings survive;
  - RKZ4's 43-row K_z(R) profile would read **FAILS, FORM B ONLY at E1 on both footings and at E2 on canonical** (`g16_check.out:46-52`). That profile is barred from D16 and is information only, but it is the only radial vertical-force profile in the record, and it excludes the round readings (`closure_2026_12_08/RKZ4_vertical_force_radial_profile/RESULT.md:31-32`).
- **Discrepancy with the brief.** The decision file does not mention the slow-bar 3.03σ. Its alt P3 row reads "2.3σ above: NO VERDICT" (`RR:28`). The 3.03σ is DR4LIT7's per-solution information: `deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/RESULT.md:78` "With the slow solution's own 68% interval the exclusion also holds on alt (3.03σ)."

**Khoperskov et al. (arXiv:2612.26826) is not D16 type (ii), and G16 was never frozen blind on it.**
- **Matching clauses.** It is a published DR4 dynamics analysis (`closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/FROZEN_CRITERIA.md:13` "arXiv:2612.26826, submitted 2026-12-16"). It uses DR4 astrometry and 48 million radial velocities (DR4LIT7 `VALUES.md:20-21`). It postdates PRX1.
- **Not a profile.** `PR:255` asks for "(ii) a vertical-force profile K_z(R, |z|) derived from" DR4 data. The paper gives one point per bar solution, at R_ref: `VALUES.md:49` "Σ1.1 [M⊙ pc−2]           64.5   61.5–67.0    68.0   65.4–70.5" and `:53` "Σ1.1 = Kz (1.1 kpc)/2πG; vc at Rref in the axisymmetric part of the potential." No K_z(R, |z|) table with errors is quoted. Counting one point as a "profile" would be a reading chosen after the value was known: rule change at `PR:255`.
- **Not blind.** `PR:259` requires the readings to be frozen "Before D16's measured values are read", and `PR:261` requires a look-up that "seals measured values as PSR1 did, opening only names, positions, distances and errors". The values were read openly:
  - the DR4LIT6 charter (e30b629e3f, 12-20 13:46) already cites the paper's q = 1 halo and its two bar solutions;
  - DR4LIT7's values were committed (f5e4e238e1, 12-20 18:24);
  - the DR4LIT6 audit result (12-21 14:12) and the round-reading decision (14:14) followed.

  No committed criteria file freezes a G16 statistic on it (`g16_check.out:107`). The commit order is printed at `:77-99`.
- **Would not move G16 even if admitted.** On Σ1.1 a round reading survives on both footings: d to RM-φ is 0.000 / 0.013 for the envelope 66.0 ± 4.5, 0.10 / 0.57 for the slow solution and 0 / 0 for the fast one (`g16_check.out:55-67`). By `PR:271-272` ("at least one survives") the word is NOT DECIDED. Only the flattened reading is excluded:
  - against the sealed PD band: d 4.13 (canonical) / 5.16 (alt);
  - on DR4LIT6's proxy fit, `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/RESULT.md:49` "That is 5.6σ and 6.3σ above Khoperskov's 66.0 ± 4.5.".

  This is a further beside-line of the kind `PR:279` keeps, now on both footings.
- **The P3 local dark density is not K_z.** Canonical sits 3.60σ above the round union, alt 2.34σ (`RR:27-28`, recomputed at `g16_check.out:70-71`). It is CFG553/MWB1's P3 row, off the card. RHOC1 Q2 lists it as class (a), canonical only. It is not D16-type and not part of G16.

## 3. Is RKZ3's alt-only vertical exclusion part of G16, and does it make alt read FAILS? (question 3)

**It is in G16's record as a beside-line, not as deciding data. It does not make alt read FAILS under either rule.**
- **In the record.**
  - FRZ1's G16 row carries it among its numbers: `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md:55` "alt excluded at 4.1 (RKZ3)".
  - Carl had it before deciding NOT DECIDED: `D07n:25` "alone is excluded on the alt footing (4.1)". RKZ3's result (12813284cd, 18:13) predates 12-07n (a56187a250, 18:55).
- **Not deciding data.** `PR:252` lists it under data already used: "RKZ2 / RKZ3 local K_z rows; RKZ4's 43 rows of one source.". D16 is defined as "(not yet used in any grade)" (`PR:254`). RKZ3 also says of itself (`closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md:107`) "Not blind in the strict sense: P and Pa were known before the lane opened."
- **Not FAILS by §7(c).** FAILS needs "all three excluded" (`PR:269-270`). On alt RKZ3 excludes the exact field alone (`RESULT.md:60` "**alt EXCLUDED (vertical), PREDICTED HALO PREFERRED** (4.14 at P, 3.90 at Pa)"). The bracket survives: RM-v has d 0 at P and 0.54 at Pa (`RESULT.md:53,55`), and `rkz3_stage2.out:17` reads "W1 kill-only on the bracket: NO VERDICT for form B". The recomputed word is NOT DECIDED even if RKZ3 counted (`g16_check.out:33-42`; exact field 4.145).
- **Not FAILS by the survivor rule.** `A1:28-29` decides only whether an exclusion of every reading counts. It never turns the exclusion of one reading into FAILS.
- **The stronger alt-only item, which RHOC1 did not carry: RKZ4.** On Bovy & Rix's 43-row profile at the table's errors (E1), alt excludes all three readings (chi2 85.7 / 115.7 / 79.4 against 73.30) while the halo survives (70.3). That is exactly the pattern of `PR:270` "FAILS | FORM B ONLY", and the survivor rule would count it (`g16_check.out:45,48`). The frozen text keeps it out of G16 in two places:
  - `PR:256` "by a published analysis (not RKZ4's source)";
  - `PR:279-280` (d) keeps "RKZ4's alt-footing reading (information)."

  It is also error-dependent: `RKZ4 RESULT.md:13` "| alt | **EXCLUDED (vertical)** at E1; **NO VERDICT** at E2: **DEPENDS ON THE ERROR ADOPTED**". Counting it would need rule changes at `PR:254` and `PR:256`, and it would move alt toward FAILS, not PASSES.

## 4. QA / QB / QC per footing (question 4)

| | canonical | alt (critical density) |
|---|---|---|
| **QA** (admissible reading that passes) | **No.** The admissible rules are PRX1 §7, A1, the survivor rule and G16-P (12-09b). G16-P's precondition, an equation, is unmet. | **No.** The same. |
| **QB** (datum in hand that passes) | **No.** The data in hand are not D16, or do not pass:<br>• DPS1's 24 pulsars: unblind since 12-09 and calibrated on the 69 rows (`FC:970`); every model excluded, Newton included (chi2/N 11.8-13.1). Survivor rule: NOT DECIDED; the table as written gives FAILS, SHARED FAIL (`g16_check.out:22-23`).<br>• J1518+4904: blind at DPS1 and independent, but one pulsar with every model consistent (p 0.23-0.36, Newton highest at 0.357).<br>• RKZ3 / RKZ4 / Khoperskov: §§2-3. | **No.** The same sets. DPS1 alt chi2/N 12.2-14.6 (`g16_check.out:24-25`). Beside-lines that are alt only: RKZ3 exact field 4.14 / 3.90; RKZ4 bracket excluded at E1 (information). |
| **QC** NEW DATA | **D16**, either:<br>(i) binary-pulsar line-of-sight accelerations for pulsars not among the 69 rows, whose values do not inherit the 69 rows' calibration (DPS1's C2 flag);<br>(ii) a published DR4 K_z(R, \|z\|) profile, not Bovy & Rix 2013.<br>Either is graded with readings and per-footing bands frozen before a sealed look-up opens (`PR:259-261`). Producers: pulsar-timing or Milky Way dynamics teams. Earliest date on record: **none**. NOT ARRIVED on 12-18 (`FC:1181` "**D16 NOT ARRIVED**") and 12-19 (`deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md:252`). That sweep searched pulsars only, not type (ii). | Same D16. |
| **QC** theory precondition, for PASS only | An equation of the record that fixes one round shape. Today the shape is fixed by readings only (QW7D F1-F4; QW9). The registered candidate shapes also fail the G16-P comparator row: R1 q_rho **0.668248** against the kill < 0.70; R3 V_c miss **-23.2778 km/s = 4.66×** the 5 km/s (`QW9_G16P_SHAPE/REPORT.md:21`; `QW10_G16_VC/REPORT.md:27`). In flight today in another session: SHO24 (`closure_2026_12_21/SHO_shutoff_swing/SHO24_cold_shape/`, uncommitted, no RESULT when read). Its own `CANDIDATES.md` says "Not blind". | Same. q_rho **0.664038**; V_c miss **-24.3563 = 4.87×**. |
| **QC** CARL'S DECISION | Not needed for the data route: G16-P is already adopted (`D09b:13`). One gap remains: the PASS line under G16-P, to be fixed before D16 opens. This fills a gap and changes no frozen line. A decision-only route is post hoc: §6. | Same. |
| **QC** PROVEN NO-GO | None. QW7D proves that the present record does not fix the shape. That blocks G16-P today, but it is no proof that no equation can. Its premises are the action at P9 and rules 4 and 6 (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:206` "so no static solution of the action yields the law in galaxies"). Rule 6 is a decision-level premise. | Same. |

What is missing does not differ between footings.

## 5. §2 checks (a non-pass is checked as hard as a pass)

1. **Reproduced.** The numbers are recomputed from stored outputs and printed beside the record's values:
   - DPS1 p-values from chi2/N at N = 24, max 4.44e-46 (`g16_check.out:22`);
   - J1518 p-values;
   - RKZ3 distances from its bands (alt exact field 4.145 against the printed 4.14);
   - the 43-row line, chi2 73.30 at p = 0.0027 against the printed 73.3 (`:45`);
   - Khoperskov's distances to the sealed round and PD bands;
   - the PD-fit sigmas 5.62 / 6.29 against 5.6 / 6.3;
   - P3 3.60 / 2.34;
   - QW10's 4.656× / 4.871× and QW9's q_rho margins 0.031752 / 0.035962 (`:74-75`).
2. **Frozen lines verbatim.** 87 excerpts are checked at their file:line (`:5`); the decisive ones are quoted above.
3. **Admissibility by commit order** (`:77-99`). PRX1 c80879dc2c (12-08 12:57), then the DPS1 criteria 3a2a0de2ec (20:52), the DPS1 result (21:00), the survivor rule 7180cb78b6 (21:08), A1 9191ed2833 (21:15) and 12-09b 09bcc0b94f (21:18). The RKZ3 result came before 12-07n. Khoperskov's values were read 12-20 18:24, before the round-reading decision of 12-21 14:14. No G16 criterion was ever written for Khoperskov's values.
4. **Planted mutations flip the word, and the flips are caught** (`g16_check_MUTATE.out`, exit 1):

   | planted error | effect | caught at |
   |---|---|---|
   | a PASS row in the §7(c) table | `B_no_pass_row` fails | |
   | a wrong excerpt at `PR:269` | the pin fails | |
   | "an equation is on record" | today's best word becomes PASSES | `C0_today` |
   | Newton survives on DPS1 canonical | NOT DECIDED (survivor rule) becomes FAILS, SHARED FAIL | `g16_check_MUTATE.out:24` |
   | RKZ3 alt round bands moved past the line by the margin + 10 % (d 3.30) | NOT DECIDED becomes FAILS, FORM B ONLY | `:38` |
   | Khoperskov's canonical value planted 3.3σ below RM-φ | NOT DECIDED becomes FAILS, FORM B ONLY | |
   | the round-reading decision dated before the values it read | both order checks fail | |

## 6. What would flip this row, on which footing, at what price

- **To PASSES (either footing, same price).**
  - (1) An equation of the record that fixes one round shape. This is a theory result: the action, not a reading, must fix QW7D's four free structures.
  - (2) A D16 datum, graded blind on that one shape with per-footing bands frozen first.
  - (3) A PASS line written before unsealing.
  - No frozen line changes. Today none of the three exists.
- **To FAILS (either footing).** A blind D16 grade that excludes all three readings while some comparison model survives (`A1:28-29`; `PR:269-270`). On alt the record already shows this pattern on RKZ4 at E1, but it is barred and kept as information (`PR:256`, `PR:280`).
- **Post hoc, NEEDS DECISION (reported, not proposed).** Carl would have to:
  - (a) change `D09b:13` and `PR:276-277` so that a reading (his 12-21 round reading) stands in for the equation;
  - (b) accept J1518+4904 alone as the word set, against DPS1's frozen rule that the word is read "on all new rows" (`closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/DPS1_CRITERIA.md:54`);
  - (c) write a PASS line after the grade.

  On that pulsar RM-v is CONSISTENT (p 0.327 / 0.325), but so is every model, Newton highest (0.357; `g16_check.out:28-31`). On the 24-pulsar word set RM-v alone is EXCLUDED (`DPS1 RESULT.md:34`). Price: three choices made after the data, and a pass with no power. G16 would become a gate reworded after its grade, which the record says it has not done (`CLOSURE_SHEET.md:59` "No word here reads PASSES by rewording a gate after its grade").

## Not verified

- **D16's public status was not re-checked live.** No web page was read. The status rests on the record's sweeps of 12-18 and 12-19, and the 12-19 sweep did not search DR4 K_z(R, |z|) profiles (type ii).
- **Not reproduced from scratch.** RKZ3's and RKZ4's fields and QW9's and QW10's shapes were not rebuilt; their stored outputs were re-graded.
- **SHO24 is another session's live lane** and was read only to name it.

## Files

`g16_check.py` (read-only on the repository; `G16_MUTATE=1` exits 1), `g16_check.out`, `g16_check_MUTATE.out`, this `RESULT.md`.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
