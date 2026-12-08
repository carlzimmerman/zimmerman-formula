# CLX2: the closure decision batch, refreshed with the lanes landed 2026-12-07 / 12-08. DRAFT, NOT ADOPTED

This lane is a RECORD lane: it computes nothing and changes no word. It gathers what the owner would need to close
the record, in one pass, after the owner's request for closure on 2026-12-08 ("keep going ultrathink we need closure
asap"). It refreshes CLX1 (`closure_2026_12_07/CLX1_closure_ledger/`, origin 2ffbbd5be5), whose questions still stand.
Every answer is the owner's. A word changes only by a dated owner decision file, committed alone. kappa = 1/2 and
5.41 are FITTED. The footings are never pooled. Adopts nothing.

## CORRECTION (2026-12-08, after commit 504e7a0968; the text below is kept as written)

Section 2's G11a row is wrong in two places:
- its deciding number ("short by 0.68-0.77 dex at 0.5-1 Mpc");
- "rule 6's layout has never been graded on KiDS" (copied from ARA3 TABLE item 6, written before these lanes landed).

Both describe KRR1's truncated halo, before rule 6. **G11a WITH rule 6 at P9 is graded and FAILS on both footings**:
- FBR1 (`closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md`, `fbr1_g11a_audit.out`); ISO1 (isolation-conditioned
  inputs); OSK1 (one outskirts multiplier: FIT INADEQUATE, m-hat 1.45, chi2 131 / 48); CRL1 (fails even at its upper
  bound).
- 0.5-1.1 Mpc is short by +0.077 / +0.074 dex (+3.3 / +3.2 sigma) at the central corner, +0.139 to +0.145 (+6 sigma)
  after FBR1's A2 double-count fix, and +0.139 / +0.135 at the favourable corner.
- 1.3-2.7 Mpc is over-predicted (-0.67 central, about -0.32 after the fix). That group depends on the neighbour term;
  with a two-halo term it reads +0.14. The inner three groups sit within about 2 sigma.

So G11a is a radial-SHAPE fail: too little lensing mass at 0.5-1.1 Mpc in every corner. It is not an ungraded row.
KO3 (landed: instrument NOT REPAIRED, row 12 NO POWER) does not change it. No word changes.

## 1. What "closure" can mean today

CLX1's charter draft (`CLOSURE_CHARTER_DRAFT.md`, section 2) names three end states:

| state | meaning | reachable now? |
|---|---|---|
| COMPLETE SURVIVAL | one covariant action, rules 5 and 6 derived, every gate graded, no standing fail unexplained | **No.** See section 3. |
| BOUNDED SURVIVAL | BCS1 section 7 (adopted 2026-11-15) with its dated notes: the law and form B stand as stated, and the fails are printed beside them | **This is today's state.** The owner can declare it the closing word of this push. |
| RETIRE | form B withdrawn as the candidate; nothing deleted | Only if the owner adopts a retire rule that fires. None of CLX1's proposed R1-R4 fires today. |

So the record can be **closed today as BOUNDED SURVIVAL**, by decision, with the fails stated. It cannot be closed
as "passes every gate" on the evidence now on disk.

## 2. Where the gates stand (tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED)

**PASSES:**
- G1 Cassini; G3 PPN and the planets; G4 c_T; G5 lensing slip; G7 no particle; G9 alpha1 = alpha2 = 0; G14 CMB.
- G6 outer globulars: L* >= 21.7 / 22.9 pc. PAL1 (12-07, result not yet committed): Pal 4 is consistent but has no
  power, and Pal 14 is NOT EVALUABLE (tides). P4R1 (opened 12-08) tests whether Pal 4 is robust.
- G8 health (by the 12-04 decision). G12 the DR4 Milky Way curve (MWK2: holds with the law in place of nu_mono).

**NOT DECIDED:** G15 the DR4 wide-binary label; G16 pulsar vertical accelerations (decision 12-07n).

**FAILS** (each with what could still move it):

| gate | deciding number | red team | what could move it |
|---|---|---|---|
| G0b | rules 5 and 6 come from no action (the clock's flow gives 1-7 % of rule 6's charge) | n/a (theory) | an action outside form B's family (JCL1); none is named (CLX1 question 6) |
| G2 | form B is screened Newtonian at 20 kAU (gamma_v - 1 = 8.1e-6) | n/a | every screen key is graded and closed (ARA6 6b19a2bec5, CQ1, FN6 / AC19 / DR4HIS1, SBC1 7e682e1f37, TTA1 6704b61f63). The open door is empirical: P4R1 (Pal 4) |
| G10 (via G10c) | HUDs -0.65 dex, AGC 114905 -0.73 dex below form B | RTG10 c5e13cc266: G10c still FAILS | nothing on the record |
| G11a | KiDS outer lensing short by 0.68-0.77 dex at 0.5-1 Mpc | not done | rule 6's layout has never been graded on KiDS; KO3 (running) grades scorecard row 12 |
| G13a | ZN4 +4.41 sigma (statistics), +3 to +3.5 with systematics | RTG13: FAILS / FAILS | nothing on the record |

## 3. Why COMPLETE SURVIVAL is not reachable now

- **G0b:** JCL1 shows rule 6 cannot be derived inside form B's family. This push graded and closed the candidate
  completions: CAN1, CAN2, FQ1, NLW1, FPP2's cells, O6C1 (= QUMOND), SBC1 (published as SBN1, DOI
  10.5281/zenodo.24958265) and RGR1.
- **G2:** no screen key on the record passes the wide binaries, Pal 4 and Mars together.
- **G10c and G13a:** both survive their red teams.

## 4. The close-it-today package (yes / no each)

1. **Charter frame.** Adopt CLX1's three-state frame (RETIRE / BOUNDED SURVIVAL / COMPLETE SURVIVAL)? This is CLX1
   charter question 1.
2. **Closing word.** Declare BOUNDED SURVIVAL the closing word of this push: tally 10 / 5 / 2, with the five fails of
   section 2 printed beside it. Theory lanes stop unless a new family is named (CLX1 question 6) or new data arrive.
   This takes CLX1's R4 in its "stopping rule" sense.
3. **Red-teamed sub-rows** (CLX1 reconciliation question 12). Move G10b canonical and G10d from FAILS to NOT DECIDED
   (RED TEAM), as RTG10 reads them?
   - G10b: inclination and distance errors cross the line at +0.25 and +0.75 sigma.
   - G10d: EIM1 (af1248996e) as information puts the row below the line with measured IMFs plus hot gas: +0.055 /
     +0.037 (G + gas), +0.111 / +0.091 (C + gas). Its frozen word is NOT EVALUABLE.
   - EIM2 (8268189dd2) and EIM3 (053176a2ac) show the outward growth at 8 Re (+0.23 to +0.29) is measured and
     reproduced. It would be printed beside the row.
   - The top-level G10 still FAILS through G10c, so the tally does not change.
4. **Final freeze.** Open a record-wide freeze lane (CLX1 question 8) once the four running lanes land: KO3, VKZ2
   stage 3, PAL1's commit and P4R1. Enter each as a dated note.
5. **Paper and tag.**
   - Prepare the PAPER72 v1.9 kit carrying the 12-02 to 12-08 lanes and the closing word (CLX1 question 13).
   - Tag the record.
   - Nothing is deposited without the owner's explicit "publish".

## 5. Housekeeping questions still open from CLX1 (unchanged; listed so none is lost)

- CLX1 questions 1 (archive Path A) and 2 (close MGMI1 and CQ2X1).
- CLX1 question 5 (lock RTS1's field equations E1-E5).
- CLX1 question 7 (keep both footings; MWH1 has landed: BRACKETS THE FLIP on both footings, f12f8d0e33).
- CLX1 question 9 (ARA3's table as the master).
- CLX1 questions 10-11 (the row 38 note; the G8 note in TABLE.md).
- CLX1 question 14 (outside human review).
- Charter questions 2-5:
  - the R1 retire trigger;
  - the count N for R2;
  - the R4 date;
  - fitted constants in a completion.

## 6. Landed since CLX1 (for the dated notes; none changes a gate word)

| lane | origin | one line |
|---|---|---|
| RGE2 | 2edbb66888 | row 40 unchanged, FRAGILE |
| INV1 | e3c66086ab | (c) NEITHER: no single one-point rule orders the hot systems |
| SBC1 / SBN1 | 7e682e1f37 | smooth screen FAILS AT 1; published, DOI 10.5281/zenodo.24958265 |
| TTA1 | 6704b61f63 | NO POWER, NO SWITCH; open clusters NEITHER |
| MWH1 / MWK2 | f12f8d0e33 / dea5289917 | census BRACKETS THE FLIP; G12 words hold on the law |
| RKZ4 / RKZ5 | b39feafff0 / b3fe6004c9 | vertical rows: round readings need R_d 1.9-2.2 kpc against star counts' 2.64; with R_d free the rows cannot tell a modified pull from a halo or from Newton |
| PAL1 | not yet committed | Pal 4 FORM B CONSISTENT (no power); Pal 14 NOT EVALUABLE (tides) |
