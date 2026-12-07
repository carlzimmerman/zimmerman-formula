# CLX1 DRAFT: scorecard reconciliation, SWA1's 45 rows and the 16 gates against the lanes landed since 2026-11-29. NOT PLACED

**A draft for the owner. No scorecard word, gate word or count changes here.** Every proposed change is marked
**PROPOSED**; "word holds" means the record's own lanes give no reason to move it. Footings canonical / alt, never
pooled; a single word means both. kappa = 1/2 and the share 5.41 FITTED. Form B, rule 6 and P9 ADOPTED. Cold dark
energy is a gravitating field component, never a particle. Nothing here says the data favour the framework or LCDM.
Record read at HEAD 510dd39f32 (2026-12-07). The hash beside each lane is the last commit touching the quoted file.

## 0. Two tables, one record

- **The 45-row scorecard** (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`, last commit 41eb929f95,
  2026-11-29): words placed on the owner's "Yes, place them" (SWA1, decision 2026-11-29c). **It has not been touched
  since 2026-11-29.** Its row 38 still says Gaia DR4 is "due 2026-12-02".
- **The 16-gate table** (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`, 27126ce5b1,
  2026-12-02): the table the Gaia-night and later lanes speak in (G0-G15). It prints G8 FAILS; the owner's decision of
  2026-12-04 moved G8 to PASSES, so the current count is "PASSES 10, FAILS 5, NOT DECIDED 1" on each footing (LCG1,
  423ef7d741). TABLE.md was not updated.

Neon's step 4 names only SWA1. Most of the 12-02 to 12-07 evidence lands on gates, not on scorecard rows, so both are
reconciled here.

## 1. Scorecard rows whose evidence changed since 2026-11-29

| row | word now (SWA1) | lanes since 11-29, with their words | reading |
|---|---|---|---|
| 1 SPARC rotation curves | EQUALS THE LAW | SPD1 "the G10b tilt fail is not an H0 distance artefact; G10b HOLDS on both footings"; THK1 "thicker discs make the exact-field tilt worse, not better; G10b canonical HOLDS (FAILS), +0.220"; QMD1 "QUMOND does not rescue G10b canonical"; LPF1 planted a0 x 2 "PLANTED FAIL CAUGHT (BOTH)"; EFT1 "NO POWER on the primary test, both footings"; EFT2 "UNDECIDED (collinearity) on every footing"; MIN1 "the vertical-field norm carries most of the exact-field deficit, but it does not give the exact tilt" | word holds: row 1 is the rms grader (G10a), which none of these moves. The tilt lanes land on G10b (section 2). LPF1 shows the row's grader bites. |
| 5 RC100 coverage at 2.2 R_e | FAILS ON COVERAGE ONLY | RCR1 (d6469fb59e): "G1 LAW CONSISTENT AT R_e (z -1.12 / -1.30). G2 (constant vs E(z) a0) NOT EVALUABLE. G3 (law vs LCDM prediction) NOT EVALUABLE." | word holds: the row's fail is the 10 / 2 discs above v*(z), which RCR1 does not grade. Add RCR1 to the row's lanes. |
| 6 RC100 under the reference layout | NO POWER | RCZ1 (0bb5fa4d90): canonical "MIXED", alt "NOT SEPARATED on both statistics" | word holds (still no power). |
| 12 KiDS by type | NO POWER | K3B1 (8fecbecaa4): "instrument label NO VERDICT (known answer KA-K5a failed)"; KSI1 "NO VERDICT (frozen) / NO POWER (would-be word)" | word holds; K3B1 confirms rule 5 of SWA1 applies. |
| 13 KiDS host-free lenses | NO POWER | KSY1 (0dc76c6d96): "the 0.5-1.1 Mpc gap closes around host-free lenses"; HFG1 (913d75bb06): canonical "FAILS AROUND HOST-FREE LENSES; ISOLATION CONVERGED", alt "FAILS (FRAGILE ...)"; TAE1 (60fbef3e74) "G11a FAILS WITH ANY EDGE" | **owner's call.** HFG1 grades host-free lenses at 0.5-1.1 Mpc (G11a's window), not ONE1's inner stack, so the row's NO POWER is not contradicted by a frozen word on its own test. PROPOSED option A: word holds, HFG1 added as a note. Option B: split row 13 into inner (NO POWER) and outer (FAILS / FAILS FRAGILE). |
| 20 Outer cluster shear | FAILS | RTG13 (red team of the data assumptions): "FAILS / FAILS (canonical / alt)"; FBR1 at P9: G13a "FAILS / FAILS" (carried) | word holds, now red-teamed. |
| 25 Weak-lensing amplitude | FAILS | FBR1 G11a at P9 "FAILS / FAILS" (the large-radius KiDS row, not the amplitude); OSK1 "ONE NUMBER CANNOT FIT KIDS" | word holds; no lane re-grades the amplitude at P9. |
| 26 Flat a0 at z 2.33 | EQUALS THE LAW | AZT1 (1ace54d32a): "form B's a0 is constant; the evolving a0(z) is the law's, and no healthy action carries it"; A0ZB3 (12-07): flat slope "NOT EXCLUDED", "FLIPS, ROBUST" A0ZB1's exclusion; level canonical flat "EXCLUDED, BELOW" by 0.0006 dex, not robust; MDS1 "NOT DECIDABLE"; RCZ1 (z ~ 2) constant a0 the closer reading, NOT SEPARATED; L189Z1 "Delta = 0.00 dex exactly" | word holds at z 2.33. BCS1's open item "Row 26's word after MDZ1" is still open; the MUSE-DARK slope that MDZ1 read against the law is, on halo-free baryons, no longer excluding (A0ZB3). PROPOSED: close BCS1's row-26 item with "word holds" and a note naming A0ZB3. |
| 28 Halo stars, RR Lyrae slope | DEPENDS ON AN UNTESTED ASSUMPTION | OCR1 (4edd0eb399, DR4): "LEVEL (FRAGILE), both footings", s = +0.090 +- 0.063, "INFORMATION; fills no registered row" | word holds (OCR1 is information only). |
| 31 DESI DR2 enclosed mass / 29-34 Milky Way | EQUALS THE LAW | DR4 rows: G12 "PASSES" (MWB1 NOT DIAGNOSTIC, LFL1 LEVEL); KZD1 "NO VERDICT for form B and LEVEL against LCDM's halo"; MWR1 "DOES NOT SEPARATE THE FOOTINGS"; DR4MJ1, MWD1 (post hoc); KDR4 (KAP1 folder) "kappa = 1/2 is INSIDE the B1 envelope on both footings" | words hold; all post hoc or self-built and "not independent of the theory's author". |
| 32 Inner stellar mass the curve needs | EQUALS THE LAW | MWS1: McMillan17's M* is halo-fitted; on a halo-free census the MW words depend on it; MWS2: on Lian+2025's own profile "G12 FAILS both (-19.80 / -13.87)", APOGEE norm 3.62e10 alt passes by 0.54; MWC1: halo-free census "PASSES alt, canonical only by 0.04"; MWH1 running | **evidence moved, word not yet.** Row 32's quote "SUPPLIED BY 1 OF 5" (MWI1) is about the published censuses; MWS1-MWC1 say the answer turns on which census is halo-free. PROPOSED: hold the word until MWH1 lands, then grade row 32 and G12 together. |
| 36 DF2, DF4, NGC 147, IC 1613 | FAILS | DF3D1: "with the external field solved natively, static form B does not host DF2 or DF4, at any distance the literature allows"; HSG1: "the dwarf rows that already fail fail by more" (under a PROPOSED frame convention) | word holds, firmer. |
| 37 Coma UDGs, MW classical dwarfs | PASSES | HSG1: "one is FRAGILE (row 37, canonical)" under the PROPOSED frame convention (not adopted); MVG1: under CQ2 = MOVE "rows 37 and 35 fail by over a dex" (MOVE was withdrawn 12-05) | word holds under the adopted form; the two readings are of conventions not adopted. |
| 38 Wide binaries (Gaia DR4) | EQUALS THE LAW ("due 2026-12-02") | registered DR4 word, G15: "UNDECIDED / UNDECIDED", gamma-hat 1.1375 (sigma 0.0629) / 1.1575 (sigma 0.0572); R "UNDECIDED"; 250-500 pc shell "UNDECIDED / UNDECIDED" (verdict page, 219708c46b) | **stale.** PROPOSED: keep the form word EQUALS THE LAW (form B is the law there) and replace the row's data note with the registered DR4 word UNDECIDED / UNDECIDED. |
| 42 kappa = 1/2 | NOT GRADED FOR THIS FORM | KDL1 "NONE: KAPPA STAYS FITTED"; HOLD1 "NONE: KAPPA STAYS FITTED"; EQN1 published as a labelled postulate (DOI 10.5281/zenodo.24900125); CAP1 "a0 INPUT"; KDR4 inside the envelope | word holds (FITTED). |

Rows with no new evidence since 2026-11-29: 2-4, 7-11, 14-19, 21-24, 27, 29-30, 33-35, 39-41, 43-45. Row 40's open item
(RGE1's own criteria error) is in the step map, step 24; no lane has repaired it.

## 2. Gate rows whose evidence changed since the table was written (2026-12-02)

| item | gate | word now | lanes since, with their words | reading |
|---|---|---|---|---|
| G-1 | G8 health | TABLE.md "FAILS"; decision "PASSES" | decision 2026-12-04 ("Yes, adopt it"); FBR1 G8b at P9 "NOT DECIDED", obstruction named | **bookkeeping:** TABLE.md does not carry the decision. PROPOSED: a dated note in TABLE.md, light-cone FAILS printed beside it as the decision requires. |
| G-2 | G1 Solar-System quadrupole | PASSES (screened form B) | CQ2X1 (d7d24b2598): the *unscreened standing law* "FAILS CASSINI, ROBUST TO THE CONTROL MISSES" (D1, post result; frozen word "GRADER FAILED") | form B's G1 untouched (it is screened). The unscreened law's fail is a reason rule 5 cannot be dropped. |
| G-3 | G6 outer globular clusters | PASSES (by construction) | GFC2 (046fe86df8): "UNDECIDED / UNDECIDED (canonical / alt), every gate passing" | word holds; first data reading of the field contrast is undecided. |
| G-4 | G10b tilt, canonical | FAILS (+0.170) | SPD1 HOLDS; THK1 worse, +0.220; QMD1 no rescue; MIN1 "it does not give the exact tilt"; RTG10 "G10b canonical: NOT DECIDED (RED TEAM)" | **owner's call.** The red team says NOT DECIDED; three later lanes say the fail is not a distance, thickness or QUMOND artefact. PROPOSED: word holds (FAILS) with RTG10's word printed beside it. |
| G-5 | G10c LSB discs, HUDs | FAILS | RTG10 "G10c: FAILS on both footings"; HRC1 "NOT EVALUABLE on both footings" (as information every resolved row below the law) | word holds, red-teamed. |
| G-6 | G10d X-ray ellipticals | FAILS (+0.210 / +0.189) | RTG10 "G10d: NOT DECIDED (RED TEAM) on both footings"; EIM1 "NOT EVALUABLE" (mean under 0.15 with measured IMFs and gas, the 2 -> 8 Re growth untouched); EIM2 "the 8 Re points are MEASURED (6 of 7 galaxies)" | word holds (EIM1 sets no word; RTG10 NOT DECIDED is a red-team word beside it); the 2 -> 8 Re growth is in the data. |
| G-7 | G11a KiDS outer lensing | FAILS | FBR1 at P9 "FAILS / FAILS"; TAE1 "FAILS WITH ANY EDGE"; HFG1 FAILS host-free; KSY1 the gap closes around host-free lenses | word holds, firmer. |
| G-8 | G12 Gaia DR4 Milky Way | PASSES | MWS1 / MWS2 / MWC1: the word depends on the halo-free stellar census; on Lian+2025's own profile G12 FAILS both; MWH1 running | **at risk.** PROPOSED: no change until MWH1 lands; then a frozen-rule recommendation. |
| G-9 | G13a outer cluster shear | FAILS | RTG13 "FAILS / FAILS" | word holds, red-teamed. |
| G-10 | G15 DR4 wide binaries | NOT DECIDED | registered "UNDECIDED / UNDECIDED"; WBN1 note published | word holds. |
| G-11 | footing | (none) | FTG2: frozen word "NO WORD", tally reads LEVEL | no footing preference to place. |

## 3. Path A wording (Neon step 4)

PA16's stated reason for the medium being collisionless was corrected on 2026-12-07 (26298339da, "dated, after the
result; frozen criteria unedited"): X -> gamma gamma crossed onto a nucleus gives tree-level Primakoff conversion, not a
loop effect; "No PA16 number changes." Neither the scorecard nor the gate table quotes PA16 (Path A is quarantined in
`particle_path_a/`), so no scorecard wording needs to follow. PROPOSED: none.

## 4. What approval would do

On a yes to any PROPOSED line: the coordinating session writes the change into SCORECARD.md or TABLE.md as one dated
paragraph per row, re-runs that file's audit (`swa1_check.py --placed`, GTL1's `gtl1_audit.py`), and commits the
decision file alone first. Nothing is deposited.

## 5. Questions for the owner (yes / no)

1. Update row 38's data note to the registered DR4 word UNDECIDED / UNDECIDED, keeping the form word?
2. Add a dated note to TABLE.md carrying the 2026-12-04 G8 decision (10 / 5 / 1)?
3. Close BCS1's open "row 26 after MDZ1" item with "word holds", citing A0ZB3?
4. Row 13: keep NO POWER with HFG1 as a note (option A) rather than split it (option B)?
5. Hold row 32 and G12 until MWH1 lands, then grade them together by a frozen rule?
6. G10b canonical and G10d: keep FAILS with RTG10's NOT DECIDED (RED TEAM) printed beside it?

kappa = 1/2 FITTED. Not theory closed. Adopts nothing.
