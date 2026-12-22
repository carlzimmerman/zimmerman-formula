# SYN3 RESULT: five printed lane words change when the corrected numbers go in (LIP4, CLD02, CSW, CFF1, NWT15), one more becomes fragile (LIP3); no gate word moves

2026-12-21. Information only; adopts nothing; edits no other lane. kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt, never pooled. Clusters are not solved by anything here. UNREVIEWED.
Every rerun first returned the lane's stored word. All cited lines, with old text, right value and source, are in `syn3_lines.tsv` (50 lines). `syn3_check.py` confirms they still hold the old text at HEAD.

## 1. Words that change

| lane | printed word | with the right number | how sure |
|---|---|---|---|
| **LIP4** (isolated-galaxy lensing against a second simulation) | form B closer than the simulation, not fragile, both footings | **NOT SEPARATED**, both. The three gaps that must reach +9 read -0.6, -8.4, +15.0 canonical and +10.2, +2.5, +25.8 alt | Firm: stored numbers, the lane's own rule. NWT12R had said it was at risk. On star-mass scales with lower masses the simulation wins |
| **CLD02** (loss curve on clusters), standard cosmology | TENSION; the curve HURTS | **CONSISTENT; NO CHANGE** (p 0.71 / 0.75, change +0.1 / +0.2). Form B keeps its words | Firm on HURTS (it also goes with only the simplest corrections, +4.3 / +3.9 against 4 in both cells). TENSION goes only with all corrections |
| **CSW** (which side of the switch) | alt, clean data: NO CHANGE, and clusters limit the switch at 2 v* | **NO VERDICT**: the control reaches +7.8, line 10. Canonical stays NO VERDICT (+4.9) | First order. It also happens with only JCF1's own errors corrected (+6.1) |
| CSW, 17 rows | limit at 2 v*, both footings | **limit at 1.5 v***, both. The control bites (+40 / +51) | First order; needs all corrections. With JCF1's own errors alone the limit stays at 2 v* |
| **CFF1** (any function of the baryons) | NO FUNCTION PASSES, not fragile (smallest largest score 2.25, line 2) | **a function passes**: 1.69 / 1.56 in its two layouts | First order, fast evaluator. The function zigzags between 0 and 4. **A physical one, that only adds and never rises with mass, still fails: 2.36 / 2.30** |
| **NWT15** (best card any theory can hold today) | 13 of 17 | **12 of 17** | Arithmetic: the 13 counts G12 as passed. Carl's decision, an hour later, makes G12 wait for data. STANDING item 17 has since given it a vote against alt, so its G12 row needs rewriting |

- **LIP3 becomes fragile** on both footings. The word stays, but "every variant at least +17" is false: the face-value variant reads -5.2 / +5.6.
- **CSC1's would-be reading "REACHES THE LINE"** (12-08, G13a corner) has lost its support. LSC1 says so; CSC1's own file does not. Without the row it reads +2.34 to +2.72. M3A1's PARTLY (`rebuild_2026_10_22/M3A1_outer_key_audit`) is in the same position. G13a already reads NOT DECIDED.
- **Already corrected in place, not counted:** NWT26. Frozen word FAILS AT discs, both footings; the evidence reads **ESCAPES THE CLASH**, provisional (n = 8 and 10 on both, n = 6 canonical only). My rerun with 0.71 per cent in place of 1.4 gives the second word on both. Also known: P3RC case C goes from EXCLUDED to UNDECIDED; the lane word stays.

## 2. Inheritors nobody had listed

1. **CFF1, LSC1 and CSW used cluster rows that CLD corrected the same evening.** XXL's lens masses were read too low, so "eFEDS against XXL, 3.2 sigma" (CFF1) and "3.7 sigma" (LSC1:63) are withdrawn. README:71 and STANDING:208 repeat CFF1's sentence that no rule passes every sample. It holds only for physical rules.
2. **LSC1 part D (STILL NONE, 2.66) keeps its word but is now fragile:** 1.96 / 1.86 with CLD03 alone, which would pass; 2.30 / 2.30 with CLD10 and CLD07 as well.
3. **SHO30's floor was copied into HSX2** (`hsx2.py:340`). No change there: its growth rows miss by 26 per cent or more against a line of 2.
4. **MWA0's error is printed ten times too small:** 1.1466 +- 0.0104 should be +- 0.104. It is repeated in six more files; A0V1's own table has it right.
5. **WINS_AND_PUBLISHING.md** still gives 10/4/3 and 13/17 as the *right* values, and recommends the isolated-lens result (LIP1, LIP4) for publication at 1.00. It should say 9/4/4 (12/17), and 1.20 with LIP4 not separated.
6. **The star lists moved again:** 139 of 262 and 66 of 98 are in no catalogue checked (3e165c18cb). The 259 and 87 quoted since are out of date. The journal draft still says 262.

## 3. Lambda's own growth

`sho30.py:176` confirmed: the run called "law off" keeps an extra pull of 0.002 on all matter. With SHO30's own code at lambda 9.2e-4, growth is +1.69 / +1.87 per cent (z = 2 / today) with it and +0.81 / +0.88 without.
Radiation lowers it to 0.64 / 0.71 (NWT26R).

| place | effect |
|---|---|
| SHO30:106 and HSX1:51, lambda at most 1.3e-3 | Inherit it. 2.3e-3 without the floor; about 2.9e-3 with radiation (NWT26R). Still below the 8.1e-3 that fast cluster members need. No word changes |
| SHO30 M3 and HSX1, law on, lambda at most 5.4e-6; MBF1:291 and HSX SYNTHESIS quote it | Do not inherit: 5.4e-6 with or without the floor, both footings |
| NWT9 (`nwt9.py:143`; RESULT:68, 94, 104) | The word stays FAILS AT H8 in the rerun, both footings, because of the forest row. The listed line falls from 1.8 to about 1.1 per cent |
| NWT9R:58, reach at most 0.36 / 0.34 Mpc | Gets longer. Not recomputed |

## 4. Recomputed, word unchanged

Repaired Cepheid file in place of OCR1's:

| lane | word | what moves |
|---|---|---|
| MWA0 | ALT | kappa 0.6125 / 0.5075 becomes 0.620 / 0.514; canonical +2.03 becomes +2.16 sigma, alt +0.16 becomes +0.29 |
| A0V1, OUT1 | UNDECIDED | small |
| G12R1 | LEVEL SURVIVES | small |
| MWSR2 | CURVE DEPENDENT | 12 graded curves come from G12R1's table, not the file; the Cepheid curve alone now reads p 0.62, not 0.50 |
| MWSR1 | AT ZERO | does not read the file |

By arithmetic: OORT1 stays CONSISTENT. LVUV1 and SPC1 stay PASS with 12.2 in place of 5.11 meV. LIP2 keeps its word, but its capped comparison turns against form B on canonical.

## 5. Not recomputed

- MWD1's giants in ODS1 stage 2, MWK1, MWK2, MWK3: need the giants' curve refitted with GDL1's density length. GDL1's own trial moved canonical from level to -15.1. All information only.
- XXL masses in the November lanes (CAG2, CAG5, CAG6, GLC1 to GLC3, SBC1): old scripts, superseded by CLD.
- CSW, CFF1, LSC1 with the direct graders. This is the step that would make their rows firm.
- Not searched: TSV and CSV tables, the public website, most folders before December. DeepSeek's swing files print 11/4/2 and 14/17 as "the board as filed"; they are dated records and are not listed line by line.
- Found clean apart from README's list below: 455x / 226x (banners in place), Chae's 6.9 sigma, kappa 0.505 / 0.494 / 0.613 as support, the 8.97 / 9.90 need outside `qwen_4_push` reports.

## 6. Text for Carl

- **README (HOLD by Carl's decision):** :127 (1.004 / 0.994 to 1.20 / 1.19, already drafted), :892 (98), :896 (262), :71 (CFF1's sentence).
- **`CARLS_DECISION_2026-12-16_G11A_REREGISTRATION.md:4`** gives 1.00 +- 0.09 as the reason for adding the spectroscopic lens cell. The right value is 1.20 / 1.19 +- 0.11. The cell and its rule do not depend on it.
- **`DR4FIRST1_spec.py:69`** would rebuild the live record with 240.2 km/s.

Rerun: `syn3_words.py`, `syn3_csw_twin.py`, `syn3_cff1_full.py`, `syn3_lsc1.py`, `syn3_growth.py` (each exits 0), `runs/batch1.sh`; `syn3_check.py` exits 0 and with MUTATE exits 1.

SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
