# G13a — canonical: NEEDS DECISION (post hoc A4) + NEEDS DATA (survey-team D13-B); alt (critical density): NEEDS DECISION (post hoc A4) + NEEDS DATA (survey-team D13-B)

**Card word, unchanged: PASSES, FRAGILE on both footings** (`closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md:53`).

RHOC2 lane G13a, 2026-12-21. Frozen criteria: `closure_2026_12_21/RHOC2_all_rows_swing/FROZEN_CRITERIA.md`.
Information only. No gate word moves here.

**In short.** The pass is real arithmetic and holds on both footings:

- **Reproduced.** The worst cell reads Z +1.545594 (canonical) and +1.545027 (alt) against |Z| <= 2. This lane re-ran the
  unchanged grader and got the same numbers to 0.
- **The line.** It is quoted verbatim below.
- **Planted mutations flip it.** ARF x1.1 gives +2.001486 / +2.000752. The record gas gives +3.663211 / +3.662232.

But the pass rests on only one reading, PRX1 addendum A4. Carl signed A4 on 2026-12-16 (commit a77c6ba9e3). That was
**46.9 h after the numbers it grades** (G13A_LEGACY_RAWGAS result 3391c3f220), and A4 says so itself.

- **Under RHOC2's own rules this is not admissible as a pre-data reading.** §1 QA says (FROZEN_CRITERIA.md:37-38) "A
  reading invented here, or chosen after its number was seen, is NOT admissible". §2 item 3 (:64) needs admissibility
  "shown by commit order".
- **So the word is not PASS-AVAILABLE on either footing.** §2 items 1, 2 and 4 hold; item 3 fails.
- **The reading registered before the data FAILS on both footings.** That reading is PRX1 §1 as adopted on 12-09b, with
  only the shear replaced.
- **What A4 is in the record.** It is the record's adopted reading (QA clause ii). If the synthesis lets clause (ii)
  override the post hoc sentence, this row reads PASS, FRAGILE on both footings, with every number below verified.
  Whether to allow that is the "decision" in the lead line.
- **What A4 changed.** It changed the frozen text of PRX1 §1(b) and of §1(a)'s producer clause, both listed below.

## 1. The numbers (G-OUT-M3, f* 0.034 unless noted; h 0.672 / h 0.686)

| reading | canonical | alt (critical density) | word | source |
|---|---|---|---|---|
| A4: KLC1 Legacy shear + RAW13b raw gas | +1.256169 / **+1.545594** | +1.255833 / **+1.545027** | PASS | `g13a_legacy_rawgas.out:9,10`; re-run `g13a_rerun.out:1-2` |
| A4, f* 0.0615 | +0.909558 / +1.283023 | +0.909315 / +1.282552 | PASS | `.out:11,12` |
| A4 with ARF x1.1 | +1.854552 / **+2.001486** | +1.854056 / **+2.000752** | FAILS | `.out:25,26`; re-run `g13a_rerun.out:3-4` |
| A4 with X-COP-calibrated gas (V3) | +1.726088 / +1.904041 | +1.725627 / +1.903343 | PASS | `.out:17,18` |
| **PRX1 §1(b) on the data in hand**: KLC1 Legacy, only the shear replaced, record gas GS4 +0.005 | **+3.663211 / +3.378845** | **+3.662232 / +3.377606** | **FAILS** | `.out:3,4`; re-run `g13a_rerun.out:5-6` |
| raw gas on the frozen KiDS-1000 stack (decision-sheet option 2) | +2.0693 / +1.8520 | +2.0690 / +1.8502 | FAILS | `.out:7,8` |
| ZN4 as frozen (KiDS-1000 + record gas), pinned, not re-run | +4.408 / +4.074 | +4.407 / +4.070 | FAILS | `closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/RESULT.md:18-19` |

`.out` = `deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/g13a_legacy_rawgas.out`.

- **The footings agree.** Canonical and alt differ by at most 0.0007 in the worst cell, so the critical-density footing
  neither costs nor buys anything on this row.
- **RHOC1's reading correction is confirmed.** "+1.256 / +1.546" are the two h cells on canonical; alt is +1.256 / +1.545.

## 2. QA: an admissible reading under which the row passes (per footing)

**(a) A4, the record's adopted reading. It passes on both footings, but it is post hoc.**

Commit order (author times, read-only git, checked in `g13a_check.out` §4):

| commit | date | what |
|---|---|---|
| c80879dc2c | 2026-12-08 12:57 | PRX1 registration (D13-B text; the line, PRX1 §1(b)) |
| 09bcc0b94f | 2026-12-08 21:18 | Carl's decision 2026-12-09b: PRX1 adopted |
| 6a678d06bc | 2026-12-08 22:36 | KLC1 criteria (Legacy read as PRX1's D13-B) |
| 922bbc419f | 2026-12-08 23:54 | KLC1 result: Legacy + record gas, FAILS +3.663 / +3.379 |
| 8888e6be4c | 2026-12-09 17:33 | RAW13b APEC: raw gas +0.094 dex; its own word NOT EVALUABLE |
| 4f23f72eb0 | 2026-12-14 13:44 | G13A_LEGACY_RAWGAS criteria ("Not blind") |
| 3391c3f220 | 2026-12-14 14:00 | G13A_LEGACY_RAWGAS result: +1.256 / +1.546 |
| **a77c6ba9e3** | **2026-12-16 12:53** | **A4 + Carl's decision 2026-12-16** |

A4 discloses it (`PRX1_ADDENDUM_A4_G13A_RAWGAS_LEGACY.md:34`): "This re-registration was signed after the sweep's
numbers were known; G13A_LEGACY_RAWGAS was not blind." Carl's decision file agrees
(`closure_2026_12_16/CARLS_DECISION_2026-12-16_G13A_SIGNATURE.md:12`): "Signed after the numbers were known (disclosed
in A4)." The 12-18 closing audit already flags it (`deepseek_push/AGENTS_2026_12_18_FULL_CLOSURE/CLOSING_AUDIT_6rows.md:449`):
"**I12 — G13a's PASS is post-hoc and fragile".

**The frozen text A4 changed** (all in `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, adopted
before any Legacy number):

1. **The line's inputs.**
   - Before, `:55`: "the frozen grader with only the shear profile and its covariance replaced; line |Z| <= 2".
   - A4:18: "with only those two inputs replaced" (gas added).
   - The gas is also not among `:21`'s "only the substitutions named in the row".
2. **The producer of D13-B.**
   - Before, `:46-47`: "survey other than KiDS-1000 or a deeper KiDS release (for example KiDS-Legacy, DES Y6, HSC,
     Euclid). Produced by those / survey teams."
   - A4:14-15: "Departure from section 1 (a), stated: … KLC1 is the record's own stack from the public KiDS-Legacy
     catalogue".
3. **The arrival rule**, `:20`: "A dataset that departs is read as information only unless Carl decides otherwise."
   Carl decided otherwise only on 12-16, after the numbers.
4. **The record's own statements before A4.**
   - `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md:819-820`: "the row needs the D13-B datum, / not a
     re-normalization."
   - `deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/REPORT.md:60`: "adopted G13a gas normalisation is GS4's
     +0.005 (catalogue)".
5. **Arguable, not counted:** `:74`, "(d) Does not change. Form B's cold share (5.41 x the measured baryons)". The
   share is unchanged, but M3's measured baryons rise by +0.089 dex (F 1.0116 to 1.2417). I read that as a change of
   input, not of the share.

A4's gas comes from a lane whose own frozen word is **NOT EVALUABLE**:
`closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/RESULT.md:5` reads "Still **NOT EVALUABLE on both footings**.
The slope control still fails". A4 adopts its level and its fitted slope (s = 2.825) anyway.

**(b) PRX1 §1 as registered before the data: FAILS on both footings.** Did KLC1 and RAW13b meet what PRX1 registered?

- **Survey: yes.** KiDS-Legacy is named at `:46`. The flagship's shortening, "from a survey other than KiDS-1000"
  (`deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex:1415`), drops "or a deeper KiDS release" and
  the producer clause. Read literally, the flagship's sentence would exclude Legacy: "It is a deeper release, not an
  independent survey" (`KLC1_CRITERIA.md:26`). This is a wording discrepancy only, and I made no edit.
- **Producer: no.** `:46-47` requires "Produced by those survey teams". KLC1 is the record's own stack. The record read
  it that way before A4:
  - QW9 (`qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING/REPORT.md:140`) asks for a survey "whose **own team**
    produced the profile";
  - FINAL_CLOSURE:1060, on 12-14, says "D13-B — the survey-team stacked outer DeltaSigma for the 326 eRASS1 clusters is
    still absent".
- **Gas: no.** `:55` allows only the shear profile and its covariance to change.

So by `:20` KLC1 is information only, and §1(c)'s "no D13-B (today)" row reads FAILS. If KLC1 is admitted as D13-B
anyway, as KLC1 itself did (`KLC1 RESULT.md:42`: "the form B side of G13a on D13-B reads FAILS on both footings"), the
line `:55-56` reads +3.663211 / +3.378845 canonical and +3.662232 / +3.377606 alt, which **FAILS**. Either way the
pre-data reading fails on both footings.

**QA, canonical:** no admissible pre-data pass; the only pass is the post hoc A4. **QA, alt:** the same.

## 3. QB: a datum in hand under which the row passes by its frozen line

**No, on either footing.** What is in hand:

- shear: KiDS-1000 and KLC1 (Legacy, the record's own stack);
- gas: RAW13b raw gas; X-COP's profiles (5 M3 clusters, 4 usable in the calibration); GS4's pointed catalogues.

Under the pre-data line `:55-56`, the only non-KiDS-1000 shear in hand is KLC1, and it FAILS.

- No survey-team profile of the 326 clusters is on disk (QW9 REPORT.md:13: "**Lane word: `NO-DATA`.**").
- The one adjacent product, eRASS:5 x DES-Y3/DECADE, fails the same-sample test. FINAL_CLOSURE:1065 says it was
  "Recorded as adjacent, not as the datum."
- Under A4's line (A4:18-19) the in-hand data pass, but that is QA's post hoc reading, not a separate datum.

## 4. QC: what is missing (identical on both footings)

**NEEDS DECISION: admissibility, not a new rule.** Carl's decision exists (A4, a77c6ba9e3). What is missing is a ruling
on whether a disclosed decision dated after its numbers counts. The frozen texts involved:

- RHOC2 `FROZEN_CRITERIA.md:37-38` and `:64-65`, which exclude it;
- in the record, `PREREG_OPEN_ROWS.md:55`, `:46-47` and `:20`, which A4 changed.

The price is a ruling only; no data are needed. If the ruling is "no", the row's admissible word is FAILS on both
footings (§2b) and the board's eleventh PASS is not a pre-data pass.

**NEEDS DATA: for a pass that is pre-data.**

- **D1, D13-B as PRX1:45-47 registered.** This is outer tangential shear at 1.42-3 Mpc around the same 326 eRASS1
  clusters (M3 = 109), with covariance, produced by a survey team: DES Y3/Y6, HSC, Euclid, or a KiDS-team Legacy
  profile.
  - **Date.** None on record. PRX1:47 says "UNKNOWN WITHOUT A FETCH", and FINAL_CLOSURE:1060 says it was still absent
    on 12-14.
  - **Graded on the record gas (PRX1:55).** A pass needs the band amplitude about 13 % below Legacy's (QW9 REPORT.md:158:
    −13.07 % / −13.40 %).
  - **Graded with A4's gas.** A4 is dated before any such datum, so for that datum it counts as a rule fixed before the
    data. A pass then needs about Legacy's amplitude, and stays ARF-fragile.
  - **One pre-data note needed.** Carl's dated note must say which D13-B governs if KLC1 and the survey-team profile
    disagree; A4 is silent on this. It costs nothing if made before the data.
- **D2, a gas or ARF calibration, registered before it is read.** Any one of:
  - eRASS1's effective-area normalisation to within about ±5 %. The central is 1237 cm²
    (`closure_2026_12_09/RAW13_g13a_raw_cluster_shear/FROZEN_CRITERIA.md:48`).
  - pointed XMM or Chandra profile gas for a sample of the 109 M3 clusters
    (`deepseek_push/CLOSURE_PLAN_2026_12_14/G13A_GAS_ADJUDICATION_2026_12_14.md:69`);
  - eRASS:4/5 stacks (`RAW13b RESULT.md:61`).

  With A4's chain, the pass holds if the calibrated M3 gas stays above about +0.0737 dex (catalogue-relative), that is
  ARF below x1.0997. D2 removes the fragility. It does not make the KLC1 + RAW13b choice pre-data.

**NO-GO: none.** No proof on record closes every admissible reading. FINAL_CLOSURE §38 (OFFSET-IRREDUCIBLE) is a
statement about theory levers on the record gas, not a proof against a data pass.

## 5. Robustness of the A4 pass (Q3)

Worst cell is h 0.686 at f* 0.034; the margin is 0.4544 canonical and 0.4550 alt. Crossings come from linear reads of
the stored cells, and a probe re-run of the gas crossing (`g13a_check.out` §5):

| input | crosses at, canonical | alt | in units of its record bracket |
|---|---|---|---|
| **ARF normalisation (first)** | **x1.0997** | **x1.0998** | inside the record's own ±10 % sweep, 0.03 % from its edge |
| the same lever as M3 gas level (all F x 10^d, s 2.825) | d = −0.0203 dex | −0.0203 dex | 3.4 x RAW13b's bootstrap 0.006 on +0.094 |
| probe re-run at d = −0.0203 | Z +1.9977 | +1.9970 | the crossing sits at about −0.0204 dex |
| outer gas slope s | s = 3.887 | 3.889 | +1.65 sigma of 2.825 ± 0.645 |
| h | 0.708 (extrapolated) | 0.708 | outside the two frozen h cells; not a lever under the line |
| f* | never (needs f* = −0.014) | never | Z falls as f* rises |

- **Fragility items one at a time (canonical):**

  | item | Z | margin to 2 |
  |---|---|---|
  | abundance 0.5 | +1.838 | 0.162 |
  | N_H 1e20 | +1.749 | 0.251 |
  | clumping 1.5 | +1.870 | 0.130 |
  | s + 1 sigma | +1.822 | 0.178 |

- **Any two items together.** If the shifts add, any two together exceed the 0.454 margin; the smallest pair, N_H plus
  s + 1 sigma, gives 0.480. This is arithmetic only; I did not run it.

**Does any datum in hand settle the ARF? No, on either footing.**

- **X-COP calibration** (`raw13b_apec_fit.out:30`, d_X +0.016).
  - Four clusters have counts: +0.018, +0.060, −0.038, +0.016. Their mean is +0.014 and sd 0.040, so the error of the
    mean is 0.020 dex.
  - ARF x1.1 moves d_X to −0.004 (`:34`), so X-COP pins the ARF only to about ±10 %, the whole sweep.
  - Its central value prefers ARF about x1.08, which is 0.02 below the crossing.
  - The X-COP-calibrated reading V3 passes by 0.096 / 0.097.
- **The five X-COP XMM profiles against the catalogue** (`deepseek_push/CLOSURE_PLAN_2026_12_14/g13a_gas_check_xcop12.out:14`,
  −0.099, rms 0.031). This is a gas level that does not depend on the ARF.
  - A probe with M3 gas at +0.099 reads **+1.4315 / +1.4310**. This is information only, a reading chosen here.
  - The crossing level, +0.0737, is 1.8 x X-COP's error of the mean (0.014) below it. That leans toward a pass but does
    not settle it: there are 5 of 109 clusters, and XMM's own calibration is not on record.
- **GS4's pointed catalogues** (+0.005, the record's previous gas) fail the row at +3.663. The gas level in hand is
  contested by 0.089 dex, 4.4 x the 0.0203 dex margin.

## 6. §2 checks (`g13a_check.py`, 0 FAIL; `G13A_MUTATE=1` exits 1)

1. **Reproduction.**
   - Z = (meas − pred)/s recomputed from the 11 stored caches equals the stored Z exactly.
   - The printed `.out` values match to 5e-4.
   - This lane ran a byte-identical copy of `grade.py` (sha256 1c46ce4e…fa76) on stored inputs. Five jobs took
     296 s, one process, nice 10, 0.69 GB. MAIN, ARF x1.1 and record gas equal the stored cells, max |dZ| 0.0e+00.
   - Write-mode opens outside this folder: 0 (`trace_summary.txt`).
2. **Frozen line, quoted verbatim.**
   - A4:19: "Line |Z| <= 2 in both h cells."
   - PREREG_OPEN_ROWS.md:55-56: "the frozen grader with only the shear profile and its covariance replaced; line |Z|
     <= 2 / in both h cells. PASSES if |Z| <= 2 in both cells, else FAILS."
   - All 64 excerpts are checked at their file:line.
3. **Admissibility by commit order: fails for A4.** It was committed 46.9 h after the G13A result, 7.5 d after KLC1's
   result and 6.8 d after RAW13b's gas.
4. **Planted mutations flip the word on both footings.**
   - Z + 1.1 x margin gives FAILS.
   - The line moved to 1.5002 (canonical) / 1.4995 (alt) gives FAILS.
   - ARF x1.1, stored and re-run, gives FAILS.
   - Record gas, re-run, gives FAILS.
   - In `G13A_MUTATE=1` mode, the planted shift and a planted wrong pin are both caught; the run exits 1.

## 7. What would flip this row, on which footing, at what price

- **PASSES, FRAGILE to FAILS, both footings.** Any one of these would do it:
  - (a) the synthesis applies RHOC2 `FROZEN_CRITERIA.md:37-38` strictly. Price: a ruling.
  - (b) a calibration puts the ARF at or above x1.0997, or M3 gas at or below +0.0737 dex. Price: one external
    calibration.
  - (c) a survey-team D13-B is graded on the record gas, unless its amplitude is at least 13 % below Legacy's.
- **To a clean pass, both footings, same price.** Two things are needed:
  - a survey-team D13-B, graded under A4's gas, which is dated before that datum, plus Carl's pre-data note on which
    D13-B governs;
  - a gas or ARF calibration to about ±0.01 dex, registered before it is read.

  Price: two external data products, with no date on record, and one pre-data decision. No change to kappa, 5.41, L*
  or the theory. The LCDM side stays CANNOT BE DECIDED until D13-L1 or D13-L2 arrives (A4:36).

## 8. Notes

- **Two hashes for the same PRX1 file.** The adoption decision cites PRX1 as fb44915e6e, which is not an ancestor of
  HEAD. HEAD carries c80879dc2c, with the same author time, the same message and identical file content (`git diff`
  is empty). The adopted text is the one graded here.
- **No web page was read, and nothing was downloaded.**

## Files (this folder)

- `RESULT.md`: this file.
- `g13a_check.py`: the check script. `g13a_check.out` and `g13a_check_MUTATE.out` are its outputs.
- `grade.py`: a byte-identical copy of G13A_LEGACY_RAWGAS's driver.
- `g13a_rerun_jobs.json`, `g13a_rerun.out`, `g13a_rerun.err`, `cache_grade/`: the five-job re-run.
- `trace_summary.txt`: what the re-run opened.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
