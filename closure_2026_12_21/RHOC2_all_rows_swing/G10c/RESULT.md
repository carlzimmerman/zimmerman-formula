# RHOC2 · G10c — gas-rich ultra-diffuse galaxies (HUDs) and AGC 114905

**G10c — canonical: NEEDS DATA (more than D10c: the count is short, but the offset is what binds) and NEEDS DECISION (post hoc only, two rules); alt (critical density): NEEDS DATA (the same, and 0.04 dex farther from the line) and NEEDS DECISION (post hoc only, two rules)**

**Plain answer.** On either footing, nothing admissible passes G10c today. The data in hand do not supply D10c. Even a
D10c that met its floor would read STANDS, so G10c would still fail. **The binding obstacle is the offset, about −0.35 to
−0.72 dex against a −0.10 line. It is not the missing cubes.**

The record already says this (`FINAL_CLOSURE_2026_12_12.md:1400-1401`, "G10c: not a data wait (0.145/0.184 dex short;
datum changes NO-DATA" / "-> D10C-READS-STANDS, still FAILS)."). This lane reproduces it exactly and prices it:
- **HUD clause.** It needs +0.145 dex (canonical) or +0.184 dex (alt) on the 105-HUD upper end. Two more resolved rows
  cannot supply that, whatever they measure. Twelve rows set to +10 dex still stand on both footings.
- **AGC 114905 clause.** It needs +0.381 or +0.420 dex on its +2 s end. That means a measured inclination of at most
  19.4° or 18.5°, against 25° to 37.7° on record, or a measured distance of at most 32.7 or 29.9 Mpc, against a flow
  distance of 78.7 Mpc (cz 5435 km/s, so a peculiar velocity of about 3,000 to 3,400 km/s).

The alt footing is never closer: it sits **0.037-0.039 dex farther below the line than canonical in every reading on
record**.

Card word (unchanged): **FAILS, NO-DATA** canonical / **FAILS, NO-DATA** alt (`README.md:27`, "| G10c | FAILS, NO-DATA |").

Check: `g10c_check.py` → `g10c_check.out`: 0 FAIL, exit 0. `G10C_MUTATE=1` → `g10c_check_MUTATE.out`: 5 FAIL, exit 1;
all three plants were caught. Run time about 9 s, one nice'd process, stored inputs only.

## 0. Four corrections to the brief (read first)

1. **The alt footing is farther from the line, not nearer.** A larger a0 predicts more acceleration, so
   Delta = log(g_obs / g_pred) falls. Alt minus canonical (`g10c_check.out:130-135`) reads:

   | reading | alt − canonical (dex) |
   |---|---|
   | HCR1 J median | −0.0370 |
   | D10c R1 median | −0.0390 |
   | R1 upper end | −0.0383 |
   | AGC 114905 central | −0.0387 |
   | ZUD1 chain P upper end | −0.0384 |
   | ZUD1 chain Z upper end | −0.0385 |

   Every route therefore reaches canonical first and alt never first.
2. **The count of 12 is no longer only "PROPOSED".** `PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md:23` and
   `MGL17_fail_survey/RESULT.md:98` say it is, but both are superseded:
   - Carl's decision 2026-12-09b (`closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md:9`, "now bind.") adopted
     PRX1 and addendum A1.
   - The same decision settled the count at line 16: "**The G10c minimum count is amended:** FRIDA II's graded objects
     (i_HI >= 35 deg, FRD1's graded set of 8) count as D10c even though there are fewer than 12."
   - So 12 binds for every route except FRIDA II, and FRIDA II's 8 graded objects count by exception.
   - Commit order: PRX1 c80879dc2c (origin fb44915e6e), then A1 9191ed2833 (origin 4dc4ae0514), then the decision
     09bcc0b94f, all on 2026-12-08 local time. Every D10c reading (QW9, QW10, QW14) came later (`g10c_check.out:52-65`).
3. **ZUD1's "REPLICATES" means the failure repeats. It is not a pass of anything.**
   - Its definition (`ZUD1_zhou_udg_independent_sample/FROZEN_CRITERIA.md:79`): "- **REPLICATES**: U(P) < -0.10 and
     U(Z) < -0.10". Its meaning (`:103`): "Form B REPLICATES and LCDM FAILS LOW in all eight: the shared fail of G10c
     repeats on galaxies that are not" Leisman's.
   - Alt "REPLICATES, ROBUST" means the low is reproduced on 112 independent UDGs in both chains.
   - Canonical "misses that line by 0.024 dex" means its chain-Z upper end is −0.0756, just above −0.10. So in the
     paper's own convention the canonical low is not cleanly replicated, and the lane word is NO VERDICT.
   - Both words were re-derived here from the stored ends (`g10c_check.out:82-83`).
4. **MGL7's two-row interval is not the frozen statistic. Its word is unaffected.**
   - MGL7 resamples without the per-row noise of the frozen `boot_median`. That noise is
     `vals[ix] + rng.normal(0, 1, n) * sds[ix]` (`closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py:37`).
   - Plain resampling gives R1 [−0.453, −0.278]; the frozen statistic gives [−0.4666, −0.2454].
   - With the frozen statistic, the two-row ceiling is −0.3287 [−0.4481, **−0.2253**] canonical and −0.3684 [−0.4857,
     **−0.2627**] alt (`g10c_check.out:103, 111`). MGL7 printed −0.2680 and −0.3056 (`MGL7.../RESULT.md:5-6`).
   - Both stand. The point medians agree.

## 1. The rule that grades G10c (admissible, adopted, in commit order)

The rule is PRX1 §5 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`), unchanged since
c80879dc2c (`g10c_check.out:66`) and adopted by the decision of 2026-12-09b.

**The datum D10c (`:192-193`).** "Resolved 2D HI (interferometric velocity fields giving kinematic inclinations and
rotation curves) for HUDs of the 105, at least 12 objects, plus AGC 114905's measured inclination and distance from such
data."

**The statistic (`:198-201`).** "`hcr1.py` unchanged, the J corner, except that each resolved object's measured
inclination and R_t replace the population values for that object. Line -0.10 on the 105-HUD upper 95 % end, and the same
line on AGC 114905's own interval. … Information only: the resolved subset alone."

**The word (`:203`, `:211`).** "G10c PASSES only if both the HUD median and AGC 114905 reach the line." The row today
reads "| no D10c (today) | | FAILS | SHARED FAIL |".

**QW10's implementation (`QW10_HI_ARCHIVE/FROZEN_CRITERIA.md:164-167`, 660b4a4af9).** It reads the line on R1's upper
95 % end and on R4's +2 s end. It counts "measured distance" as non-flow.

QW10's criteria (12-12) keep the floor at N ≥ 12 and do not mention the FRIDA II exception. That costs nothing today,
because no FRIDA II datum exists.

## 2. QA — an admissible reading under which G10c passes?

**Canonical: NO. Alt: NO.** Per footing, the admissible readings are:

| reading (admissible because) | canonical | alt | word |
|---|---|---|---|
| PRX1 §5 today, no D10c (`:211`) | FAILS | FAILS | FAILS, NO-DATA |
| D10c statistic on the admissible objects: R1, measured i and R_t, 10 rows substituted (QW9 / QW10 under PRX1, both after adoption) | −0.3472 [−0.4666, **−0.2454**] | −0.3861 [−0.5049, **−0.2836**] | STANDS / STANDS (`g10c_check.out:76, 79`) |
| AGC 114905's own interval, R4: i 31°, D 78.7 Mpc, M/L ×0.5 | −0.7190, +2 s **−0.4810** | −0.7577, +2 s **−0.5196** | STANDS / STANDS (`:80-81`) |
| HCR1's own word, HCR1 criteria 49ccb0a895 before its result ee951d7590 | −0.4221 [−0.5017, **−0.2848**] | −0.4590 [−0.5400, **−0.3229**] | STANDS / STANDS (`:75, 78`) |
| QW10 variants R1b, V2, V3, R2 (`QW10_HI_ARCHIVE/REPORT.md:108-113`) | all stand | all stand | — |
| FRIDA II route (decision item 6) | not on record; would substitute **0 rows of the 105** (`:95`) | same (`:99`) | cannot move the HUD clause |

**Why the FRIDA II route cannot move the HUD clause.**
- The FRIDA objects are Leisman HUDs, but HIW1 removes them from the 105 (`hiw1.py:160`, "if nm in T2: FRL[nm] = …;
  continue").
- Checked here: 10 FRIDA rows are in Leisman's table and 0 of them are in the 105 (`g10c_check.out:73`).
- The D10c statistic replaces values only for rows of the 105. So FRIDA II's graded 8 would meet the count by decision
  but change nothing in the HUD median. Its reading would stay at R1, which STANDS.
- How non-105 objects should enter the statistic is not written anywhere. That is a gap in the adopted rule, and only
  Carl's decision can close it.

## 3. QB — a datum already in hand that supplies D10c, or part of it?

**Canonical: NO. Alt: NO.** This is footing-free: the datum is a count and a distance class.

**Resolved HI on record.**
- QW10 parsed 24,134 FITS files and found 34 spectral cubes. Only Gault+2021's 11 VLA cubes resolve to the 105 plus AGC
  114905. That gives **10 strict, 11 permissive** (`QW10_HI_ARCHIVE/REPORT.md:21-22`).
- Gault's twelfth target, AGC 198596, was never imaged (`:66-69`).
- VLA 17A-210: **0 of 40 EBs restored, 0 cubes** (`QW14_VLA17A210/REPORT.md:134`). Nine of its ten targets are
  already counted, so its ceiling is **11 strict** (`:20`).
- FINAL_CLOSURE §48 says "295.2 GB raw SDM on disk" (`:1067`). QW14 says the 295.2 GB is NRAO's size estimate for the
  restore requests, and that nothing is on disk.

**Zhou et al. 2026 (ZUD1, 112 FAST/ALFALFA UDGs).**
- These are single-dish widths and optical shapes, "Neither is a rotation curve" (`ZUD1.../RESULT.md:125`).
- None of the 112 is among the 105 (K4).
- So they supply no part of D10c.

**Other material on record.** FRIDA I gives Σ_HI profiles with no rotation curves. MALS AGC 748816 is one node, so it
counts as permissive only. Shi+2021's AGC 242019 is not a row of the 105. Mirashi gives channel widths. None qualifies
(`QW10_HI_ARCHIVE/REPORT.md:71-75`).

**AGC 114905.**
- **Inclination: present.** Five measurements, 25 ± 4 to 37.7 ± 4.2°.
- **Distance: absent.** All six candidates on record are flow, grid or model-fit values (`g10c_check.out:91`).
- The newest is FRIDA I's 75.7 ± 5.2 Mpc, "a Hubble-flow column" (`deepseek_push/AGENTS_2026_12_19_DATA_WAIT_SWEEP/SWEEP_2026_12_19.md:90`).

So one half of the AGC clause is in hand, and nothing else.

## 4. QC — what is missing, with "the count is missing" kept apart from "the offset fails"

**(a) The count is missing (NEW DATA). This only turns NO-DATA into a readable word.**
- What is needed: two more strict resolved HUDs of the 105, or FRIDA II's graded 8 by Carl's exception.
- Who produces it: radio-interferometer teams. Candidates are the FRIDA team's kinematics paper (FRIDA II), a processed
  VLA 17A-210 product (which adds at most 1), or WALLABY / MIGHTEE / MeerKAT or a new VLA programme on the 105
  (`QW10_HI_ARCHIVE/REPORT.md:189-190`).
- Earliest date on record: FRIDA II "about 2027 (inferred)" (`PRX1_ADDENDUM_A1…:9`). No other date is on record.

**(b) AGC 114905's redshift-independent distance is missing (NEW DATA).**
- Who could measure it:
  - a TRGB distance from HST or JWST (`QW10_HI_ARCHIVE/REPORT.md:183`);
  - an EPM or standardized-candle distance from SN 2025nbh, "the one live route, a Type II in the" outskirts
    (`SWEEP_2026_12_19.md:83`), which needs light-curve and spectra holders to publish. No value exists.
- At cz 5435 km/s, TRGB lies far beyond the distances where it is routinely used. That is a remark, not a record
  datum.

**(c) The offset itself fails. This binds, and it is not a missing datum.** With D10c present and today's numbers, the
word is FAILS (D10c reads STANDS) on both footings, in both clauses (`g10c_check.out:92, 96`).

The HUD clause, R1 base with the frozen statistic (`:102-117`):

| route to the line | canonical | alt |
|---|---|---|
| uniform shift needed | +0.1454 dex | +0.1836 dex |
| rows of the 105 already at or above −0.10 | 22 | 17 |
| lowest 12 rows set to +10 dex | upper end −0.1042, stands | upper end −0.1426, stands |
| rows to move to +10 dex, lowest first | 13 | 16 |
| rows to move onto the law (Delta = 0), lowest first | 21 | 25 |

A D10c that meets its floor adds 2 rows, so it **cannot pass the HUD clause on either footing whatever it measures**.
This is order-statistic arithmetic, not a Lean proof. Only resolved data on many more HUDs, all reading high, could.

The AGC clause needs +0.3810 dex (canonical) or +0.4196 dex (alt) on the +2 s end:

| route | canonical | alt | on record |
|---|---|---|---|
| measured inclination | ≤ 19.4° | ≤ 18.5° | 25-37.7°; the lowest, 25 ± 4, reads +2 s −0.3092 / −0.3479 |
| measured distance | ≤ 32.7 Mpc | ≤ 29.9 Mpc | flow 78.7 Mpc |
| implied peculiar velocity | 3013-3229 km/s | 3219-3417 km/s | H0 74 to 67.4 (`:106, 114`) |

A measured distance near the flow value would fill the clause and still read STANDS.

**(d) Is it a proven NO-GO? No.** No proof on record closes every admissible reading. FINAL_CLOSURE §22 withdrew
"proved-impossible" (`:428-445`). The arithmetic above is a bound on data, not a theorem. FXG10 and its addendum A1
closed the theory routes (NO ROUTE; tide key NO KEY).

## 5. NEEDS DECISION — the only paper route, and why it is post hoc

A pass by rule change needs **two** of Carl's decisions on each footing, because PREREG `:203` needs both clauses.

**For the HUD clause, a different statistic.**
- **Canonical, option 1.** ZUD1 chain Z on the Zhou sample. Its upper end is −0.0756, which reaches (`g10c_check.out:121`).
  - It would change `PREREG_OPEN_ROWS.md:192-193`: the sample would no longer be "HUDs of the 105", resolved.
  - It would change `:198-199`, the `hcr1.py` J corner.
  - The ZUD1 lane itself calls chain Z "closer to a favourable bound for the law than to a central estimate"
    (`ZUD1.../RESULT.md:127`).
- **Both footings, option 2.** R3, the resolved subset alone (n = 10). Its upper ends are +0.1229 and +0.0847, which
  reach (`:120, 124`).
  - It would change `:200-201` ("Information only: the resolved subset alone").
  - QW10 calls R3 "a power statement, not a pass" (`QW10_HI_ARCHIVE/REPORT.md:120-121`).
- **Not an option.** On the alt footing ZUD1 chain Z stands (−0.1142), and the HCR1 J+ corner stands on both footings
  (−0.1530 / −0.2040).

**For the AGC clause, drop it or admit a fitted inclination.**
- The rule to change is `:193`, "measured inclination and distance", together with `:199-200` and `:203`.
- The only reading on record that reaches is Lelli's fitted i = 15°: +2 s +0.1167 (canonical) and +0.0780 (alt), central
  −0.1214 / −0.1600 (`g10c_check.out:109, 117`).
- HCR1 excluded it as "a fit, not a measurement" (`HCR1_hud_joint_corner/RESULT.md:46`). It is a fit of a MOND-type law,
  so admitting it would grade the law on its own fit.

**Why none of this is admissible today.** Every one of these numbers is already on record. By RHOC2 §1 QA, a reading
"chosen after its number was seen" is not admissible. A decision now could bind only future data, or would have to be
disclosed as post hoc, as G13a's re-registration was. Like for like: LCDM's R1 + NFW on HCR1's chain also fails, at
−0.361 [−0.495, −0.265] (`PREREG_OPEN_ROWS.md:189`). That is a SHARED FAIL, information only.

## 6. The §2 checks (a fail is checked as hard as a pass)

1. **Reproduced.** All match the record exactly (`g10c_check.out:71-83`):
   - HCR1 J and D10c R1 via the frozen `boot_median` with per-row noise. The per-row s was rebuilt from Leisman's table
     as in `hiw1.py:153-164`, in the same row order as `hcr1_table.csv`. Difference 0.0.
   - AGC 114905 R4 via an SI re-implementation of `hcr1.py:215-222`. Difference ≤ 2.2e-16.
   - QW9's results file matches QW10's sha256 pin.
   - ZUD1's words re-derived from its stored ends.
2. **Frozen lines quoted verbatim and checked at file:line.** 47 pins, all PASS (`g10c_check.out:3-49`). They include
   PREREG `:184-211, 348`, A1 `:22-23`, the decision `:9, 16`, QW10 criteria `:164-167`, the QW10 report, QW14, HCR1,
   ZUD1, FINAL_CLOSURE `:445, 1400-1401`, MGL7, MGL17 and `README.md:27`.
3. **Commit order.**
   - HCR1 criteria come before its result.
   - PRX1, then A1, then the decision, then QW9 and QW10 criteria and results: the rule precedes every D10c reading.
   - ZUD1's criteria come before its data. ZUD1 is a test lane that "moves no gate word (that is Carl's decision)"
     (`FROZEN_CRITERIA.md:4`), not a G10c rule.
   - PREREG, the decision and the QW10 criteria are unchanged since their commits (`g10c_check.out:52-68`).
4. **Mutation.** `G10C_MUTATE=1` (`g10c_check_MUTATE.out`) caught all three plants:
   - a wrong excerpt ("at least 10 objects"), caught at `:7`;
   - a wrong alt a0, caught at `:81`, which also trips the ordering check at `:136`;
   - a datum-present world with both clauses moved past the line by margin × 1.1, which flips FAILS to PASSES on both
     footings, caught at `:139-142`. The alt branch of this plant carries the planted a0, so canonical is the clean flip.
   - Exit 1.
   - The grader's outcome table is also checked in normal mode: no D10c → FAILS; both reach → PASSES; one stands → FAILS.

## 7. What would flip this row, on which footing, at what price

- **Canonical.** Two things are both needed:
  - resolved 2-D HI for at least 13 more of the 105 reading far above the line, or 21 landing on the law — more than
    D10c's floor;
  - a measured AGC 114905 inclination ≤ 19.4°, or a measured distance ≤ 32.7 Mpc (a peculiar velocity of about 3,100 km/s).

  Otherwise two post-hoc decisions (§5).
- **Alt.** The same, with 16 rows (25 onto the law) and i ≤ 18.5° or D ≤ 29.9 Mpc. Only R3 offers a paper route for the
  HUD clause on alt.
- **Neither footing** flips on the arrival of D10c as written. The twelfth cube or FRIDA II plus a measured distance
  would move NO-DATA to D10C-READS-STANDS, which is still FAILS.

## 8. Record inconsistencies noticed (nothing edited)

- `README.md:127-128` lists "a measured distance for AGC 114905 for G10c" (with the twelfth cube) under "What decides
  next". On today's numbers that datum decides FAILS. The record's own correction is `FINAL_CLOSURE…:1400-1401`.
  `README.md:27` also omits the FRIDA II count exception.
- `MGL17…/RESULT.md:98` and `PRX1_ADDENDUM_A1…:23` call the count PROPOSED. Decision 2026-12-09b item 6 settled it.
- `MGL7…/RESULT.md:5-6` gives intervals from plain resampling, not the frozen statistic (§0.4). Its word is unaffected.
- `FINAL_CLOSURE…:1067` says the raw SDM is "on disk". `QW14…/REPORT.md:134` says 0 of 40 EBs were restored.
- The adopted FRIDA II exception has no rule for how non-105 objects enter the 105-row statistic (§2).

## 9. Public-status check (no data fetched)

On 2026-12-21 one web search ("FRIDA II gas-rich ultra-diffuse galaxies HI kinematics rotation curves MeerKAT VLA
arXiv") returned no FRIDA II paper.
- The latest in the series is still FRIDA I, https://arxiv.org/abs/2611.14635, already on record.
- Another hit, arXiv 2609.10700, is already on record (`closure_2026_11_19/UDL1_udg_kinematics_literature/NOTE.md`).
- This is a single search, not a sweep. The last full sweep was 2026-12-19 (`SWEEP_2026_12_19.md:251`), which found G10c
  NOT ARRIVED on both halves.

## Files

- `g10c_check.py`: check script. Stored inputs only. Read-only `git log`.
- `g10c_check.out`, `g10c_check.json`: the normal run, 0 FAIL, exit 0.
- `g10c_check_MUTATE.out`, `g10c_check_MUTATE.json`: the mutated run, 5 FAIL, exit 1.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
