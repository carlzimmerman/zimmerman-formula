# RHOC2 / R21 RESULT — the Lyman-alpha forest at matter level, the older gate (scorecard row 21; NOT a card row)

**R21 (off-card) — canonical: PASS-AVAILABLE; alt (critical density): NO-GO under the frozen rules (6.37 against
the line 4, reproduced and certified; no datum can move it), so only NEEDS DECISION routes remain: retire row 21
(`closure_2026_11_29/OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md:19`) or change rule 6's integer
(`closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:11`).**

Plainly: on the critical-density footing R21 is **a live fail**, not a retired gate and not nothing. It sits off the
card and is the older of the record's two forest rows. The record grades the forest itself at flux level (row 22), and
there the alt footing holds, fragile. Carl was offered retiring row 21 on 2026-11-29, before he placed its words. The
draft he approved kept the row (PASSES / FAILS). His P9 decision of 2026-12-03 lists the alt matter-level forest among
the fails that still stand. No decision since has changed that.

Record's current word, unchanged: scorecard row 21 **PASSES / FAILS** (canonical / alt)
(`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:178`), placed on 2026-11-29 by Carl's decision 11-29c.
It is not one of the seventeen card rows. RHOC1 (`closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md:81`) calls
it the one standing, certified, alt-only fail off the card. This lane confirms that.

Check: `r21_check.py` → `r21_check.out`, **0 FAIL**, exit 0. It checks 44 pinned excerpts, the number three ways,
the words, the mutation flips, commit order and status counts. `R21_MUTATE=1` → `r21_check_MUTATE.out`,
**3 FAIL, exit 1**: a planted frozen line (≤ 5), a planted alt number past the line and a planted canonical number past
the line are all caught. Re-run: `r21_rerun.py` → `r21_rerun_<footing>.json/.out`, one nice'd process per footing
(106 s / 90 s), using stored inputs only, with nothing written outside this folder.

## 1. What 2.87 and 6.37 are (Q1)

**The statistic.** A Δχ² on DESI DR1 P1D: 755 points, 12 redshift bins from z 2.2 to 4.4, full covariance, md5
33d7fc21bfd3d745ed71a0bbe80ca433 (checked OK in the re-run). It is not a d_cold, and it is not a flux-level number. In
the record's pipeline (`closure_2026_11_09/SS1_self_shielded_conversion/ss1_cosmo.py:236-237`):

- r = the line-of-sight projection of P_lin × R_cold, divided by that of P_lin;
- d = (r − 1) × P_data;
- Δχ² = dᵀ C⁻¹ d.

R_cold(k, z) = R_tot / R_bar is the matter power of form B's layout over the reference layout's in the record's halo
model (CFG556 plus FRZ1's z-evolution). It enters as an amplitude ratio:

> `closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md:54` "ratio on the pipeline's (KG, ZG) grid is sqrt(R_cold(k / h_B, z_i))"

There is no gas physics. The data values enter only as the amplitude P_data. So the number measures **how far form B's
matter power departs from the cold reference, in units of DESI DR1's errors**. It is not a fit to the data.

**The layout: Ec3 = rule 6 with k = 3.**

- Inside the third caustic R_3 (0.47 to 0.51 R_fold at z 2.2 to 4.4), the cold component is the law's own halo,
  unscaled.
- Outside R_3, XJ1's exact junction applies.
- Above v*(z), the reference layout applies at every radius.

The case was added by XJ1's Amendment A5 (`AMENDMENT_A5.md:48`, "Reported: matter level and lensing G4 for Ec2 and
Ec3"). That is the adopted junction of form B:

> `OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:11` "**Rule 6 of form B is adopted, with the integer k = 3.**"

The adoption stands (11-29b). FRZ1's 12-08 closure sheet carries it: "rule 6 adopted 11-29; P9". A search of Carl's
decision files from 12-01 to 12-21 finds none that changes k or the junction.

**The frozen line.** GTL1 `LEDGER.md:94` said the line was "not quoted in the row's sources". It is here. There is no
line written for Ec3; Ec3 inherits the forest lane FRZ1's line through the record's convention. Note the name
collision: this FRZ1 is `closure_2026_11_10/FRZ1_forest_redistribution_at_z/`, not the 12-08 record freeze.

> `closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md:56` "gate **Delta chi^2 <= 4**"
>
> `…/FROZEN_CRITERIA.md:60` "**FOREST ROW HOLDS:** Delta chi^2 <= 4 in reading L. **FOREST ROW FAILS:** > 4."
>
> `closure_2026_11_13/JNT2_crossing_speed_joint/FROZEN_CRITERIA.md:45` "(FRZ1's gate, FZS1 halo model, Delta chi^2 <= 4)"
>
> `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/FROZEN_CRITERIA.md:154-155` "**Matter level, the record's convention:** each E case through JNT2's G1 route" … "`forest_eval`, gate 4), with the word PASS or FAIL beside the number"

GTL4 already certified against FRZ1's line 60 (`closure_2026_12_04/GTL4_every_failing_row_in_lean/LEDGER.md:49`,
`GTL4.lean:327` `R21_alt`). GTL3 certified the canonical side (`GTL3 LEDGER.md:53`).

**The numbers, three ways** (`r21_check.out`, section N):

| footing | record (XJ1, `xj1_matter3_<f>.out:5`) | blind build (XJ1R's own code, `xj1r_grade_<f>.out:31`) | re-run here | line | word | margin |
|---|---|---|---|---|---|---|
| canonical | 2.87212 | 2.87230 | 2.87212 | ≤ 4 | PASS | +1.128 (0.718 of the line) |
| alt (critical density) | 6.36842 | 6.36874 | 6.36842 | ≤ 4 | FAIL | −2.368 (1.592 of the line) |

The re-run's anchor reproduces JNT2's stored values exactly: FZS1's junction at f 3 gives 1.9898 / 6.4321.

**Where the alt fail lives, per bin** (each bin's own covariance block; re-run):

| z | 2.2 | 2.4 | 2.6 | 2.8 | 3.0 | 3.2 | z ≥ 3.8 |
|---|---|---|---|---|---|---|---|
| canonical | 0.849 | 0.671 | 0.425 | 0.265 | 0.188 | 0.099 | ≤ 0.002 per bin |
| alt | 1.918 | 1.531 | 0.842 | 0.601 | 0.425 | 0.221 | ≤ 0.003 per bin |

The departure is a deficit of small-scale matter power. The 1D ratio runs from 0.977 to 1.0003 on alt and from 0.985 to
1.000 on canonical.

**Footing match.** The harness's alt a0 is 1.1312e-10 (`cfg556_halo_model.py:48`). RHOC1's critical-density value is
1.131203541e-10, a relative difference of 3.1e-6. The number scales about as a0^4.2, so the difference moves Δχ² by
8e-5.

**At P9.** The number was computed at v3s's stiffness. It is carried at P9, not recomputed, by STF2
(`STF2_stiffness_head_to_head/FROZEN_CRITERIA.md:57`, "matter level 2.87 PASS canonical / 6.37 FAIL alt") and by
Carl's P9 decision:

> `closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md:38` "KiDS S8 and the rows that already failed (alt matter-level forest, scorecard rows 20, 25, 36) still fail."

## 2. Status: live, off the card, never retired (Q2)

| date (commit) | what happened to row 21 | pin |
|---|---|---|
| 11-11 09:26 (1835d8fb7d) | FRZ1's forest line frozen | FRZ1 `FROZEN_CRITERIA.md:56,60` |
| 11-14 10:40 / 11:19 / 11:41 (ef8ccdde98 / ed8c276b92 / c9e34d8206) | XJ1 freezes "gate 4" for its reported matter-level chain; A5 adds Ec3; the Ec3 numbers land. In XJ1 they are never a label: "Reason it is not the label: since FRZ4 the record grades the forest row at flux" | XJ1 `FROZEN_CRITERIA.md:154-156` |
| 11-29 14:46 (4853c8f520) | rule 6 adopted with k = 3; the matter-level 2.87 / 6.37 was disclosed after the answer, and the adoption stood (11-29b) | `OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:11,49` |
| 11-29 20:05 (c3b809bc2c), scorecard 20:09 (41eb929f95) | **Carl's decision 11-29c places row 21 PASSES / FAILS.** He was told "row 21 could be retired, since the record grades the forest at flux level" (`:35-36`). The decided draft (e10f40272b, sha256 95bf4da8…, the hash the decision cites, checked) puts retirement as the alternative: "that would remove a pass on canonical and a fail on alt together" (`DRAFT_WORDS.md:175-176`) | `OWNER_DECISION_2026-11-29c…md:19`; `SCORECARD.md:178,258` |
| 12-02 16:06 / 18:12 (3b1e61673c / 27126ce5b1) | ARA3's gate list (G0-G15) has no forest gate (0 occurrences). Its table lists R21 under "Rows of the record outside G0-G15 that read FAILS for form B (the name does not require them; listed because the record carries them)" | ARA3 `FROZEN_CRITERIA.md`; `formB_full_gates/TABLE.md:79,84-85` |
| 12-03 06:22 (e02cac81c8) | Carl's P9 decision: the alt matter-level forest "still fail[s]" | `OWNER_DECISION_2026-12-03d…md:38` |
| 12-04 22:00 / 22:10 | certified in Lean: `R21_canonical` (2.87 ≤ 4), `R21_alt` (4 < 6.37), twins fail | GTL3 `LEDGER.md:53`; GTL4 `LEDGER.md:49`, `GTL4.lean:327` |
| 12-05 08:32 (485480116a) | RTS1: "not a gate; at matter level (the older gate) it PASSES canonical and FAILS alt"; LCG1 lists it among form B's fails | RTS1 `FORM_B_RELATIVISTIC_THEORY.md:212`; LCG1 `TABLE.md:87` |
| 12-08, 12-12 | not mentioned: the closure sheet's seventeen rows have no forest (its two forest lines are PA21's alternative completion); FINAL_CLOSURE has 0 occurrences | `FRZ1_record_freeze/CLOSURE_SHEET.md:80,94`; `FINAL_CLOSURE_2026_12_12.md` |

Reading of the record:

- **"Not a gate"** (RTS1, ARA3) means not a row of the card. It does not mean retired.
- **Not superseded.** The flux-level row (22) is carried beside row 21, not in its place: "This is the older gate, with
  no gas physics; the record grades the forest at flux level (row 22)." (`SCORECARD.md:178`).
- **Never retired.** The one decision that weighed retirement kept the row.
- **Not re-computed** since 11-14, and not re-graded since 12-05.

## 3. QA, QB, QC per footing (Q3)

### Canonical: PASS-AVAILABLE

- **QA: yes.** The record's adopted reading of row 21 (frozen §1 (ii); `SCORECARD.md:178`, Carl's decision 11-29c)
  passes, verified as frozen §2 requires:
  1. Reproduced: 2.87212 against the record's 2.87212. The blind build gives 2.87230.
  2. The frozen line is quoted verbatim (FRZ1 `:56`, `:60`; XJ1 `:154-155`).
  3. Commit order: the line (11-11) and XJ1's "gate 4" (11-14 10:40) both precede the Ec3 number (11-14 11:41).
  4. Mutation: 2.8721 → 4.1128 flips PASS to FAIL.
- Disclosed: the Ec3 case is post hoc. A5 was chosen after the frozen cases' matter-level numbers had been seen, from a
  family of two. k = 3 was adopted after these numbers existed. The scorecard itself calls this pass "neither blind nor
  a hit" (`SCORECARD.md:236`).
- QB and QC: not needed.

### Alt (critical density): NO-GO under the frozen rules; NEEDS DECISION to remove the fail

**QA: no.** No admissible reading passes:

- **(i)** The frozen line reads FAIL: 6.368 > 4. That is reproduced three ways and certified (GTL4).
- **(ii)** The record's adopted reading is FAILS (`SCORECARD.md:258`, "on alt, the forest at matter level (21, 6.37
  against 4; the older gate)"; ARA3 `TABLE.md:85`; `OWNER_DECISION_2026-12-03d…md:38`).
- **(iii)** The flux-level row is not a registered successor. Row 22 holds on alt: XJ1 0.691 (0.052); blind XJ1R
  1.141 (0.595), `RESULT_BLIND.md:24`, "FOREST ROW HOLDS AT FLUX LEVEL, FRAGILE (lam_x0.5)", reading 47.5 at half the
  gas smoothing scale. But no frozen criterion, pre-registration (PRX1 and its addenda: 0 forest entries) or decision of
  Carl's makes row 22 replace row 21 or carries its word to row 21. XJ1's "since FRZ4 the record grades the forest row
  at flux level" is a lane's reason for not labelling the matter-level number. It is not a retirement. Using row 22 for
  row 21 **would need rule change**: `OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md:19` "| 21, forest at
  matter level | PASSES TRIVIALLY | PASSES / FAILS |".
- **(iv)** FRZ1's brackets cannot move a label (`FROZEN_CRITERIA.md:64-66`: "the label itself does not change"). None
  was run at Ec3.
- **(v)** FRZ5's refit of gas nuisances is a post hoc reading, and the record's gate "fits no gas parameter"
  (`SCORECARD.md:179`). It **would need rule change** at FRZ1 `FROZEN_CRITERIA.md:56`. It was never computed at Ec3.

**QB: no.**

- The frozen datum, DESI DR1 P1D, is in hand (`_external_data/desi_dr1_p1d_qmle/`, md5 OK) and is the datum that
  fails.
- The other forest datum in hand, Boera 2019's P1D (`_external_data/boera2019_p1d/`, z 4.2 to 5.0), is not the frozen
  datum (FRZ1 `:55` names DESI DR1 by md5). It also covers only redshifts where the alt departure is ≤ 0.003 per bin, so
  it would pass by having no power, and the choice would be made after seeing the number. Not admissible.

**QC: what is missing.**

- **NEW DATA: none can do it.** The statistic is dᵀC⁻¹d of a model-minus-reference difference. A more precise forest
  P1D (any later DESI release) holds it or raises it for the same layout. Only a less precise datum could lower it, and
  the line names DR1. This is reasoning from the formula at `ss1_cosmo.py:237`, not a computation.
- **CARL'S DECISION**, any one of:
  - **(a) Retire row 21.** Changes `OWNER_DECISION_2026-11-29c…md:19` and `SCORECARD.md:178`. It removes the row; it
    does not create a pass. It also deletes canonical's pass (`DRAFT_WORDS.md:176`). It would be taken after the number
    is known, and it was offered and declined once (11-29c).
  - **(b) Change rule 6's integer.** Changes `OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md:11`.
    - k = 2 is worse: 19.04 / 8.15.
    - k = 4 has never been graded for the forest at either level ("The forest was run for k = 1, 2 and 3 only; nothing
      is claimed about it at k = 4", XJ1 `RESULT.md:236-237`). Nor has any other row.
    - The change re-opens rule 6 on both footings for every row, and it is post hoc.
  - **(c) Change the matter-level gate** (for example a gas-nuisance refit). Changes FRZ1 `FROZEN_CRITERIA.md:56`.
    Post hoc, and never computed at Ec3.
- **PROVEN NO-GO, within the frozen rules.** The arithmetic is certified (`GTL4.lean:327`, twin fails) and the number
  is reproduced here. Premises:
  - P1, the frozen line (FRZ1 `:56,60`; XJ1 `:154-155`);
  - P2, DESI DR1 P1D (FRZ1 `:55`);
  - P3, the record's halo model, inherited: CFG556 with FRZ1's z-evolution. Tinker 2008 and Duffy 2008 are marked
    "from memory: PROVISIONAL" (FRZ1 `:30,32`), and the turnaround interpolation is a named form choice (`:35`). Not
    bracketed at Ec3;
  - P4, rule 6 with k = 3 and XJ1's exact junction (Carl's decision 11-29);
  - P5, row 21 kept as a row (Carl's decision 11-29c);
  - P6, alt a0 = 1.1312e-10;
  - P7, P9 stiffness (Carl's decision 12-03d), with the number carried rather than recomputed.

  P4, P5 and P7 are decisions that could be revisited. P3 is inherited and PROVISIONAL, and a corrected halo model
  would need a new frozen lane.

## 4. What would flip it, on which footing, at what price

- **Alt → no longer a fail.** Only by a decision of Carl's:
  - (a) Retire row 21. Price: reverses the 11-29c placement after the number is known, and removes canonical's pass
    with it. The forest is then graded only at flux level, where alt holds, FRAGILE.
  - (b) Change k. Price: rule 6 re-opened and every row re-graded on both footings. The forest number at k = 4 is
    unknown.
  - (c) Change the gate convention. Price: post hoc, at FRZ1 `:56`.

  There is no data route.

  Interpolated in log a0 between the two computed footings (not computed, and no footing on record sits there), the
  line falls at a0 ≈ 1.013e-10. The alt footing is 1.117× that.
- **Canonical → fail.** Δχ² would have to rise by 1.13, about 39 %. Nothing on record is near that (ARA3 `TABLE.md:84`,
  "nothing near").

## 5. The price R21 puts on the critical-density footing (Q4)

**A live fail, off the card: one standing, reproduced, Lean-certified alt-only fail of the older matter-level forest
row.** It reads 6.37 against 4 on the critical-density footing, where canonical reads 2.87, a pass.

It costs nothing on the card, because the card has no forest gate. The forest as the record grades it today (flux
level, row 22) holds on both footings, fragile to the gas smoothing scale. But R21 is not retired. Carl kept it on
2026-11-29 with retirement in front of him, and listed it as standing on 2026-12-03. Removing it needs his decision,
taken after the number and costing canonical's pass with it. No new datum can remove it.

## Files

`r21_rerun.py`, `r21_rerun_canonical.{json,out}`, `r21_rerun_alt.{json,out}`, `r21_check.py`, `r21_check.out`,
`r21_check_MUTATE.out`, `RESULT.md`. Not done: no bracket of FRZ1's list was run at Ec3, and k = 4 was not computed
(both would be new, post hoc readings).

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
