# HFG1 departures

All were found after the criteria were committed (origin a002f8b038). An independent Opus review of `hfg1.py`, read
against the criteria, KSY1, ISO1, KSI1 and KRR1, found D1-D9; it judged the script faithful and found nothing that could
change a word or a check. D10 was written after the run, on the lead session's relay of a review of the KIL1 draft. No
departure changes a word, a check or a number of a reading.

## D1 (MINOR, review): a linear fallback the criteria do not provide for

- If any amplitude or replicate amplitude were <= 0, W-B and the half-split null would fall back to a linear Delta.
- It never fired: every W-B row reads `kind` = log (`hfg1.json`), and the half-split ran in log.

## D2 (MINOR, review): the covariance is held fixed across replicates

- In W-B and the half-split, each leave-one-out replicate is graded on the full-sample covariance.
- The criteria say "models fixed" and name no covariance for the replicates. This is the standard choice, and KSY1's
  `rung()` makes it too.

## D3 (MINOR, review): what the calibration twin can show

- The criteria do not name the twins' covariance. The script draws the noise from C_HF230 and grades with C_HF230.
- So the calibration twin tests only the grade's consistency with itself. Its expected pass rate is about 0.78, and it
  read 0.775 on both footings, so it has little power.
- The bite twin is unaffected: it fails 1.000 of 400 draws on both footings.

## D4 (MINOR, review): the nesting part of KA-sets is true by construction

- All three cuts come from the same `dmin` array, so the nesting test cannot fail.
- Only the three size checks have bite, and they pass.

## D5 (MINOR, review): two copied keys in the recount files

- The HF345 and HF460 recount files copy `zb` and `mlim` from HF230's file (`sls1_nb.npz`) rather than recompute them.
- KSI1 does the same, and KRR1's harness never reads these keys.

## D6 (MINOR, review): what the "KSY1 cov" column of the chi^2 anatomy holds

- That column pairs KSY1's covariance with KSY1's additive data vector, as KSY1 read it.
- It does not pair KSY1's covariance with this lane's own data vector. RESULT.md says so.

## D7 (MINOR, review): T3 is not printed beside the W10 information row

- Section 6 asks for W10 "beside KSY1's T3". The script prints only W10 on this lane's own form.
- RESULT.md sets KSY1's T3 numbers beside it (from `ksy1.json`).

## D8 (note, review): kappa_b's uncertainty is not in C_S

- kappa_b is fixed from W10's inner profile, so its own error is not propagated.
- It cancels in W-B's Delta log A. In W-A's inner groups it slightly understates sigma.

## D9 (stricter, review): KRR1's known answers are gated on all four builds

- KRR1's KA1-KA5 are gated on all four builds, although section 5's table does not list them. All four pass.

## D10 (POST HOC information, after the run): `hfg1_info_model.py`

- **Why it was written.** The lead session relayed an independent review of the KIL1 draft note
  (`closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/REVIEW_INDEPENDENT.md`, origin 7cbc8ddd57, findings 3
  and 6). Those findings question how much of KSY1's host-free drop is the model, and whether the model already carries
  the selection on projected environment.
- **What it computes,** on KSY1's ratio form and KSY1's covariance:
  - the split of KSY1's host-free Delta G1M into a data part and a model part;
  - the share of each set's model that is the neighbour term a1, at G1M and at G3M.
- **Outputs:** `hfg1_info_model.out` / `.json`, log `run_hfg1_info_model.txt`.
- It sets no word and is reported in RESULT.md as information.
