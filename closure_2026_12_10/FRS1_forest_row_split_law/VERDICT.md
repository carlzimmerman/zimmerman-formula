# FRS1 stage 1 verdict: the forest row at matter level with the action's own growth law

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Cold dark energy. Criteria: `FROZEN_CRITERIA.md` (commit ea1b2927ea, committed alone).

## Words

| line | word |
|---|---|
| lane word, as frozen | **NOT EVALUABLE** (mutation M1 misses its frozen line on the stricter reading; see below) |
| disclosed beside, not the lane word | on the other reading of M1 the word is FOREST ROW HOLDS AT MATTER LEVEL (split law), k* = 30 per Mpc |
| known answers | KA1 to KA6 all PASS |
| one-line finding | No member with a constant comoving Jeans wavenumber up to 20 per Mpc escapes FAIL in the record's own matter-level forest class, with the split law or without it; 30 is UNDECIDED; the control passes. |

## Why the lane word is NOT EVALUABLE

The frozen line for M1 reads: the planted error must move KA3's 0.942 by more than 0.01. The planted error moves the
computed value from 0.942435 to 0.932267: 0.010169 against the computed value, 0.009733 against the printed 0.942.
The criteria do not say which; the stricter reading is taken, as in EGR1, so M1 does not bite and the frozen rule gives
NOT EVALUABLE. M2 and M3 bite. This is a defect of the lead's criteria (a line set too close to the effect), not of the
numbers: the known answers pass, both runs are byte-reproducible, and the lead's re-run gives the same four output files.

## What was found (split arm, variable A = total matter; T^2 at k5 = 4.62 h/Mpc, z 3 / z 2)

| k_c per Mpc | class H1 | class H2 | graded | T^2(k5) H1 | T^2(k5) H2 |
|---|---|---|---|---|---|
| 0.7 | FAIL | FAIL | FAIL | 0.0150 / 0.0122 | 0.0031 / 0.0025 |
| 1 | FAIL | FAIL | FAIL | 0.0182 / 0.0148 | 0.0041 / 0.0033 |
| 5.67 | FAIL | FAIL | FAIL | 0.3594 / 0.3400 | 0.2687 / 0.2539 |
| 14.2 | FAIL | FAIL | FAIL | 0.8182 / 0.8093 | 0.7751 / 0.7665 |
| 20 | FAIL | FAIL | FAIL | 0.9018 / 0.8967 | 0.8771 / 0.8721 |
| 30 | UNDECIDED | UNDECIDED | UNDECIDED | 0.9546 / 0.9521 | 0.9427 / 0.9403 |
| 1e4 (control) | PASS | PASS | PASS | 1 / 1 | 1 / 1 |

The full table (15 members, every bin, both variables, both arms, both harnesses) is in `frs1.out`; a summary in
`NUM_RESULT.md`. Beside: k* is 30 in each harness alone and in the single-fluid arm; on variable B (the gas) it is 20 in
the split arm and 30 in the single-fluid arm.

## What it says about the audit WID1

- WID1's first shortlist item was that the forest row, derived with a single-fluid factor, might loosen under the split
  law. At matter level it does not. Near the threshold the Jeans term is small and the two laws agree to first order,
  so the split law changes no class on this grid.
- The row is tighter for this family than the audit's translation of it. The record's 5.67 to 14.2 per Mpc came from
  X22's p = 3 trajectory (cold early, warming late); a member whose comoving Jeans wavenumber is constant has been stiff
  for the whole run, and the same class rule fails it up to 20 per Mpc.
- For a member near 0.7 to 1 per Mpc (the range WID1's arithmetic found compatible with galaxies) the split law keeps
  about 0.3 to 2 per cent of the dust power at k5; the lead's hand estimate before the run was about 1 per cent.
- Lead's check of one row by hand: k_c = 5.67, k5: jeans 0.30, growth root 0.841, exponent 0.901, T^2 = 0.33 over a
  factor 250 in a; the run gives 0.36 (H1, z 3).

## Limits (as frozen)

Matter level and linear; the class rule's band and warm-relic line are imported (LCDM-processed reference,
LCDM-calibrated cut); both harnesses start late and are optimistic for the members; one family only; nothing about
galaxies is graded; the law is off on the mean at linear order, as the record takes it. No word here says what the
forest data require: that is stage 2 (flux level), frozen separately before any flux number.

## Departures

- D1 M1's reading (above). The numbers agent's first mutate run compared only with the printed 0.942; it then printed
  both comparisons and required both. Same outcome before and after.
- D2 KA1 checked on all seven printed rows per footing; KA6 on both variables. Wider than frozen.
- D3 In harness H2 the members use h = 0.674 (the frozen member definition); KA3 keeps CTS1's own h = 0.65. With
  0.65 for the members the classes are the same (printed beside, not graded).

## Files

`frs1.py`, `frs1.out`, `frs1.json`, `frs1_num_MUTATE.out`, `frs1_num_MUTATE.json`, `run_frs1.txt`, `NUM_RESULT.md`
(numbers agent); this file (lead). Lead's re-run: `python3 frs1.py` exit 0, `python3 frs1.py --mutate` exit 1 (M1), all
four outputs byte-identical to the agent's.
