# ARA2 — departures from FROZEN_CRITERIA.md (c5c38532f1)

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** kappa = 1/2 FITTED; footings
> never pooled; adopts nothing.

## D1 (2026-12-02): twin T3, as worded, does not bite; T3b is planted inside the operator instead

- **The frozen wording.** Section 4: "T3 solver twin: the Q2 solver run with a wrong sign in the external field's
  linear response (mu' term dropped): its known-answer check against f24 must fail."
- **What happened.** Implemented literally, T3 drops L_e from the linearised point-mass response on the outer boundary
  at 1000 r_M. There the point mass's term is about 1e-3 of the potential, so q_zz moves by less than 1e-4. The f24
  check passes: `q2_aqual_new_TWIN_T3.out`, identical to the clean run to four digits.
- **What this shows.** The outer-boundary detail does not matter, which control C4 also shows (1000 -> 3000 r_M moves
  q_zz by 0.02 %). It does not show that the checks catch a planted error. **This twin is reported as one that did not
  bite.**
- **The replacement, T3b.** The same planted idea moved inside the operator: |grad Phi| is taken from its radial
  component only, so the transverse part of the field drops out of mu.
  - It fails the f24 check: |q_zz| 5.50 against 0.3398 (`q2_aqual_new_TWIN_T3B.out`).
  - It also fails the resolution check C3 and the outer-boundary check C4.
- **Where it acts.** The change is in the twin path of `q2_aqual_new.py` only (`--twin-T3b`). The clean path was
  re-run after the edit and is unchanged (`q2_aqual_new.out`).

## D2 (2026-12-02): the record's AQUAL solver is run on a refined grid for the independent Q2 check

- **The frozen wording.** Section 3 names the record's own AQUAL solver as the independent second calculation of Q2.
  It fixes no grid or tolerance for that comparison; the 3 % line is the verification script's own.
- **What happened.** At the record solver's default grid (320 x 96 on 1e-4..1e4 r_M), its |q_zz| sits 3.1-5.4 % above
  the new solver at the six points, and the 3 % line failed.
- **The resolution study at the canonical primary field** (eta = 1.8995) showed the record solver converging toward
  the new one:

  | grid | record solver \|q_zz\| |
  |---|---|
  | 320 x 96 | 0.2819 |
  | 480 x 144 | 0.2747 |
  | 640 x 192 | 0.2725 |
  | new solver (300 x 96 on 0.01..1000 r_M) | 0.2705 (half resolution 1.1 % higher) |

- **The change.** The independent check now runs the record solver at 640 x 192. Both its default-grid and
  refined-grid numbers are printed (`ara2_verify_si.out`).
- **Result at the refined grid.** The two codes agree within 0.5-1.0 % at all six points, inside the 3 % line.
- **Effect on the verdict.** None. S3 reads FAILS at every grid of either code: the smallest ratio to the Park ceiling
  is 6.13x (canonical, primary field, new solver).
