# FXG13 A6 RESULT: NO ASSUMPTION CHANGES THE WORD (both footings)

Criteria a14d4ec77d, committed alone first. Carl's decision (2026-12-11). **Information only: adopts nothing and changes
no gate word.** The card stays 10 / 4 / 2 / 1; G13a still FAILS. kappa = 1/2, 5.41 and L* are FITTED. Footings are never
pooled. Only on-disk data was used; nothing was fetched.

## Answer to the question

The G13a shortfall is not an artefact of the grader's data model. Every within-record effect either leaves G-OUT-M3
where it was or makes it worse. The data sits **above** the model (Z > 0). The data-side corrections the record leaves
out (the Sigma_crit n(z) factor and the boost clip) both raise the data, so they widen the gap.

## G-OUT-M3 Z (h 0.672 / 0.686), the G13a line

Canonical footing:

| arm | class | f* 0.034 | f* 0.0615 | keys passing (0.034) |
|---|---|---|---|---|
| base (ZN4, K0 exact) | registered | +4.408 / +4.074 | +4.130 / +3.809 | 12 of 15 |
| (a1) 2-halo, record's own `esd_2h`, excluded at r_ta | within | +4.416 / +4.081 | +4.138 / +3.817 | 11 of 15 |
| (a2) 2-halo excluded at R200 | **new assumption** | +4.312 / +3.972 | +4.041 / +3.714 | 12 of 15 |
| (b) miscentring off (size) | within | +4.396 / +4.063 | +4.118 / +3.798 | 12 of 15 |
| (c1) Sigma_crit n(z) F = 1.079 | within | +5.057 / +4.690 | +4.799 / +4.445 | 10 of 15 |
| (c1) at max F 1.149 (bound) | within | +5.563 / +5.171 | +5.321 / +4.941 | 10 of 15 |
| (a1) + (c1) | within | +5.064 / +4.697 | +4.806 / +4.452 | 10 of 15 |
| (c2) boost clip (B = 1) | within | +4.836 / +4.476 | +4.571 / +4.224 | 10 of 15 |
| (c3) m +0.02 | within | +4.581 / +4.238 | +4.309 / +3.979 | 11 of 15 |
| (c3) m -0.02 | within | +4.228 / +3.903 | +3.944 / +3.632 | 12 of 15 |
| (c4) intrinsic alignment | NOT EVALUABLE | no on-disk input | | |

The alt footing matches to about 0.005 in every cell; all values are in `fxg13a6.out`.

- **Best within-record value:** +3.944 / +3.632, from (c3) m -0.02 at f* 0.0615. The line needs |Z| <= 2.
- **The new-assumption arm (a2)** moves M3 by about -0.10. It does not pass at either f*.
- **G-MID-b** stays at +0.99 to +1.49 in every arm, so it passes throughout.
- **G-OUT-all** stays at +0.39 to +1.40, so it passes throughout.
- **X-COP** is unchanged under every 2-halo arm, at 0.0129 / 0.0750 (f* 0.034); this is K2.

## Sizes of each effect (from the run, not guessed)

- **(a) Two-halo.** The grader had none.
  - (a1), the record's own term (KRR1 EH P(k) from QX15, Tinker-2010 bias with median 2.99 at M_h 3.0e14, excluded
    at the cluster's own r_ta, median 6.0 Mpc): DeltaSigma_2h at the OUTER bins is -0.021 / -0.047 Msun/pc^2.
  - It is negative, as `thin_shell_outside` says: structure outside the band lowers the band's shear. So M3 rises by
    0.008.
  - (a2), excluded at R200 (0.90 Mpc, bias 1.96): +0.32 / +0.58 Msun/pc^2. M3 falls by about 0.10.
- **(b) Miscentring.** The grader already convolves the model with each cluster's eRASS1 XFIT-to-detection offset. No
  offset distribution beyond that is on disk, and none was invented. Switching miscentring off moves M3 by -0.012.
- **(c) Sigma_crit, boost, m and IA.**
  - Sigma_crit uses DESI DR2 BAO x r_d, not a LambdaCDM D_A. `DA_lcdm` enters only the rescale of eRASS1's h70 gas
    masses.
  - F1's own C5d n(z) factor (F 1.04-1.15) raises the data by 7.9 %, so M3 rises by 0.65.
  - The boost is the data's own cluster-to-random weight ratio (0.95 in OUTER), with no NFW calibration. Clipping it
    raises M3 by 0.43.
  - m +-0.02 moves M3 by +-0.17.
  - IA is NOT EVALUABLE. The missing input is an intrinsic-alignment amplitude for sources associated with the
    clusters; nothing was fetched.
  - IA cannot plausibly change the word: closing the gap would need the data lowered by about 40 %.

## What FXG13 (0f3e6365a1) checked, and what it did not

- **Checked:** estimator routes at A = 0 (floor, signed, own_mis, own_exact) agree to 1e-6; the at_bins floor moves
  the word by at most 0.002; the exact-shell +2.0 is a counterfactual at A = 0.39 / 0.35, not a reading; the cell and
  line definitions; the cylinder-shell algebra in Lean.
- **Not checked:** a two-halo term, the miscentring model, Sigma_crit geometry and n(z), the boost convention, m and
  IA. A6 covers all of these, with IA NOT EVALUABLE.

## Neon's 5B

A multi-stream Vlasov carrier is FXG13 A4 (a42c792a4c): collisionless multi-stream radial shells in the record's own
history. It fell short (free fall -0.07 / -0.03 against the needed +0.44 / +0.27); A5 then confirmed FALLS SHORT.

## Controls, MUTATE and Lean

- **K0:** ZN4 +4.408134 / +4.073681 reproduced to 1e-6. X-COP 0.01289 / 0.07499 on both footings.
- **K1:** `esd_2h` and the EH P(k) are exec'd from krr1.py (sha256 a72076829adbd36f) and reproduce its sigma_8,
  0.8450 / 0.8448.
- **K2:** X-COP unchanged in every 2-halo arm. The first run's comparison had a bug; see DEPARTURES D2.
- **Numeric MUTATE (r_ex = 0, no exclusion hole):** M3 falls to +3.738 / +3.430, a shift of 0.68 against (a1), so it
  bites. Even mass with no exclusion at all leaves the line failing.
- **Lean `FXG13A6.lean`:** `thin_shell_outside`, `z_scale` and the words. Exit 0, standard axioms, zero sorry.
- **Twin `FXG13A6_MUTATE.lean`** (shell ESD > 0): exit 1.
- Peak RSS 0.05 GB in the parent process; wall time 427 s.

## Words

- **canonical:** NO ASSUMPTION CHANGES THE WORD.
- **alt:** NO ASSUMPTION CHANGES THE WORD.
