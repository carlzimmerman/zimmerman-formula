# ROF1 amendments (kept apart from the frozen criteria)

## A1 (written before any KiDS stack number of any roll-off member existed; after the code-path test's known-answer lines)

- **KA-Q's scope.** The criteria ask KA-Q (cold mass at x_ta equals X) "at every node and member". The w -> infinity
  limit LCAP (S = 1 everywhere) is the capped law min(M_ph, X) to x_ta by definition (KA-WINF), and at nodes where the
  law has not reached X by x_ta (x_t = sqrt(X (X + 1)) > x_ta) it holds less than X: there is no reference part left to
  carry the rest. The first code-path test printed KA-Q FAIL (0.23) for LCAP for that reason. KA-Q is applied to the
  finite-width members only; LCAP is checked by KA-WINF. No gate or word changes.
- **Integration rule.** The first code-path test failed KA-W0 (1.7e-4) and KA-WINF (2.0e-4): the trapezoid rule
  counted half a step of law density beyond x_3 when w is below the grid step, and the stored table interpolated across
  the cap's kink. Fixed before any graded number: midpoint rule on the fine grid (16,001 points from x_3 to x_ta), and
  the table stores the smooth uncapped mass, capped at X after interpolation (t' = 0 whenever the cap is reached, so
  this is the same function). After the fix KA-W0 5.5e-7 and KA-WINF 2.6e-7 (line 1e-6), as recorded in the run logs.
- **Code-path test.** `logs/codetest.txt` and `rof1_ko2_codetest.*` come from a run stopped after two lens chunks
  (ROF_TEST=1); their R numbers are not readings of anything and are never graded or quoted.

Kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## A2 (execution choice before the grid's KiDS numbers existed)

- The w -> infinity limit LCAP was not put through the KO2 chain. The single-system run (`rof1_light_grid.out`)
  already showed K1 at w = 2 holding the whole share in law form at the Milky Way and at log M_b 10.8, z 0.25
  (law-form charge 59.49 / 59.50 M_b = X), so K1:2 stands for the limit in the chain. No gate or word depends on this.

## A3 (POST HOC: written after the grid's R_ext numbers were read; explains, grades nothing)

- **Why no member of the family moves R_ext.** In RGK1's readout the "inner" amplitude is fitted on the acceleration
  bins from g_bar 1.6e-12 down to about 5e-14 m/s^2, the "ext" amplitude on the bins below that, to 3 Mpc. For a lens of
  log M_b 10.8 that is about 74 to 408 kpc (inner) and 408 kpc to 3 Mpc (ext), i.e. x = r / r_M of about 7.6 to 42 and
  42 to 310 (canonical; 8.4 to 46 and 46 to 340 alt). R_ext = 1 needs the law's cold mass to keep growing as x across
  the ext band: M_ph(310) = 309 M_b at 3 Mpc. The whole share is X = 59.5 M_b, and the law reaches X at x of about 60
  (about 580 kpc). Every member of this family keeps the share at turnaround (KA-Q, G5), so beyond about 60 r_M nothing
  is left to put in law form. Extending the law beyond R_3 lifts the inner band as much as or more than the ext band,
  which is why R_ext stays near 0.14 and falls towards the cap (K1:2 0.110 / 0.061).
- So 0.49 in RGK1's readout is not a shape problem that a roll-off at R_3 can fix: it asks for cold mass in the ext band
  that is a large multiple of the share at fixed share (a rough reading: of order 0.5 x (309 - 42) = 130 M_b beyond 400
  kpc against 18 M_b of share left there). Neighbours enter both bands as well and are carried in the chain. Not graded;
  any key that changes the share is a different family and would need its own criteria.

Kappa = 1/2 and 5.41 FITTED. Adopts nothing.
