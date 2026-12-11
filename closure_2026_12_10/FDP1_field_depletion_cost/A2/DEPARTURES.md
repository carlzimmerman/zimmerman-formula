# FDP1 A2: departures from FROZEN_CRITERIA.md (criteria a401fa7aee)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- **D1, planted control at mu = 0.3/Mpc, not 1/Mpc.** The criteria plant a held layout with m = 1/Mpc^2 on one
  cluster's baryons and solve it self-consistently. At mu = 1/Mpc that layout has no bounded solution: the fixed-point
  iteration runs away (detected after 253 iterations and printed, `planted_mu1_bounded` false in fdp1a2.json). The first
  run, made under the frozen value, reported K FAILED (not converged after 200 steps). The script was patched after that
  first run (commit 82602a3f12) to detect the runaway and to run the control at mu = 0.3/Mpc, where it converges in 47
  iterations and passes C1 and C2 (rms 5.4e-4 of the span; fitted mu 0.300003/Mpc; carrier 124 times the baryons at
  r_ta). The control's job, showing that the split and the C1 / C2 tests accept a held layout when one is planted, is
  met at 0.3/Mpc. The runaway at 1/Mpc is itself a result: in the 1+1 held class a carrier with mu near the record's late
  window (0.912-1.00 / 0.759-0.765 per Mpc) has no bounded cluster solution on this baryon profile. The words for U-shape
  and the record's layout were the same in both runs.
- **D2, MUTATE does not bite on the frozen metric.** The criteria require the no-switch MUTATE (U-shape's flat part
  replaced by the continued law) to change the C1 count. It does not: the count is 0 for U-shape and 0 for the MUTATE on
  both footings. The reason is that the continued law is almost the phantom-only layout (carrier near 0), and grid-level
  negatives of a few 1e-3 of the maximum already fail C1 at its frozen tolerance of 1e-3. On the depth of the carrier
  minimum the MUTATE does bite: median rho_min/max is -0.079 / -0.101 (U-shape, KiDS, canonical / alt) against
  -0.004 / -0.004 (MUTATE). The check is reported as FAILED in fdp1a2.out; the script exits 1 for that reason. The
  U-shape word rests on the Lean theorem `flat_zone_negative` (any baryons, any a0) and on the C2 count, not on this
  check; the MUTATE twin of the Lean file does fail (exit 1).
