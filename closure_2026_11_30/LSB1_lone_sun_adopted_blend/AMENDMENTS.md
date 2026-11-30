# LSB1 amendments, disclosures and POST HOC readings (kept apart from RESULT)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## D1. Additions to the frozen method (disclosed; no readout or line changed)

- **A third outer-edge rung, s_out = 1e7 pc.** The frozen C3 ladder was 1e5 and 1e6 pc, but 1e4 L* (217 / 229 kpc) is
  not inside s_out/10 of either. The graded table is read from s_out 1e7 pc, npd 4000. C2 is applied on that rung
  (npd 2000 vs 4000). C3 is applied over all three rungs at npd 4000. For 1e4 L*, C3 compares 1e6 with 1e7 pc.
- **M1' globalisation.** The frozen M1' was the adopted problem from the hedgehog-law guess. With the plain damped
  Newton of M1, that start does not converge: max scaled residual 1.0 after 399 iterations, on both footings. That
  failure is kept on record in `lsb1_run.out`. A Levenberg-Marquardt-damped Newton (`solve_lm`, Hessian + mu |diag|)
  from the same start converges (residual 4.1e-12 / 3.5e-12). It agrees with the continuation solution to 4.9e-13 /
  4.0e-11 on T1, so C4 is graded on it. The plain-Newton failure is the solver's globalisation, not the problem.
  Exploratory runs before lsb1_run.py (scratch, not kept) showed the same plain-Newton failure from the direct
  start at most grids.
- **M2 reach.** The dps 40 runs had genuine bisection brackets, with blow-ups on both sides at 1188 / 1607 L*
  (canonical) and 1015 / 1377 L* (alt). C5 is graded on them. The dps 80 reruns (`shoot_dps80/`) ended bisection on a
  shot that had not blown up by s_max = 1500 L*. The code's sign-0 exit then set lo = hi, so their "agree to 1490 /
  1462 L*" is not established. Their profiles drift apart beyond about 1100 L*, and `lsb1_compare_shoot_dps80.out`
  prints C5 FAIL on the whole profile. So dps 80 is not graded. Its values at 10^3 L* (0.999845 / 0.999963) equal
  M1's to 1e-6, and this is recorded only.
- **M2 raw runs are not a valid test.** In the canonical and alt theta = 0 runs, no shot blew up before s_max = 3000
  L*, because the raw screening length is about 200 L*. Bisection therefore stopped at its first shot.
  `lsb1_compare_shoot_dps40.out` prints their mismatch with M1 and QX17C (0.7245 / 0.6844 at 10^3 L*). The raw
  limit's known answer, KA1, is graded on M1 as frozen, and it passes.
- **The canonical theta = 1 dps 40 shooting json** in `shoot_dps40/` comes from a first launch without `/usr/bin/time`.
  Its log line is quoted in RESULT (103.4 s). The code is the same file.

## D2. KA4: the in-run check was implemented wrongly (disclosed; rerun)

`lsb1_run.py` tested the variational identity with one central difference at e = 1e-2, along a random direction. It
printed KA4 FAIL, with max rel 1.0 (canonical) and 2.2 (alt). That FAIL stays in `lsb1_run.out`.

The cause is the check's truncation error, not the identity. The F and V parts of dE nearly cancel in the soft zone
(Z/Z_b 0.05-0.6), and F ~ q^6 there. As a result, the error scales as e^2 (scratch check, not kept: at a single node the relative
error is 1.7e-2 at e = 1e-4 and 1.7e-6 at e = 1e-6).

`lsb1_ka4.py` reruns the frozen test, "random d, 1e-6 relative", with a Richardson-extrapolated central difference at
e = 1e-4. It gives 3.8e-8 (canonical) and 1.0e-7 (alt): **PASS**. A node-by-node check beside it (eps 1e-6,
Richardson, 200 nodes) gives 1.3e-7 / 1.2e-7.

A first version of `lsb1_ka4.py` shifted Y by 1 + 0.01 sin(3 ln s). That shift leaves nodes where R is about 0, which
makes the relative node test meaningless. It was replaced by a uniform 1 % shift. The docstring records this.

## A1 (POST HOC). KA2's premise was wrong; the law is recovered where the solution's own Z drops below b

KA2 as frozen said: beyond the radius where the LAW's phantom Z_S < Z_b/10, the adopted ratio is within 1e-3 of 1.
That radius is 713 L* (15.5 kpc) canonical and 586 L* (13.4 kpc) alt. It **FAILS**: the deviation is 5.4e-2 / 8.5e-2.

The reason is physical. Independent shooting (M2) confirms it over 586-975 L*, where M2 and M1 agree to 2.6e-5.
- While the screened Y rises to the law, the solution's own Z is larger than Z_S. At 713 L*, Z/Z_b is 0.156 against
  Z_S/Z_b 0.100.
- So the solution keeps the stiffness partly on while it catches up.

Measured against the solution's own Z (`lsb1_posthoc.out`):

| footing | solution's Z/Z_b stays below | from | max \|ratio - 1\| beyond it |
|---|---|---|---|
| canonical | 0.1 | 788 L* (17.1 kpc) | 9.3e-3 |
| canonical | 0.01 | 2252 L* (48.9 kpc) | 1.0e-7 |
| alt | 0.1 | 666 L* (15.2 kpc) | 1.4e-2 |
| alt | 0.01 | 1851 L* (42.4 kpc) | 1.4e-7 |

This is a reading made after the fact. It does not turn KA2 into a pass.

## A2 (POST HOC). The sharp feature: a narrow step of the phantom density at the blend's soft spot

The frozen T3 printed max |d^2 ln(g/g_lawS)/d ln s^2| of 124 (npd 4000) against 81 (npd 2000). That figure does not
converge with the grid.

It sits at one place: s = 132.3 L* (2.87 kpc) canonical and 85.9 L* (1.97 kpc) alt, where Z/Z_b is about 0.89 on every
grid. The blend's f'' has a deep minimum inside the layer, 0.0057 at q = 0.908 (and 0.016 at q = 0.625), while
f'' = 5.14 at q = 1/2 and 1 at q = 1.

There, Z' = Phi'/F'' is about 175 times larger. So the phantom density drops through q of about 0.88-0.93 over a width
of about 2e-4 in ln s, roughly 0.03 L* or 0.6 pc. That is narrower than the npd 4000 grid spacing (5.8e-4).

The field itself is smooth:
- d ln(ratio)/d ln s is at most 1.33 / 1.45 and grid-converged (raw: 0.97);
- d^2 averaged over 0.05 in ln s is 6.7 / 6.8 on every grid;
- the T1 ratios are grid-converged to 1e-6, because Y is the integral of Z.

So there is a near-step in the phantom density (the dark-energy field's Pi), not in the field, at Pi of about 0.9 b. It
is not a discontinuity: f'' > 0 there, the problem stays strictly convex, and the step has a finite width.

M2's adaptive step follows F'' and resolves the step. It agrees with M1 to 2.6e-5.

## A3 (POST HOC). Profile table: `lsb1_posthoc.out` (s from 10 to 1e4 L*, adopted vs raw, Z/Z_b).
