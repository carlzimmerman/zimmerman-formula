# CLA1 amendments

## A1 (POST HOC, written after cla1_setup.out existed; 2026-11-22 UTC) -- KA2 fails at z 0.3; the lane word is NO VERDICT

- cla1_setup.py's spherical-collapse ODE gives Delta_ta = 11.763 at z 0 (reference 11.81, -0.4 %) and 8.520 at
  z 0.3 (reference 10.101, -15.7 %). KA2's frozen tolerance is 10 %, so KA2 FAILS at z 0.3 and, by section 4 rule 1,
  the lane word is NO VERDICT whatever the runs give.
- The ODE was checked in a scratch copy: Om = 1 gives 5.5517 (the EdS value (3 pi / 4)^2 = 5.5517), Om 0.31537 gives
  11.763 (z 0), 8.520 (z 0.3), 6.406 (z 1). The miss is the reference's own Delta_ta(z) = 5.55 + 6.26 (1 - Om(z)) /
  (1 - Om), a linear interpolation in 1 - Om(z) that is exact at both ends only; it is not an error in this lane.
- Nothing in the method changes. r_ta(sim) still uses the reference's rho_ta(z) from the RRG1 rows (section 1), so the
  normalisation C(< r_ta) = 59.49 M_b stays like-for-like with RRG1 / MBS1. The graded words are still computed and
  reported, but they stand only behind the failed known answer (as RTN1 and XCF1 reported theirs).
- Consequence for the reference itself (reported, no word): at z 0.3 the reference's r_ta is
  (8.520 / 10.101)^(1/3) = 0.945 of the true turnaround radius.

## A2 (before any production output; written 2026-11-22 UTC after the first base run was stopped at z 3.05) -- time step and resolution

- The first production run (H 10.7 seed 0, N_g 48) reached z 3.05 in 1500 steps / 321 s: the frozen step rule
  dt = 0.3 sqrt(eps_phys / max|a|) with comoving softening (1 kpc physical at z 4) gave dt ~ 1 Myr, i.e. ~25 min per run
  and ~4-5 h for the 12-run plan, beyond the lane's ~2 h cap. It was stopped by SIGTERM; its checkpoint is kept in
  runs/smoke/ and not used. No snapshot of it existed, no graded number was computed from it.
- Changes (applied identically to every run): (1) dt uses the 99th percentile of |a| instead of the maximum;
  (2) softening eps_phys = max(eps_c a, eps_c / 2) (a physical floor of half the comoving value at high z);
  (3) base resolution N_g 40 (~2.5e4 particles in the patch) instead of 48; convergence runs N_g 52 (instead of 60)
  and eps x 2 at N_g 40; N_g 32 reported (instead of 36). The convergence thresholds of section 3 are unchanged, so the
  coarser base is tested by the same rule.
- Disclosed: a smoke run (H 10.7 seed 0, N_g 24, frozen step rule, runs/smoke/) was run before A2 to time the code and
  its z 0 F(0.0945) = 0.32 was looked at. It is not used for any word.

## P1 (POST HOC, after cla1_grade.out; reported only, no word) -- each halo at its own mass

- Two H halos missed their target mass badly: group 10.7 seed 2 ended as a log M_b(run) 9.62 halo with only 427
  particles inside r_ta (its median-of-seeds F enters the 10.7 group, and its empty slope bin made KA4's slope NaN),
  and group 9.4 seed 0 ended at log M_b(run) 8.79. The frozen grading (group medians interpolated in log M_b) is kept.
- cla1_posthoc_P1.py lists every H halo at its own log M_b(run) with the demand interpolated from the RRG1 rows
  (cla1_posthoc_P1.out). Reported only.
