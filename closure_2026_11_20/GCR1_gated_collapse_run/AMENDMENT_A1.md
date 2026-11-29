# GCR1 AMENDMENT A1 (POST HOC on the known answers; written BEFORE any graded run or graded number)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

**What was seen first.** The first known-answer run (`gcr1_ka_first.out` / `.json`, kept) passed KA1, KA3 and KA5 and
failed KA4 (max |r/(aX) - 1| = 5.6e-2, line 3e-3) and KA2 (mean density inside r_ta 4.93 x mean, line 5.55 +- 3 %;
slope -1.02, line -2.25 +- 0.15). No graded run had been made.

**Diagnosis (scratchpad development checks, not graded).**
1. KA2: 331 shells (15 M_b) that had turned around were thrown out beyond r_ta at up to 790 km/s. Cause: the shells'
   self-gravity softening eps_s = 0.3 kpc is finer than the frozen step rule resolves (r_eff is built on eps = 5 kpc in
   KA2, 1 kpc in the graded runs), so centre passages gain energy. With eps_s = eps no shell is ejected (0 of 2000 at
   eps 5 and at eps 2), and the mean density inside r_ta becomes 5.60 (eps 5), within the frozen 3 %.
2. KA4: with eps = eps_s = 0.01 kpc the frozen line passes (1.8e-3). The 5.6e-2 comes from the softened core and the
   softened innermost shells at z 30, whose small force deficit is then amplified by the growing mode. It is a property
   of the softening, not of the integrator.
3. KA2 slope: with eps_s = eps the frozen fit range [0.05, 0.3] r_ta gives -2.77 (eps 5); [0.01, 0.1] gives -2.2 to -2.5.
   The frozen band was written FROM MEMORY and may sit across the outer caustics of the self-similar solution; this lane
   cannot tell that apart from a code fault without an exact reference.

**Changes.**
- (a) First version: eps_s := eps with Plummer form. A second known-answer run (kept as `gcr1_ka_second.out` / `.json`)
  showed it biases the uniform background (a Plummer-softened self-gravity weakens the early growth: KA2's r_ta fell to
  728 kpc against about 1240 expected; mean density 5.60). A scratchpad check with a 0.3 kpc core and steps resolving it
  (958k steps) still ejected 747 shells, so the ejections come from thin shells crossing near the centre (kicks of order
  G m / eps_s), not from the step size. **Revised (a), final, still before any graded run:** the dust core and the
  shells' self-gravity are exact Gauss outside eps_s = eps and harmonic inside, g = -G M_enc r / max(r, eps)^3; the seed
  keeps COL1's Plummer eps. Development check (scratchpad): KA2 at eps 5 then gives r_ta 1244 kpc, M_ta 56.6 M_b (EdS
  linear expectation 56.5), mean density 5.66 x mean (+2.0 %), 0 ejected shells, r_ta(1)/r_ta(0.5) = 2.53 vs 2^(4/3) =
  2.52; slope -2.69 on the frozen [0.05, 0.3] r_ta, -2.28 on [0.01, 0.1], -2.37 on [0.003, 0.03]. A graded-like
  configuration (canonical, 1e11, z_i 30) was run once for its ejection count only (13 shells; no graded quantity was
  printed or read). Nothing else in the run set-up changes.
- (b) KA4 is graded with eps = eps_s = 0.01 kpc (the integrator check it was meant to be); the softened run (eps = 1) is
  reported beside it, with the deviation of shells with X >= 1 Mpc reported separately.
- (c) KA2 keeps its frozen lines. If the slope part still fails, then by FROZEN_CRITERIA section 4 the rows that rest on
  the inner profile shape read NO VERDICT. Declared now, before any graded number: those rows are **S4-2 (H8, at
  2-4 R_d)** and the reported Y_10. S3-1 (Y_60) rests on the turnaround amount (KA1) and KA2's mean-density part. S1 and
  S2 rest on the first fold and the coarse flow (KA3, KA5, KA6).
- (d) Reported only, post hoc: a self-similarity check in KA2 (the scaled profile rho(r/r_ta)/rho_bar at a = 0.5 and
  a = 1, and r_ta proportional to a^(4/3), which follows from M_ta proportional to a in EdS). It cannot rescue the
  frozen slope line; it says whether the slope failure points at the memory band or at the code.
- (e) Reported in every graded run: turned-around cold charge outside r_ta at z = 0 (an ejection check).

**Final known-answer run (with revised (a); `gcr1_ka.out` / `.json`), before any graded run:** KA1 1.7264 / 1.7263 PASS;
KA3 0.08246 / 0.07121 Gyr PASS; KA4 5.9e-5 PASS (and 5.9e-5 at eps 1 kpc); KA5 PASS; KA2 mean density 5.666 PASS, slope
-2.412 on the frozen [0.05, 0.3] r_ta: FAIL by 0.012 beyond the band edge (-2.248 on [0.01, 0.1], reported). So by (c),
S4-2 (H8) and the reported Y_10 read NO VERDICT; their computed numbers are still shown.
