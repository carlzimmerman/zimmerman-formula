# CLA2 RESULT: clumpy assembly, clean rerun of CLA1 (2026-11-22)

Scratch lane, untracked (commit freeze); nothing committed, pushed or downloaded; no existing file edited (CLA1's
scripts copied and changed here). Criteria `FROZEN_CRITERIA.md`, sha256
a37ee16ac07fe98695d80f3c525a42597720a08e00292ad6d864351098dfe154, frozen 2026-11-22T04:46:40Z, before any physics run.
Amendments A1-A5 (draw handling, written before any graded number) and P1 (POST HOC, reported only). Not blind
(CLA1 read in full; disclosed). Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

**Lane word: NO VERDICT** on both footings. Two frozen gates fail:
- KA6 (mass gate): log M_b 9.0 has no gate-passing run (the budget ran out before 9.0; 10.9 and the replica were not
  run either);
- KA4: the 9.4 group's median log slope over [0.08, 0.15] r_200m is -2.33 (window [-2.3, -1.3]); c / Duffy 1.26 and
  NFW rms 0.011-0.034 pass. 10.45 passes (c / Duffy 0.86, slope -2.09).
- Behind those, **NOT RESOLVED**: the softening pair fails (below).

Graded words, standing only behind those failures, on 8 cells (log M_b 9.4 and 10.45 only, z 0 / 0.3, k 2 / 3):

| | canonical | alt |
|---|---|---|
| amount word (H, gate-passing runs: 4 at 9.4, 3 at 10.45) | HIERARCHICAL ASSEMBLY DELIVERS | DELIVERS EXCEPT DWARFS (three 9.4 cells 0.77-0.79) |
| per-seed words | 1 DELIVERS, 2 TOO LITTLE CROSSED, 1 EXCEPT DWARFS | 3 EXCEPT DWARFS, 1 TOO LITTLE CROSSED |
| smooth spherical control S | STILL SHORT | STILL SHORT |
| MUTATE (applicable) | MU2 (S for H) -> STILL SHORT: bites | MU1 (supply x 2.5) -> OVERSUPPLIED: bites |
| scatter word | NOT MEASURED (fewer than 5 gate-passing runs) | NOT MEASURED |

**Plainly.** Hierarchical assembly delivers about what the NFW reference says and twice the smooth control; the
crossed fraction is not the problem (f_k 0.81-0.96). But the in-band canonical word rests on 3-4 halos per mass,
and the full set of 32 runs (P1) shows D rising steeply with the halo's own mass (d log D / d log M_b +0.44 to
+0.73 inside each group): at exactly log M_b 9.4 the fit gives D 0.73-0.75 canonical (0.66-0.68 alt) at z 0, i.e.
short, while 10.45 gives 1.16-1.18 (1.05-1.07 alt), in band. The dwarf end is the open cell, as in CLA1. Residual
scatter at z 0 about that trend is 0.051-0.061 dex (16-84 half-width; rms 0.054-0.080), about the law's observed
0.054 dex; at z 0.3 it is 0.09-0.11 dex. Halo-to-halo scatter is therefore at, not clearly below, the law's tightness.

## 2. D_k medians per mass (gate-passing H, own mass; S single run; reference = RRG1 NFW)

| footing | log M_b | z | D_2 H / S / ref | D_3 H / S / ref | f_2 / f_3 H (S) |
|---|---|---|---|---|---|
| canonical | 9.4 | 0 | 0.844 / 0.446 / 0.804 | 0.873 / 0.426 / 0.838 | 0.957 / 0.920 (0.58 / 0.49) |
| canonical | 9.4 | 0.3 | 0.856 / 0.346 / 0.901 | 0.894 / 0.343 / 0.927 | 0.935 / 0.879 (0.51 / 0.40) |
| canonical | 10.45 | 0 | 0.967 / 0.727 / 1.080 | 0.988 / 0.710 / 1.114 | 0.935 / 0.872 (0.57 / 0.47) |
| canonical | 10.45 | 0.3 | 0.982 / 0.572 / 1.217 | 1.021 / 0.531 / 1.239 | 0.828 / 0.813 (0.45 / 0.39) |
| alt | 9.4 | 0 / 0.3 | 0.766 / 0.777 | 0.792 / 0.811 | same f |
| alt | 10.45 | 0 / 0.3 | 0.877 / 0.890 | 0.895 / 0.924 | same f |

S at 9.0 (own log M_b 9.05): D 0.42-0.43 at z 0. Gate-passing scatter (16-84 half-width, log D): 9.4 0.060-0.064
dex (z 0), 0.08 (z 0.3); 10.45 0.027-0.034 (z 0), 0.009-0.026 (z 0.3); n 3-4, so not graded.
z 0.3 with the reference's interpolated rho_ta instead of the ODE (reported): 9.4 0.87 / 0.91, 10.45 0.99 / 1.03.

## 3. Known answers, convergence, replica, MUTATE

| check | result |
|---|---|
| KA1 bookkeeping | PASS |
| KA2 collapse ODE: EdS 5.5517 vs (3 pi/4)^2 5.5517; z 0 11.7627 (CLA1 11.763); z 0.3 8.5200 (8.520) | PASS; rho_ta now 467.8 / 744.4 Msun/kpc^3 (reference 466.6 / 876.8) |
| KA3 sigma_8 0.835 | PASS |
| KA4 NFW-like | 10.45 PASS; 9.4 FAIL on slope (-2.33) |
| KA6 mass gate | FAIL (9.0 not reached) |
| convergence, N x 1.95 (N_g 55, same softening), 2 seeds at 9.4 | mean r_F -1.4, +0.2, +4.6, +7.8 % (z 0 k 2, k 3, z 0.3 k 2, k 3): PASS |
| convergence, softening / 1.5, 2 seeds | mean r_F -7.8, -10.0, -9.6, -12.9 %: FAIL at z 0 k 3 and z 0.3 k 3 -> NOT RESOLVED |
| replica of RTN1 (CLA1's R run re-read; not re-run, budget) | D / RTN1 = 2.41, 2.47, 3.87, 3.57: the 3D device gives 2.4-3.9 x RTN1's 1D shells (finding) |

Direction: more particles moves F up a little at z 0.3 and not at z 0; a smaller softening moves F **down** (seed 1
by -16 to -21 %, seed 7 by 0 to -5 %), so the per-seed spread (chaotic merger timing) is as large as the trend, and
the sign is opposite to CLA1's softening x 2 (which also lowered F). Finer resolution would, if anything, lower the
dwarf D further.

## 4. What went wrong with the draws (A1-A5)

At 9.4, sigma_R 1.56 > delta_ta,lin 1.32, so a one-radius constraint often leaves no halo at the centre (A1, A2:
linear pre-screen added); an N_g 24 pilot misses the production mass by 0.2 dex (A4: pilots dropped); rescaling the
constraint radius moves the mass by only 0.1-0.25 dex per dex (A5: no iteration). Production halos land
0.1-0.3 dex above target, so only 4 / 16 (9.4) and 3 / 16 (10.45) runs passed the 0.10 dex gate. Every draw and run
is listed in draws.json and cla2_grade.out.

## 5. Limits and compute

Isolated sphere, no tides; 33,371 particles per patch (N(<r_ta) 8,000-10,000 for gate-passing halos), softening
2.04 kpc (9.4) / 4.57 kpc (10.45) comoving; law off (dust phase only); baryon point only. Compute (one GPU job at a
time, nice 19): about 10,200 s of active GPU wall (~2.8 h): 16 superseded pilots and three S runs (~1,300 s), A4
1,854 s (8 runs), A5 7,023 s (32 runs incl. 4 convergence runs). One run's wall clock read 25,393 s because the Mac
slept mid-run (A4); later runs used `caffeinate -i`.

Files: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, timing_kernel.py/.out, cla2_setup.py -> .json/.out,
cla2_nbody.py, cla2_drive.py, draws.json, cla2_grade.py -> cla2_grade.out/.json, cla2_posthoc_P1.py -> .out/.json,
logs/, runs/ (101 MB; runs/superseded_A2/ unused). cla1_grade_copy_reference.py is an unmodified copy of CLA1's grader.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
