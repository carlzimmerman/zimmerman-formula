# KRR1 RESULT: re-reading the large-radius KiDS lensing for form B's truncated halo (scratch, untracked, 2026-11-24)

Criteria `FROZEN_CRITERIA.md` sha256 aa24f722f96a5d88389dc6cfc74381f4123a25c0d401e9cc1d227c3818475f82 (frozen
2026-11-24T21:44:43Z, before any graded number). AMENDMENTS A1 (before numbers: point count 48, a projection code fix
caught by KA4 / KA6, KA4's reference corrected for the law's -M_b/2 term, neighbour IMF share) and A2 (POST HOC, no word
changes). kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings never pooled. Adopts nothing. Nothing committed. Nothing here says the data favour the framework over LCDM.

## Words

| | canonical | alt |
|---|---|---|
| **Form B, rule-5 truncated halo (T0, CLA2 supply S1, z 0.3, k 2 and 3)** | **STILL FAILS** | **STILL FAILS** |
| Form A, law everywhere (reference) | FAILS | FAILS |
| LCDM comparator (unfitted Moster + Duffy halo) | FAILS | FAILS |

- No correction carries form B to a pass. No pass exists, so none rests on a post hoc correction.
- At the frozen CENTRAL corner (measured neighbours, hosted share 0.013, EMR1 masses), form B is short by 0.15-0.24 dex
  at 200 kpc, 0.41-0.49 dex at 300 kpc and 0.68-0.77 dex at 0.5-1 Mpc (5-17 sigma).
- At the most favourable corner, form B is still short by 0.16-0.18 dex at 0.5-1 Mpc (6.4-7.0 sigma) and 0.15-0.16 dex at
  1.4-2.6 Mpc (4 sigma). That corner already uses three model-dependent pieces: a two-halo term, NDT1's T1 reference dust
  and the top of the IMF bracket.
- Form A and the LCDM comparator also fail these data, in different places (below).

## What was re-read

- PD1 and NDT1 compared the model with the a0 LAW at each g_bar, not with the measured lensing. This lane grades B21's
  raw ESD(R) (Fig-3, isolated KiDS-bright lenses, 4 mass bins, 0.09-2.6 Mpc, full covariance).
- Models are projected from 3D mass and stacked over the real lens-mass distribution (lr_lenses.npz).
- In ESD space the uncorrected truncated halo misses the data by 0.95-1.04 dex at 0.5-1 Mpc and 1.24-1.33 dex at
  1.4-2.6 Mpc. So the fail is not an artefact of PD1's g-space line or of B21's g_obs = 4 G ESD conversion.
- An independent point-mass check (krr1_check.py) agrees to 0.003 dex.

## Form B per radius group, log10(data / model) (canonical; alt within 0.05 except G100), k 2 .. k 3

| corner | 100 kpc | 200 kpc | 300 kpc | 0.5-1 Mpc | 1.4-2.6 Mpc |
|---|---|---|---|---|---|
| UNCORRECTED | +0.11 .. +0.14 | +0.35 .. +0.43 | +0.62 .. +0.70 | +0.95 .. +1.04 | +1.24 .. +1.33 |
| (a1) measured neighbours only | +0.10 .. +0.13 | +0.32 .. +0.41 | +0.58 .. +0.66 | +0.85 .. +0.94 | +0.10 .. +0.18 (edge-driven, A2) |
| (b) hosted share only | unchanged | unchanged | unchanged | unchanged | +0.001 |
| (c) EMR1 masses only (+0.095, early +0.15) | +0.01 | +0.17 .. +0.26 | +0.45 .. +0.53 | +0.78 .. +0.87 | +1.07 .. +1.16 |
| CENTRAL (a1 + b + c) | -0.01 .. 0.00 pass | +0.15 .. +0.24 | +0.41 .. +0.49 | +0.68 .. +0.77 | -0.02 .. +0.06 pass |
| FAVOURABLE (a2 + T1, c top, c_F 0.005) | +0.01 pass | +0.01 .. +0.04 pass | +0.03 .. +0.05 pass | **+0.16 .. +0.18** | **+0.15 .. +0.16** |

- Global chi2 for the 48 points: 729-810 at CENTRAL and 202-219 at FAVOURABLE. Every p value is below 1e-20.
- Other supplies at CENTRAL, k 2: S2 short by 0.61 dex at 0.5-1 Mpc, S3 by 0.52. Both fail.
- On the alt footing, 100 kpc reads -0.05 to -0.02. Beyond the truncation radius the alt and canonical numbers are
  equal. The reason is that S is the same charge, 9.38 M_b, at log M_b 10.9 on both footings.

What each correction does:
- (a1), the measured neighbours: SLS1 finds a deficit of neighbours, not an excess. It lowers form B's model at 0.1-1 Mpc
  and raises it only at 1.9-2.6 Mpc, where SLS1's 3 Mpc histogram edge dominates. The same term overshoots the data by
  1.0 dex for LCDM and 1.4 dex for form A, so it is not credible at the outermost group.
- (b), the hosted share: at most 0.002 dex.
- (c), the stellar masses: raise form B by 0.10-0.17 dex. The ESD beyond the truncation is linear in M_b.
- T1, NDT1's outer reference dust at rest: this does most of the work at the favourable corner, not the two-halo term.
  T1 alone with a2 at central masses still leaves 0.21-0.23 dex at 0.5-1 Mpc. NDT1 itself says T1 is not the physical
  infall.

**Does the conclusion depend on a post hoc or model-dependent correction?** No. Form B fails at CENTRAL, which uses only
corrections the record measured:
- SLS1's neighbours;
- SLS3 / SLS4's c_F;
- EMR1's GAMA scale, plus the middle of the IMF bracket.

It fails even when every model-dependent piece is added:
- the two-halo term, which uses the LCDM bias proxy and sigma_8 0.845, about 9 % high;
- T1;
- the top of the IMF bracket.

## Reference rows (same corrections, same statistic)

- **Form A** has the data above the law by 0.14-0.24 dex (canonical) and 0.10-0.20 dex (alt) at 0.1-1 Mpc. EMR1's masses
  bring it to:
  - canonical: +0.09 / +0.10 / +0.15 at 200 kpc / 300 kpc / 0.5-1 Mpc;
  - alt: +0.06 / +0.11 at 300 kpc / 0.5-1 Mpc.

  Both still fail. Linear law neighbours give absurd values at 1.4-2.6 Mpc (-1.46 dex); NFS1's total-field reading gives
  -0.21 / -0.25. This matches the record's early-type excess (SLS1, EMR1).
- **LCDM**, an unfitted halo, sits too high at 0.1-0.4 Mpc (-0.09 to -0.14 dex) and too low at 0.5-2.6 Mpc
  (+0.20 / +0.50) before corrections. EMR1's masses push it 0.5 dex too high through the stellar-to-halo relation. As
  frozen, its favourable corner moves the wrong way (A2). This crude comparator says nothing about LCDM in general.

## Known answers and MUTATE

- KA1 passes: PD1 P2 is reproduced at 1.344 / 1.385, against 1.34 / 1.39.
- KA2 passes: NDT1 T0 S1 at z 0.3 is reproduced at 1.400-1.485 / 1.441-1.526, against 1.40-1.49 / 1.44-1.53.
- KA3 passes: S = infinity gives form A to 0.
- KA4 passes: the point mass is right to 2.5e-4. The SIS check is 1.25e-2 against the frozen reference (a fail); with the
  law's -M_b/2 term added to the reference it is 5.8e-4 (A1).
- KA5 passes: the point neighbour is right to 8e-4.
- KA6 (reported): NFW matches Wright and Brainerd to 1e-3; sigma_8 is 0.845.
- MU1, neighbour term off: the 1.4-2.6 Mpc group moves +1.09 dex. **BITES.**
- MU2, supply x 0.5: the 300 kpc and outer groups each move +0.25 dex. **BITES.**
- MU3: truncation off reproduces form A (KA3).
- MU4: the plant of form B's own model passes with deviation 0; a plant of form A's model fails form B. **BITES.**
- A re-run gives identical JSON apart from timing (see `run_commands.txt`).

## Caveats

- B21's covariance is analytic (shape noise). SLS1 found jackknife sigma about 1.25 times small. With errors x 1.25 the failing
  groups stay above 4 sigma at CENTRAL; at FAVOURABLE the 0.5-1 Mpc group stays above 5 sigma and the outer group above
  3 sigma.
- The neighbour counts come from SLS1's host-free sample (photo-z, W 230), carried over to B21's isolated sample.
- Neighbour lensing weights are taken equal to the lens's.
- H0 is 70 for both footings.
- Point baryons; gas from the record's formula.
- No hot-gas or circumgalactic baryons are added. B21's hot-gas reading is in g_bar space only.
- KiDS-1000 only. No download was made.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, krr1.py -> krr1.json / krr1.out (graded log
run_main.txt), krr1_ka.json / .out, krr1_check.py -> krr1_check.json / .out, run_commands.txt.
