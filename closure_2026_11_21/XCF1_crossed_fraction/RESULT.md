# XCF1 RESULT: how much of the law's demand inside R_k has crossed k times (2026-11-21)

Scratch lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Criteria `FROZEN_CRITERIA.md`,
sha256 a205da55d8833f6f3612a550324f4f222f2f4d72c350827aec3c10a3ad929015, frozen 2026-11-22T02:33:41Z (UTC), before any
run existed. One post hoc amendment (`AMENDMENTS.md`, P1). Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

**Lane word: NO VERDICT (MUTATE did not bite)**, on both footings, by the frozen rule. The twin aimed against the main
word (MU2, demand / 10) did not flip it, because f_k is 15-43 times below the line, not 10. The graded words below were
produced under that rule. They are numbers, not a verdict:

| | canonical | alt |
|---|---|---|
| amount (REC, 16 KiDS cells) | TOO LITTLE HAS CROSSED (16 / 16 fail), f_k 0.020-0.051 | TOO LITTLE HAS CROSSED (16 / 16), f_k 0.018-0.047 |
| amount (EX, exact enclosed charge) | same word, f_k 0.022-0.054 | same word, 0.020-0.048 |
| A1 timing (first passage vs MBS1's t*) | A1 NOT MET (16 / 16) | A1 NOT MET (16 / 16) |
| W1 at z 3 | W1 NOT MET AT z 3 (16 / 16) | W1 NOT MET AT z 3 (16 / 16) |

REC and EX agree on every word, so no word is NOT ROBUST.

Said plainly: the record's shell machinery CAN count crossings per shell, but what it gathers is seed-only infall. With
the law off, CMB-cold dust falling onto the ramped point-mass baryons from z 10 gathers only 1.55 M_b inside R_ta by
z 0. Of that, 1.09 M_b has crossed once, 0.61 M_b twice and 0.39 M_b three times. Because the setup is self-similar,
these numbers in M_b are the same at every mass and on both footings. The law's demand inside R_k is 7.4-23.6 M_b.
So the k-crossed charge supplies 2-5 % of it, and 2-4 % of RRG1's reference supply C_R(<R_k) (post hoc P1).

What the machinery cannot give is the crossing fraction of the reference layout's 10-17 M_b inside R_k. That charge
comes from a cosmological perturbation spectrum (an N-body-calibrated, LCDM-like gathering), and the shell code has no
primordial profile beyond the baryon seed. **That fraction is NOT COMPUTABLE here.** Computing it needs an initial
overdensity profile for the reference gathering (for example a peak profile reaching 59.5 M_b at turnaround) in the
same shell code.

## 2. Numbers (REC arm; `xcf1_grade.out` has every cell, EX too)

- Q_k in M_b, the same at every mass: k 2: 0.61 (z 0) / 0.44 (z 0.3). k 3: 0.39 / 0.27. k 4 (MU1):
  f 0.010-0.030.
- f_k at the KiDS cells (canonical): 9.4: 0.020-0.028. 10.45: 0.031-0.043. 10.7: 0.034-0.048. 10.9: 0.037-0.051.
  Alt is about 10 % lower (larger C_law).
- f_k^in, counting only shells inside R_k at z: 0.019-0.044. Dust inside R_k at any count: 0.030-0.059 of C_law.
- Dwarfs (no word): f_k 0.012-0.024 at 8.0 and 0.016-0.026 at 9.0.
- Conversion epochs (cosmic time, charge-weighted median [10th, 90th percentile]):
  - k-th passage: k 2 at z 0: 7.5 Gyr [2.8, 12.5]; k 3: 8.1 [2.9, 12.6]; at z 0.3: 5.9 and 6.3.
  - First passage (collapse) of the same shells: 3.9 [1.7, 6.3] for k 2 and 2.9 [1.5, 4.3] for k 3.
- A1: MBS1's t* is 3.0-10.8 Gyr canonical and 2.6-9.4 alt. The median collapse is earlier than t* in 16 / 16 cells on
  each footing. The share of the converted charge that collapsed after t* is 0-0.24 canonical and 0-0.40 alt; it is
  0 at log M_b >= 10.45. Counted on the k-th passage epoch instead (P1, no word), A1 is met in 10 / 16 cells.
  t* recomputed for the actual Q_k has no root in (0.05, 13.8) Gyr. With Q_k <= 0.61 M_b, below X_0 = 2.37, D_ta
  never reaches zero there, so the infall does not pay at any epoch for a charge this small.
- W1: BBN and CMB come before the run starts (z 10, pure Hubble flow), so there are no crossings there by
  construction; this is not a test. At z 3, 0.11 M_b has crossed once and 0.026-0.038 M_b has crossed k times. That is
  5-7 % of the z 0 k-crossed charge, every cell. C* therefore converts inside forming galaxies before z 3. This says
  nothing against the FRW background, which has no crossings.

## 3. Known answers and MUTATE (`xcf1_grade.out`)

| check | value | record | |
|---|---|---|---|
| KA1 law-on canonical 10.45 series vs XJ1 stored | max rel 0.0; R_fold(z 0) 139.305 kpc | 139.30 | PASS |
| KA2 R_2 / R_fold, R_3 / R_fold at z 0 | 0.6820, 0.5352 | 0.68, 0.535 | PASS |
| KA3 law-off canonical 10.45 vs FLD1 stored law-off run | max rel 0.0; R_fold(end) 160.867 kpc | 160.87 | PASS |
| KA4 R_2 from per-shell counts vs series R_2 | rel 0.0 | | PASS |

MUTATE:
- MU1 (k -> 4): f 0.010-0.030, TOO LITTLE, word unchanged (expected; it is aimed the other way).
- MU2 (demand / 10): f 0.185-0.514, TOO LITTLE, word unchanged. This is the twin that had to bite.

Hence NO VERDICT.

## 4. Limits

- Spherical, radial orbits, point-mass baryons with FLD1's 1 Gyr ramp, no mergers, no primordial perturbation beyond
  the seed. The centre passage is the reflection at a 0.3 kpc wall.
- REC uses the record's independent-shell equation, which is not exact behind the fold; EX corrects that and changes
  nothing.
- Only the C* dust phase was run (law off throughout). Conversion feedback on the later infall is not modelled.
- Files: `xcf1_shells.py` (runner, insertions only), `xcf1_grade.py`, `xcf1_posthoc.py`, `runs/` (25 runs),
  `run_all.txt`. Compute: about 19 CPU-min, under nice 19, five at a time.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
