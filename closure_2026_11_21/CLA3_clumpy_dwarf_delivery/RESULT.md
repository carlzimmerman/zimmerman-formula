# CLA3 RESULT: does clumpy assembly deliver the law's inner held charge for dwarfs, at their exact mass, resolved? (2026-11-22)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited (CLA2's scripts copied and changed here; CLA2's S runs and draws read only). Criteria `FROZEN_CRITERIA.md`,
sha256 72301d36b5b5e5c115705b443819f78f9d404e31db26c6bc74be4b0fe7e08d7e, frozen 2026-11-22T15:29:29Z, before any
physics run. No amendment before the graded numbers; P1 (POST HOC, reported only). Not blind (CLA2 read in full;
disclosed). Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

**Lane word: NO VERDICT on both footings**, and behind it **NOT RESOLVED**.
- KA4 fails on the unchanged per-run NFW rms rule: two of 18 graded halos have rms 0.0526 (limit 0.05): 9.4 draw 35
  and 9.0 draw 3. The fixed dwarf slope rule (section 1.4) passes at both masses (median Delta_gamma +0.19 at 9.4,
  +0.24 at 9.0; c / Duffy 1.06 and 1.16). KA1-KA3 and KA6 pass.
- The softening ladder does not converge. Three of four cells have a last step above 10 % (-12.6, -19.3, -21.5 %).
  Only z 0, k 2 passes, with a step of -8.7 %, so Richardson gives C = -44 % ± 0.18 dex. No cell has a resolved D, so
  the frozen amount word is "NOT RESOLVED". The twins could not be evaluated: the grader prints "DOES NOT BITE", but
  that is not a twin failing (P1).

| | canonical | alt |
|---|---|---|
| lane word | NO VERDICT (KA4 rms; ladder NOT RESOLVED) | NO VERDICT (same) |
| frozen amount word | not available (no resolved value) | not available |
| P1, reported only: rung-0 fit (unresolved) | DWARFS SHORT (9.0 z 0 k 2, k 3) | DWARFS SHORT (9.0 z 0 k 2, k 3; z 0.3 k 2) |
| P1, reported only: finest rung (eps_c / 2.25) | DWARFS SHORT (9.0 z 0 k 2, k 3) | DWARFS SHORT (9.4 z 0 k 3; 9.0 z 0 k 2, k 3) |
| MUTATE on the P1 words | MU1 (x 2.5) -> DELIVERED: bites; MU2 (S) -> SHORT 8 / 8 | same |
| scatter word | SCATTER TOO LARGE (0.100 dex vs 0.054) | SCATTER TOO LARGE (0.100 dex vs 0.054) |

**Plainly.** Clumpy assembly does not deliver the dwarf held charge in these runs. At log M_b 9.0 the rung-0 fit is
0.70-0.76 canonical (0.64-0.69 alt). Its 95 % upper bound is below 0.794 at z 0. No cell at 9.0 reaches the band at
any resolution.
At 9.4 the rung-0 fit is 0.79-0.88 canonical (0.71-0.79 alt).
Making the softening finer lowers D further and has not stopped: rung 2 / rung 0 is -10 to -27 % per seed at z 0. At
the finest rung every dwarf cell is 0.57-0.74 canonical (0.51-0.67 alt).
"Resolved" cannot be stated, because the trend is still moving. Every rung moves D away from the band, never toward it.
The smooth control S does not move with resolution: +0.4 / +2 % at z 0. So the falling trend comes from the clumps or
mergers, or from two-body relaxation in them, and not from the integrator. That is a hypothesis; it was not tested.
The crossed fraction is not the problem (fitted f_k 0.77-0.94). Hierarchy still gives about 1.6-2x the smooth control.

## 2. D per dwarf cell (H rung-0 local fit at the exact mass; S own mass; window median and 0.10-dex gate reported)

| footing | log M_b | z | D_2 fit (sigma dex) | D_3 fit (sigma dex) | slope | window median D_2 / D_3 | gate-0.10 median D_2 / D_3 (n) | S D_2 / D_3 | f_2 / f_3 fit |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 9.4 | 0 | 0.786 (0.068) | 0.790 (0.064) | -0.04 | 0.911 / 0.918 | 0.895 / 0.859 (4) | 0.446 / 0.426 | 0.937 / 0.885 |
| canonical | 9.4 | 0.3 | 0.875 (0.037) | 0.854 (0.036) | +0.2-0.26 | 0.848 / 0.821 | 0.720 / 0.723 (4) | 0.346 / 0.343 | 0.918 / 0.868 |
| canonical | 9.0 | 0 | 0.703 (0.026) | 0.719 (0.025) | +0.44-0.54 | 0.681 / 0.686 | 0.703 / 0.695 (4) | 0.432 / 0.423 | 0.794 / 0.772 |
| canonical | 9.0 | 0.3 | 0.736 (0.044) | 0.762 (0.044) | +0.43-0.50 | 0.623 / 0.637 | 0.655 / 0.663 (4) | 0.317 / 0.324 | 0.858 / 0.791 |
| alt | 9.4 | 0 / 0.3 | 0.713 / 0.794 | 0.717 / 0.774 | | 0.827 / 0.769 (D_2) | | 0.405 / 0.314 (D_2) | same f |
| alt | 9.0 | 0 / 0.3 | 0.638 / 0.668 | 0.652 / 0.692 | | 0.618 / 0.565 (D_2) | | 0.392 / 0.288 (D_2) | same f |

The 9.4 z 0 fit is pulled down by draw 23. Its centre looks caught in a merger: D_2 0.29, and its z 0.3 mass is 0.59
dex below its z 0 mass. Leaving it out (P1, reported only) gives D_fit 0.91 canonical / 0.83 alt at rung 0, and
0.71-0.76 / 0.65-0.69 at the finest rung.
Leaving out 9.0 draw 3 (f_k = 0 at z 0) moves the 9.0 cells by at most +0.03.
Pooled with CLA2's 16 runs (reported only), 9.4 z 0 gives 0.82 / 0.84 canonical at rung 0.

## 3. Resolution ladder (log M_b 9.4; seeds 0, 8, 16; each rung at its own mass)

Rung 0: eps_c, N_g 44 (33k particles). Rung 1: eps_c / 1.5, N_g 50 (49k). Rung 2: eps_c / 2.25, N_g 58 (77k).
eps_c at z 0 is 1.78 kpc physical at 9.4.

| footing (canonical; alt identical in steps) | step 0->1 | step 1->2 | per seed rung 2 / rung 0 | rule | C |
|---|---|---|---|---|---|
| z 0, k 2 | -8.9 % | -8.7 % | -10.2, -20.5, -19.2 % | Richardson p 0.5 (clamped) | -44 % (sigma_sys 0.175 dex) |
| z 0, k 3 | -10.2 % | -12.6 % | -16.0, -27.2, -20.8 % | NOT RESOLVED | - |
| z 0.3, k 2 | +5.0 % | -19.3 % | -19.1, -21.8, -3.7 % | NOT RESOLVED | - |
| z 0.3, k 3 | +6.0 % | -21.5 % | -23.8, -26.7, +3.0 % | NOT RESOLVED | - |

Halo masses agree across rungs to 0.02 dex. The Poisson error of F at rung 2 is 0.9-1.7 %, far below the steps, so
particle noise is not what moves F. Seed 16 at z 0.3 swings by +30 to +47 % at rung 1 (f_k 0.16-0.29 there), which
points to merger timing.
CLA2's fixed-y measure (reported only) gives -8.6 / -16.4 % (z 0 k 2) and -10.0 / -21.1 % (z 0 k 3).
The S control at rung 2 is 0.448 / 0.436 against 0.446 / 0.426 at rung 0 (z 0), so its D does not change with
resolution.
"Resolved D with its bound": not available in any cell. The single extrapolated cell is 9.4 z 0 k 2: 0.437, one-sided
95 % range [0.21, 0.89] canonical (0.397 [0.19, 0.81] alt); for 9.0 z 0 k 2 it is 0.391 [0.20, 0.77] / 0.355
[0.18, 0.70]. A p of 0.5 means the trend is not shrinking, so these extrapolations are weak.

## 4. Scatter

Residual scatter of log10 D about the local fit at z 0, as the 16-84 half-width (rung 0):
- 9.4: 0.100 (k 2) and 0.091 (k 3) dex; rms 0.18 / 0.17, driven by draw 23.
- 9.0: 0.071 and 0.066 dex.
- At z 0.3: 0.085-0.091 at 9.4 and 0.059-0.060 at 9.0.
- Implied scatter of log g at R_k: 0.06-0.09 dex.

Word: **SCATTER TOO LARGE (0.100 dex vs 0.054)** on both footings. Without draw 23 (P1, reported only), 9.4 z 0 drops
to 0.049-0.054 dex, but 9.0 stays at 0.066-0.071.

## 5. Known answers, draws, MUTATE

| check | result |
|---|---|
| KA1 bookkeeping; KA2 ODE (EdS 5.5517, z 0 11.7627, z 0.3 8.5200); KA3 sigma_8 0.8353 | PASS |
| KA4 slope rule (1.4) | PASS: 9.4 median Delta_gamma +0.19, 9.0 +0.24. CLA2's absolute window would also pass: median slopes -1.99 and -2.11 |
| KA4 c / Duffy | PASS: 1.058 and 1.155 |
| KA4 per-run NFW rms <= 0.05 | **FAIL**: 9.4 draw 35 and 9.0 draw 3 at 0.0526 |
| KA6 coverage | PASS: 9.4 n 10 (5 below / 5 above the target); 9.0 n 8 (3 / 5) |
| mass targeting | the offset correction (input T - 0.176) centred the sample: 9.4 runs at 9.13-9.53, 9.0 at 8.68-9.16; every run fell in the ±0.35 window; 4 / 10 and 4 / 8 would pass CLA2's 0.10 gate |
| draws | 9.4: 36 pre-screened, 10 passed, 10 run. 9.0: 13 pre-screened, 8 passed, 8 run (draws.json) |
| MUTATE (frozen) | not evaluable (no resolved value) |
| MUTATE (P1 words) | MU1 x 2.5 -> DELIVERED (bites), MU2 S -> SHORT 8 / 8 |

## 6. Compute (tally from logs/spent.json and logs/nbody.log, every job)

All jobs ran one at a time, at nice 19, under `caffeinate -i`: 8,459 s of GPU wall (2.35 h). That breaks down as
18 production runs (3,565 s), 6 ladder runs (4,207 s: rung 1 366-408 s, rung 2 984-1,034 s) and the S rung-2 run
(688 s). Setup took under 1 s; the grader and P1 took a few minutes of CPU each. No sleep gaps. runs/ is 67 MB; free
disk was unaffected.

## 7. Files (all in this folder)

FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, cla3_setup.py -> .json / .out, cla3_nbody.py (copy of CLA2's,
changed per 1.1), cla3_drive.py, draws.json, cla3_grade.py -> cla3_grade.out / .json, cla3_posthoc_P1.py -> .out /
.json, logs/ (nbody.log, drive.out, status.txt, spent.json, grade.log, drive_start.txt), runs/ (25 run files).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
