# CLA1 RESULT: does hierarchical (clumpy) assembly of law-off cold dust deliver the law's demand inside R_k, and has it crossed k times? (2026-11-21)

Scratch lane, untracked (commit freeze); nothing committed or pushed; nothing downloaded; no existing file edited.
Criteria `FROZEN_CRITERIA.md`, sha256 acbed229de5a8f8c57e7ccfcaa79f3268041716a578778bdfb9b1cbdc66dba73, frozen
2026-11-22T03:33:37Z, before any physics script. Amendments: A1 (POST HOC, KA2), A2 (time step and resolution, before
any production output), P1 (POST HOC, reported only). Not blind (disclosed). Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words

**Lane word: NO VERDICT** on both footings. Three frozen gates fail:
- known answers: KA2 (the reference's Delta_ta formula at z 0.3), KA4 (one halo too small to measure a slope), KA5
  (the 3D replica of RTN1's device delivers 2.4-3.9 times RTN1's D_k);
- convergence: softening x 2 moves F at R_k by -10.5 to -14.9 % (limit 10 %), N_g 52 by -2.7 to -12.9 % -> by itself
  this would be NOT RESOLVED.

Graded words, standing only behind those failures:

| | canonical | alt |
|---|---|---|
| hierarchical (H, median of 3 seeds) | **STILL SHORT** (4 cells < 0.794: all log M_b 9.4; 5 cells > 1.26) | **STILL SHORT** (4 < 0.794 at 9.4; 4 > 1.26) |
| per-seed words | STILL SHORT x 3 | STILL SHORT x 3 |
| smooth spherical control (S) | STILL SHORT (14 / 16 cells < 0.794; only 10.9 z 0 above) | STILL SHORT (16 / 16) |
| MUTATE MU2 (supply x 2.5, applicable) | OVERSUPPLIED: bites | OVERSUPPLIED: bites |

Plainly: **in amount, hierarchical assembly does what the NFW reference says, not what the spherical device says.**
D_k(H) is 0.71-1.64 canonical / 0.64-1.49 alt, against the reference's 0.78-1.42 / 0.71-1.29, and against 0.41-0.84 /
0.37-0.76 for the same patch with the fluctuations removed. Hierarchy raises the inner charge by a factor of 1.4-2.3
over the smooth control. But it does not land in the band everywhere: the dwarf end (log M_b 9.4) is short by 10-35 %,
and the 10.45-10.9 cells at z 0.3 are over by up to 30 %. Halo-to-halo scatter is large (P1: D 0.70-1.80 at the halo's
own mass). **The crossed fraction is not the problem:** f_k(H) = 0.88-0.95 in every cell (S: 0.32-0.56). Hierarchical
charge inside R_k has crossed 2-3 times almost everywhere, unlike RTN1 / XCF1's 0.02-0.05.

## 2. D_k per cell (canonical; alt is 8-10 % lower in D, same f)

| z | k | log M_b | demand | D_H | D_S | reference | f_H | f_S |
|---|---|---|---|---|---|---|---|---|
| 0 | 2 | 9.40 / 10.45 / 10.7 / 10.9 | 21.4 / 14.2 / 12.8 / 11.9 | 0.71 / 1.02 / 1.11 / 1.21 | 0.46 / 0.70 / 0.78 / 0.84 | 0.78 / 1.08 / 1.17 / 1.24 | 0.93-0.95 | 0.56 |
| 0 | 3 | same | 16.7 / 11.0 / 10.0 / 9.2 | 0.72 / 1.02 / 1.12 / 1.21 | 0.46 / 0.70 / 0.77 / 0.84 | 0.81 / 1.11 / 1.20 / 1.28 | 0.89-0.92 | 0.45-0.47 |
| 0.3 | 2 | same | 17.3 / 11.4 / 10.4 / 9.6 | 0.71 / 1.35 / 1.51 / 1.64 | 0.41 / 0.60 / 0.66 / 0.71 | 0.89 / 1.22 / 1.32 / 1.40 | 0.94 | 0.43 |
| 0.3 | 3 | same | 13.4 / 8.9 / 8.0 / 7.4 | 0.73 / 1.26 / 1.41 / 1.53 | 0.41 / 0.60 / 0.66 / 0.71 | 0.91 / 1.24 / 1.34 / 1.42 | 0.89 | 0.32 |

D_k^x = D f (charge inside R_k that has crossed k times): 0.65-1.55 canonical, 0.59-1.40 alt; STILL SHORT at 9.4.
Every row, both footings: `cla1_grade.out`. Per halo at its own mass: `cla1_posthoc_P1.out`.

## 3. Known answers, convergence, MUTATE

| check | result |
|---|---|
| KA1 Delta_ta from the RRG1 rows; R_2 / R_fold, R_3 / R_fold | 11.810 / 10.101; 0.6820 / 0.5352: PASS |
| KA2 ODE Delta_ta (EdS check 5.552) | z 0 11.763 (11.81) PASS; z 0.3 8.520 vs 10.101: FAIL (the reference's interpolation; A1) |
| KA3 sigma8 (CLASS, KD1) | 0.835: PASS |
| KA4 NFW-like halos | rms resid 0.013-0.034; c / Duffy 1.04 (9.4 group), 1.23 (10.7); slopes -1.75 to -2.23; FAIL only because the 427-particle halo (10.7 seed 2) has an empty slope bin (NaN) |
| KA5 3D replica of RTN1 (A 11.3, 10.45) | turned-around 56.4 M_b vs 59.32: PASS; D_k 0.60-0.71 vs RTN1 0.18-0.27 (x 2.4-3.9): FAIL |
| convergence N_g 52 / eps x 2 vs N_g 40 | F -2.7 to -12.9 % / -10.5 to -14.9 %; f_k within 0.06: FAIL (NOT RESOLVED) |
| MU2 (x 2.5) | OVERSUPPLIED on both footings: bites. MU1 (S for H): STILL SHORT (not applicable). MU3 (k 5): STILL SHORT |

KA5's failure is itself a finding: the same seed-only initial state evolved in 3D (orbits not radial, no reflecting
wall) puts 2.4-3.9 times more dust inside R_k than RTN1's 1D independent-shell device. Part of RTN1's shortfall
(0.12-0.32) is therefore the 1D device, not the physics. Even so, the 3D seed-only device stays short (0.60-0.71).

## 4. Limits

- Isolated sphere (no external tides), 2.5e4 particles in the patch (N(<r_ta) 4,000-11,000 for the well-formed halos),
  three seeds per mass. The constrained peak missed its mass in two of six halos (one by 1.1 dex), so the group medians
  carry that scatter (P1). Resolution moves F by up to 15 %, mostly downward, which would deepen the dwarf shortfall
  and shrink the z 0.3 excess.
- Particles carry the total matter (as the reference NFW); the baryon point is a softened mass at the tracked centre;
  no disc, no feedback, no adiabatic contraction beyond that point. Law off throughout (the dust phase only); the
  conversion to held charge is not modelled.
- "Crossing" = a pericentre about the main progenitor inside its r_200m (5 % hysteresis); crossings inside earlier
  progenitors are not counted, so f_k is a lower bound in that sense.
- Compute: 12 production runs, 62-626 s each, about 36 min of GPU wall in total, nice 19, one at a time; plus one
  aborted N_g 48 run (5 min) and one N_g 24 smoke run (2 min).

Files: `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`, `AMENDMENTS.md`, `cla1_setup.py` -> `cla1_setup.json/.out`,
`cla1_nbody.py`, `run_cla1.sh`, `jobs.txt`, `runs/*.npz` (23 MB), `logs/nbody.log`, `cla1_grade.py` ->
`cla1_grade.json/.out`, `cla1_grade_MUTATE.out`, `run_grade.txt`, `cla1_posthoc_P1.py/.out`.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
