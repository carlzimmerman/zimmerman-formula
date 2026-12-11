# FRS1 stage 2 result: the forest row at flux level, relative to dust (DESI DR1 P1D)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy. Criteria: `FROZEN_CRITERIA_STAGE2.md` (992e8b9ef2, committed alone), implemented literally in
`frs1_flux.py`; numbers in `frs1_flux.out` / `.json`, mutations in `frs1_flux_MUTATE.out` / `.json`, log `run_frs1_flux.txt`.

## Stage word

**FOREST ROW HOLDS AT FLUX LEVEL (split law; lognormal build; relative to dust), FRAGILE.**
k*_flux = 100 per Mpc (members 100, 300 and the control NOT EXCLUDED; 30 and below EXCLUDED). FRAGILE because the
k*_flux member 100 carries FRAGILE (its lambda_P x 0.5 and Gaussian-cut brackets exceed 4). Classes monotone in k_c;
no member NOT RESOLVED. Beside, no word: k*_T = 30 (reading T, members 5.67 to 100).

## Known answers (all PASS)

- (a) T^2 = 1 through the member path: R_F == 1 exactly at every mode and own-block Delta chi^2 = 0 in all 24 primary
  parts (12 bins x 2 seeds; the anchors were required); gate at r = 1 returns 0; DESI md5 33d7fc21bfd3d745ed71a0bbe80ca433.
- (b) matter ratio M/R (pk3d, seed mean) at k 1, 3, 5 h/Mpc, every member, every anchor: 72/72 within 0.02 + 0.25|T2_B - 1|
  (largest misses, all inside: k_c 1 at z 4.4, k 1: 0.2615 against 0.2908, tol 0.197; 5.67 at z 4.4, k 1: 0.9385 against
  0.9474, tol 0.033). Also checked on the variable-(A), H1 and N 256 bracket fields: 216/216 inside.
- (c) control k_c 1e4: max |R_F - 1| over the DESI range of every bin, each seed, 2.2e-6 (line 1e-3); Delta chi^2 1.9e-7
  (line 0.04).
- (d) max |<F> - F_bar| over 744 exponential fluxes (every field and variant) 5.3e-14 (line 1e-4).
- (f) transfer code against `frs1.json` (A, H2, split arm, six bins + k5, z 3 and z 2, members 0.7, 1, 5.67, 14.2, 30,
  1e4): max |diff| 0 (line 1e-6). The production call (all 12 DESI z in one step grid) differs at z 3 by 1.1e-10.

## Class table (reading F; 12 bins, 755 points, full covariance; seed mean of the per-seed ratios)

| k_c per Mpc | Delta chi^2 | seed 0 / seed 1 | anchor (3 own blocks, seed 0) | bracket 12-bin range | class |
|---|---|---|---|---|---|
| 0.7 | 158400 | 159200 / 157800 | 31640 | 108100 to 184400 | EXCLUDED AT FLUX LEVEL |
| 1 | 144000 | 142500 / 145900 | 27370 | 95410 to 173600 | EXCLUDED AT FLUX LEVEL |
| 5.67 | 14040 | 13140 / 15060 | 1956 | 4569 to 22110 | EXCLUDED AT FLUX LEVEL |
| 14.2 | 1233 | 1170 / 1315 | 173.9 | 142.1 to 3507 | EXCLUDED AT FLUX LEVEL |
| 30 | 117.2 | 113.2 / 123.7 | 17.37 | 10.57 to 753.8 | EXCLUDED AT FLUX LEVEL |
| 100 | 1.381 | 1.323 / 1.484 | 0.2097 | 0.1508 to 39.88 | NOT EXCLUDED AT FLUX LEVEL, FRAGILE (lambda_P x 0.5: 6.446; cut on the Gaussian: 39.88) |
| 300 | 0.01824 | 0.01748 / 0.01979 | 0.002747 | 0.002312 to 1.00 | NOT EXCLUDED AT FLUX LEVEL |
| 1e4 (control) | 1.9e-7 | 3.3e-7 / 2.9e-7 | 7.8e-8 | 1.6e-9 to 2.1e-6 | NOT EXCLUDED AT FLUX LEVEL |

Lowest bracket per excluded member: 5.67 lambda_P = 100 proper kpc 4569; 14.2 same bracket 142.1; 30 same bracket
10.57 (then lambda_P x 2 37.49, H1 63.98). No bracket crosses the gate for 0.7 to 30. For 100 the brackets that cross
upward are lambda_P x 0.5 (6.446) and the Gaussian cut (39.88); every other is 0.15 to 2.45. Size of the effect, R_F at
k_v 0.003 / 0.01 / 0.02 s/km, z 3: 0.7: 0.531 / 0.100 / 0.059; 5.67: 1.100 / 0.858 / 0.589; 14.2: 1.045 / 0.974 / 0.878;
30: 1.015 / 0.993 / 0.964; 100: 1.0016 / 0.9993 / 0.9961; 300: 1.0002 / 0.9999 / 0.9996 (per anchor and bin in `.out`).
Per-bin own blocks peak at z 2.6 to 3.4 for every member (e.g. 30: 6.7 at z 2.2, 13.8 at z 3.4, 1.2 at z 4.4).

## Reading T (thermal state free; anchors, seed 0; sets no class)

| k_c | Delta chi^2_T | reading F, same blocks and seed | minimum per anchor z 2.2 / 3.0 / 4.4 (grid point) | tag |
|---|---|---|---|---|
| 5.67 | 1677 | 1956 | 516.6 / 1062 / 97.87 (lambda_P x 0.25, T0 x 0.5) | - |
| 14.2 | 77.9 | 173.9 | 29.66 / 44.57 / 3.668 (lambda_P x 0.25) | - |
| 30 | 0.927 | 17.37 | 0.0927 / 0.557 / 0.277 (lambda_P x 0.5, T0 x 1, gamma 1.5 at all three) | THERMALLY DEGENERATE AT THE ANCHORS |
| 100 | 0.210 | 0.210 | 0.0833 / 0.1135 / 0.0129 (the fiducial point) | - |

k*_T = 30. Grid entry: lambda_P scales the member's gas smoothing; T0 enters only the broadening width
b = 12.85 sqrt(T0/1e4 K) (1 + delta_gas)^((gamma-1)/2) km/s (the FGPA amplitude is absorbed by the mean-flux tuning);
gamma enters beta = 2 - 0.7 (gamma - 1) and the broadening slope. The reference stays at the fiducial state.

## Mutations (all bite)

- M1 cut doubled in the log, member 14.2: anchor Delta chi^2 509.7 against 173.9 (x 2.93; line >= 1.5).
- M2 control on seed-1 white noise against the seed-0 reference: 969.1 (line > 4).
- M3 unit slip (k_c read in h/Mpc), member 14.2: 511.7 against 173.9 (x 2.94; line >= 1.25 either way).

## Departures and readings taken (stricter where ambiguous)

- "Anchor value" and every bracket ratio use the sum of the three anchor own blocks (the frozen text), not the joint
  anchor block; the DESI covariance has cross-bin terms, so the two differ (100: 12-bin joint 1.381 against the sum of
  12 own blocks 1.023).
- (b) required also of the variable-(A), H1 and N 256 bracket fields (section 6 implies it); all pass.
- (c) checked per seed (not only the seed mean), on modes up to the larger of the bin's last DESI point and FRZ3R's k_max.
- THERMALLY DEGENERATE compares Delta chi^2_T with reading F on the same three own blocks and seed 0 (17.37 for 30).
- Monotonicity checked with the control included; "largest excluded member" taken as the largest member below k*_flux.
- Below the first transfer node (0.05 h/Mpc) T^2 is held at its first value (it touches only the zero mode).
- The six anchor primary parts were computed first in their own invocation (the known answers were checked on them),
  then the full plan resumed; frozen stage order unchanged. `forest_setup` was executed from its own function text,
  not the whole `ss1_cosmo.py` prefix (same md5, same 755 points).
- Velocities: each field's own Gaussian, seed 0 (frozen); FRZ3R used seeds 0 and 1.
- h: member Jeans factor with 0.674 (stage 1); H2's background is CLASS h 0.65 (growth history only); box, P_lin and the
  velocity per cell use FRZ3R's h 0.6736, Om 0.3138; a box mode k h/Mpc takes T^2(k_h = k).

## Flags

- The Gaussian-cut bracket moves the near-threshold members by large factors (100: x 28.9; 300: x 54.8; 30: x 6.4):
  exponentiating a Gaussian with power P_lin T^2 builds a different field from the lognormal target, and a small linear
  cut there grows. It is the bracket that makes 100 FRAGILE.
- Reading T moves 30 from 17.37 to 0.93 at the same grid point at all three anchors (member gas smoothing half the
  fiducial, T0 and gamma fiducial); its gamma 1.2 points are 4.4 to 188. Not interpreted further here.
- Peak memory of the full job was 48.3 GB (anchor-only run 14.3 GB); cause not isolated; no swap; numbers unaffected.
- Only the grading was re-run (byte-identical). Fields were not regenerated, so bit-level reproducibility of the
  4-thread FFTs is not checked.

## Limits (as frozen)

A relative statistic assuming dust with the fiducial gas describes the data (absolute dust fits NOT DIAGNOSTIC); reading F
has no nuisance marginalisation (reading T is the bracket on that). A lognormal build, not hydrodynamics; lambda_P and the
mean flux PROVISIONAL. The gas follows plain gravity of the charge above lambda_P; one family (constant comoving k_c);
nothing about galaxies is graded. Wall time 56 min compute (projection 1.21 h); no stage dropped.
