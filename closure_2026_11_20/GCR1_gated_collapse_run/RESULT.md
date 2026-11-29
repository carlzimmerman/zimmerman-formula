kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

# GCR1 RESULT: the F3C gated collapse at the BBN line (mu_K = 8.89e6 per Mpc), spherical, both footings (2026-11-20)

Criteria sealed before any script (SEAL.md). A1 was written before any graded run; A2 and A3 are post hoc and report
readings beside the frozen label, never replacing it. Untracked; nothing committed. Footings never pooled.

## Verdict

| footing | frozen label (raw / blend stiffness) | A2 reading, post hoc (raw / blend) |
|---|---|---|
| canonical | NO VERDICT (numerical limit: KA6) / same | FAILS AT S2 (S2-1) / FAILS AT S1 (S1-0) |
| alt | NO VERDICT (numerical limit: KA6) / same | FAILS AT S2 (S2-1) / FAILS AT S1 (S1-0) |

All NOT ADOPTED. No stage passes at any frozen xi in either reading.

- **Frozen label NO VERDICT:** KA6 required u^3 <= 1e-6 (u <= 0.01) on the coarse flow at xi = 10^-2.1. Every run fails
  it (u^3 = 1.5 to 9.9e4): the smoothed U = -lap n/(mu^2 rho_d0) reaches 0.37, mostly inside r_M. KA6's force part
  passes everywhere (|A|/g <= 4.3e-9).
- **A2 reading:** a row is certified only where the dust branch is intact (u < 0.874) up to the time it is read. At the
  lower raw edge S1-0 is uncertified and S2-1 decides; at every other xi S1-0 fails first. S2-1 fails at every xi in
  every run.
- **Deciding number (S2-1):** the first fold outside 3 kpc (z 7.5-7.7 for z_i 10, z 17-23 for z_i 30; r_c 3-15 kpc)
  has R x xi = 5.6e4 to 2.35e6, so R >= 1.4e4 even at the largest frozen xi (10^0.6). The band stays coercive only while
  R <= m/sqrt(max S'') (135 / 143 raw; the blend lowers it). The fold is non-coercive with A_inf < 0: unhealthy by 2 to 4
  orders of magnitude. This is CP02's failure mode, now at m = 193 / 204.

## The stages (computed numbers; the A2 word where one is given)

- **S1 junction.** S1-0 FAILS wherever certified: on [r_M, 60 r_M] U peaks at 1.4e-4 to 0.15, so u < 0.874 at every
  snapshot for xi >= 0.17 and no held interior can start. |A|/g <= 4.3e-9 (a held clock needs ~1): the clock is never
  held, and BCS1 O2's junction never forms. S1-1 to S1-3 not computed (stage killed). Just outside 60 r_M at z = 0 the
  dust overdensity is 0.37-12 (reported).
- **S2 band entry.** S2-1 FAILS (above). Computed, not graded: 494-616 folds per run at z = 0 with median R x xi
  560-1890, above the coercive line at every frozen xi except at the alt upper edge, where the lowest median sits at it
  (R 140 against 143). The smallest values (0.17-35) come from under-resolved phase windings and bias toward health.
  COL1's centre event (0.04-0.13 Gyr after start): R x xi >= 7e14.
- **S3 delivery** (frozen NO VERDICT; KA7 also failed, so the scale-free L1 map is uncertified). Polarization in fold
  layers is 4.5e-4 to 2.0e-3 of M_cold inside 60 r_M: >= 99.8 % of the delivered charge is extra dust, none in the law's
  standing state. Delivery equals the law-off, gate-off (CDM-like) point-seed collapse, since the gate is open on every
  certified resolved scale (same rules both sides). Dust-only lensing over the law's halo at 100 / 300 kpc (L0):
  0.05-0.33 / 0.03-0.21. S3-2 (KiDS extra-dust ceiling) not graded.
- **S4.** H4 MET: every QSG2 channel, both footings, POLY and TPA1 at mu_B1b (z_first 0.1-1 below QSG2's 1e7 grid
  cell). Reported: the first seed halos (LIGHT, z ~ 50, r_vir 37 pc, mu r_vir ~ 330) reach the band themselves at
  R x xi = 1.2-2.8e7, unhealthy at every xi. H8 NO VERDICT (rests on KA2's slope, A1 c); computed f at 2-4 R_d:
  0.03-0.10 (z_i 10), 0.17-0.63 (z_i 30), against 0.33 / 0.19.

**Delivery Y = M_cold(< 60 r_M,obs) / M_b,obs at z = 0** (need 59.49 / 59.50; data-normalized 98.9 / 89.4), canonical /
alt, log M_b 9.5 -> 11:

| bracket | z_i 10 | z_i 30 |
|---|---|---|
| L0 none (= L2 never accreted) | 2.48-3.27 / 2.42-3.06 | 6.64-8.31 / 6.37-7.82 |
| L1 F_b 0.091 removed after collapse, direct runs (A3) | 16.7-23.9 / 16.2-23.0 | 43.9-49.3 / 46.2-49.7 |

- Best case 49.7 (alt, 10.5, z_i 30); with the turned-around charge ejected past r_ta added back, at most 56.6 < 59.5.
- At 10 / 30 r_M (lines 9.51 / 29.50): L0 0.56-2.94 / 1.62-5.72; L1 2.6-16.3 / 9.0-31.9 (Y_10 NO VERDICT, A1 c).
- The scale-free map gave L1 within 5 % (z_i 10) and 15 % (z_i 30) of the direct runs.

## What it means, plainly

At the BBN line the gated dust is cold, self-gravitating dust. Its polarization on a resolved scale L is
Pi ~ N/(mu L)^2 (about 1e-8 of the charge on kpc scales), so the gate stays open and the collapse is the CDM one.
- **Delivery rises** above action (A)'s 1.727 per baryon (x1.4 to x4.8 at 60 r_M, L0), but all of it arrives as extra
  dust; the law's held state is never reached.
- **Every fold caustic** shuts the gate in a sub-parsec layer at R ~ 1e4-1e6, deep in the band. Any route to a held
  interior must convert dust to polarization where the ungated dust density is <= ~135 xi rho_d0; the collapse leaves
  92-2435 rho_d0 at 10 r_M.
- **The amount still falls short:** even with 91 % of the baryons removed after collapse and an instant z 30 seed,
  Y_60 <= 50 (<= 56.6 with ejected charge restored), below 59.5 and well below 89-99.
- **SLR2a's step 2 is answered:** this gated collapse does not reach SLR2a's state and enters the unhealthy band at the
  first fold.

Limits: radial orbits only; point seed (no primordial region perturbation, so AMW1's F_c = 1 route is not modelled);
collisionless diffuse baryons; 1 kpc softening; no substructure; CP02's coefficients applied pointwise; planar fold
layers. The z_i 30 heavy-seed runs throw turned-around charge past r_ta (up to 7.3 M_b,obs in L1, 0.2 M_b in L0).

## Checks, amendments, MUTATE

- **Known answers:** KA1 1.7264 / 1.7263 vs 1.7271 / 1.7273 PASS; KA3 0.08246 / 0.07121 vs 0.0824 / 0.0712 Gyr PASS;
  KA4 5.9e-5 PASS; KA5 PASS (CP02 examples to 1.7e-10; c_pol = 1.058). KA2: mean density inside r_ta 5.666 PASS; slope
  -2.412 on [0.05, 0.3] r_ta misses the band edge -2.40: FAIL (reported: -2.248 on [0.01, 0.1]; r_ta(1)/r_ta(0.5) =
  2.530 vs 2.520). KA6 FAILS as frozen; KA7 FAILS (0.20-0.47 vs 2 %).
- **A1 (before any graded run):** the first known-answer run ejected inner shells (KA2 4.93, KA4 5.6e-2) through a
  0.3 kpc self-gravity core. Shell self-gravity is now exact Gauss outside eps = 1 kpc, harmonic inside (a first Plummer
  version biased the background and was revised). KA4 is graded at eps = 0.01 kpc. Rows resting on KA2's slope were
  named before any graded number. The first and second outputs are kept.
- **A2 (post hoc):** KA6's intended meaning, rows certified in time; graded runs re-executed with added diagnostics only,
  shared outputs equal to `runs_first/` (difference 0.0). **A3 (post hoc, reported):** L1 computed directly at the seed.
- **MUTATE (all bite):** M1 planted held interior (J0): S1-0 flips to PASS; S1 then passes at the centre and upper xi and
  fails S1-2 at the lower edge. M2 exterior held (I0): S1-2 fails at every xi (R_I 7.6e13-2.2e17). M3 gamma_L x 1e40:
  S2-1 healthy everywhere. M4 self-gravity off: Y_60 2.90 -> 1.92 (x1.51 against x1.5: marginal).

## Compute (all stage logs) and files

Known answers 37.4 + 32.8 + 35.5 s; graded runs 166.0 s + re-execution 164.2 s; seeds 1.7 s; grading and MUTATE 0.5 s;
L1 direct 484.9 s; scratchpad development checks about 215 s (summed from their logged wall times). Total about
19 minutes, one thread, nice 15. Memory not measured (2000-shell arrays). Outputs 2.4 MB; nothing downloaded.
Files: `FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1-A3.md`; `gcr1_lib.py` (copies SLR2a's gate, health and blend code;
COL1's conventions; COL1 not modified); `gcr1_ka.py` -> `.out/.json` (+`_first`, `_second`); `gcr1_run.py` -> `runs/`,
`runs_first/`, `gcr1_run.out`; `gcr1_seeds.py` -> `.out/.json`; `gcr1_grade.py` -> `gcr1_grade.out`,
`gcr1_results.json` (+`_MUTATE`); `gcr1_L1.py` -> `runs_L1/`, `.out/.json`; `run_*.txt` stage timings.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
