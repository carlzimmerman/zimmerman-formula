# QSG2 RESULT: QSO1 seed timing under form B: TIMING MET, TIED with LCDM (both footings, all three seed channels)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Criteria FROZEN_CRITERIA.md, sha256 6293def6...a8a4c4, sealed 2026-11-20T02:17:31Z (SEAL.md) before any graded number.
No amendment. All known answers pass (KA1-KA4); MUTATE passes. Untracked; nothing committed. Not blind (see criteria).

## Verdict
- **Canonical and alt, LIGHT (100 Msun), HEAVY-4 (1e4), HEAVY-5 (1e5): TIMING MET; vs LCDM TIED.**
- Why: form B's cosmology is the F1A cold reference, a cold component of 5.41 times the baryons counted once and
  clumping like dust before collapse. Its linear spectrum is LCDM's with a 3.5 % higher sigma_8 (0.8405 / 0.8429 vs
  0.8119). So it inherits LCDM's seed timing. The first halos come 1.3-1.8 in z earlier than in LCDM (|d ln(1+z)|
  0.033-0.037, inside the frozen 0.05). The bare-law fail of EB1 / EB1b (nothing collapses before z ~ 0.5) does not
  carry over: the cold component is real mass, so the external field does not quench it.
- **The design constraint on the second law is coldness.** The clock must stay cold on minihalo scales from horizon
  entry, in the deep radiation era. The record's CMB-lensing line (2.512e4 per Mpc) is not enough in the law-off
  polytrope bracket for any channel. In the law-on TPA1 bracket it is not enough for light seeds. Every channel is met
  at the BBN line (8.9e6).

## Timing at the cold reference (top-hat Sheth-Tormen; z_first at n_LRD 1e-5 / 1e-4; eps 0.1)
| channel | canonical z_first | alt z_first | LCDM z_first | log M(z 7.0451), D = 1 | D = 0.5 | latest seed z (7.3, D 1) |
|---|---|---|---|---|---|---|
| LIGHT, first minihalo (T_vir >= 2e3 K) | 52.15 / 48.61 | 52.33 / 48.77 | 50.46 / 47.02 | 8.14 / 8.10 (LCDM 8.13 / 8.09) | 5.07 / 5.05 | 23.5 |
| HEAVY-4, first atomic halo (>= 1e4 K) | 40.64 / 37.37 | 40.78 / 37.50 | 39.30 / 36.11 | 9.97 / 9.90 | 6.99 / 6.95 | 11.9 |
| HEAVY-5, first atomic halo | same halo | same halo | same halo | 10.97 / 10.90 | 7.99 / 7.95 | 9.75 |

- Full grid, same on both footings and in LCDM. At D = 1 all targets (6.9, 7.3, 7.7) are MET in every channel. At
  D = 0.5, LIGHT is NOT MET for any target, HEAVY-4 is MET only for 6.9, and HEAVY-5 is MET for all three.
- Super-Eddington (reported, not graded): any lambda_Edd >= 2 at D = 1 overshoots by many orders of magnitude.
- Host halo >= 1e10 Msun at z 7.0451 in V: YES. Expected count 2268 / 227 (canonical), 2298 / 230 (alt), 1939 / 194
  (LCDM).
- Threshold halo masses: 2.4-2.6e5 Msun (LIGHT) and 3.8-4.4e6 Msun (atomic) at those z_first.

## Coldness requirement (sharp-k ST on cut spectra; mu_K grid 1e2-1e8 per Mpc, 0.25 dex; same on both footings)
| bracket | LIGHT mu_K,min | HEAVY-4 | HEAVY-5 | ties the reference (z_first within 5 %) at |
|---|---|---|---|---|
| POLY, law off (source x (1 - k^2/k_c^2)) | 1.78e6: BETWEEN CMB AND BBN LINES | 1.78e5: BETWEEN | 1.0e5: BETWEEN | > 1e8 (LIGHT); 5.6e7 (HEAVY) |
| TPA1, law on (source / (1 + k^2/k_c^2)) | 1.0e5: BETWEEN CMB AND BBN LINES | 1.0e4 / 1.78e4: BELOW CMB-LENSING LINE | 5.6e3 / 1.0e4: BELOW | 1.78e7 (LIGHT); 5.6e6 (HEAVY) |
| TPA1-all (reported; the cut also on the cold gravity felt by baryons) | 1.0e5 | 1.0e4 / 1.78e4 | 1.0e4 | as TPA1 |

(Where two values are given, they are for n_LRD 1e-5 / 1e-4; otherwise both ends agree.)
- **At the CMB-lensing line** (grid 3.16e4, n 1e-4): POLY has its first halo in V at z 6.9 (LIGHT) and 6.4 (atomic),
  so there is no QSO1 in any channel. TPA1 reaches z 17.5 for LIGHT (log M 6.66, NOT MET) and z 16.2 for atomic halos
  (MET).
- **At the BBN line** (grid 1e7): POLY z 33.8 / 31.1 and TPA1 z 49.3 / 39.8. All channels are MET.
- The nonlinear line, mu_K = 1 / r_vir,phys of the first halo (reported), is 2.4-2.7e4 for LIGHT and 7-8e3 for atomic
  halos. The linear lines above are at or above it, except TPA1 HEAVY at 5.6e3-1.8e4, which is comparable.
- MK1's 11-12 forward correction says the polarization-on self-gravity factor is mu^2/(mu^2 + k^2), which is the TPA1
  bracket. The 2.512e4 line itself came from the polarization-off polytrope, which is POLY.

## LCDM in the same pipeline
Planck 2018 best fit gives sigma_8 0.8119 (Planck 0.812). Its timing labels equal the cold reference's in every
channel. The largest differences are |d ln(1+z_first)| 0.037 and |d log M| 0.032 dex: TIED. On QSO1's timing, form B
and LCDM are not separated. Where form B needs more is the clock's coldness, which LCDM's CDM satisfies by construction.

## D. Feeding (reported bracket, never a gate)
- **Bondi radius vs r_M = sqrt(G M/a0).** For every seed except 1e5 Msun in 2e3 K gas, r_B < r_M, so the Bondi flow
  sits where g_N > a0 (nu at r_B 1.00-1.35, 1.00-1.02 for 100 Msun). For 1e5 Msun in 2e3 K gas,
  and for a 10^7.3 Msun hole in either gas, r_B lies 2.6-40 times outside r_M (nu at r_B 2.8-41). There the law's
  (form B: the cold component's) extra pull would raise a Bondi-limited rate.
- **Eddington.** Inside r_M the limit is Newtonian to within nu (1.005 at 0.1 r_M, 1.41 at r_M). Gas at 10 r_M is held
  against about 10 L_Edd.
- **Inflow of the law's isothermal arrangement** (sigma^2 = (1/2) sqrt(G M_b a0)) vs an NFW halo of the same mass (c 4):
  the ratio is 2.4 to 0.15 (canonical; alt 2.8 to 0.18). It falls with mass and with z, because the law's sigma does not
  depend on z and an NFW halo's does. Both rates (0.3-900 Msun/yr) exceed the Eddington growth rate of the hole
  (2e-3 Msun/yr at 1e5 Msun, 0.4 at 10^7.3) by about 60 to 4e5 times (a 10^7.3 hole in a >= 1e10 host, a 1e5 hole in a
  >= 1e8 host). So under either arrangement supply does not limit growth:
  the timing gate turns on the Eddington clock alone.

## Known answers and mutation
- KA1: at mu_K = 1e14, max |R^2 - 1| = 3e-7, and every sharp-k z_first equals the reference to 0.01. PASS.
- KA2: ST vs colossus at z 10 agrees to 1.2e-4 in sigma and 1.9e-3 in dn/dlnM. PASS.
- KA3: t_E = 50.054 Myr (target 50.08, rel 5e-4). PASS.
- KA4: the T_vir inversion closes to 7e-16; BL01 eq. 26 matches the direct virial temperature to 5.4e-3. PASS.
  M(1e4 K, z 10) = 2.83e7 Msun.
- Reported: CAMB age at z 7.0451 vs a direct integral, rel 1.9e-5. The ODE reference shape vs CAMB's transfer
  (k 1-300, z 20) differs by 0.91-1.00. Filter caveat: sharp-k puts the reference z_first about 4 higher than top-hat
  (56.4 vs 52.2 LIGHT), so the mu_K scan compares sharp-k only with sharp-k.
- MUTATE (TPA1 mu_K = 1e3 planted in the primary path): all three labels flip to NOT MET on both footings, with no halo
  above threshold in V before z 6. PASS (`qsg2_results_MUTATE.json`, `qsg2_stageBC_MUTATE.out`).

## Limits
- Linear theory plus Sheth-Tormen thresholds only. Not modelled: streaming velocities, Lyman-Werner background,
  feedback, fragmentation, duty-cycle physics.
- MK1's stiff partner (w = w0/(w0 + a^3)) is not in the background. Below about 1e6-1e7 per Mpc, the minihalo-scale
  modes (k ~ 100/Mpc) enter the horizon while that partner would dominate. The LIGHT lines are conditional on this limit.
- POLY caps the sound speed at c and uses WKB with a phase rms when fast-oscillating; baryons are held at zero until
  z 1060; the cut acts in linear theory only.
- n_LRD is the PROVISIONAL bracket; a factor of 10 moves z_first by about 3.5 and no label.
- A first stage-A run crashed after CAMB (horizon-entry root bracket ran past the Lambda era for k = 1e-3); the fix
  was in `a_entry` only, before any graded number. Spurious BLAS matmul warnings in sigma_tophat: checked against
  einsum, rel 4.7e-15.

## Compute (all stage logs)
CAMB speed test before the seal 34 s; stage A first run about 188 s (CAMB 187 s, then the crash); stage A rerun
28.5 s; KA 0.2 s x 2; stages B+C 16.3 s; MUTATE 0.5 s; D 0.2 s; report 0.2 s; sigma check about 2 s.
**Total about 4.5 min.** Peak RAM < 0.1 GB; nice 15; one thread; no downloads.

## Files (this folder)
FROZEN_CRITERIA.md, SEAL.md, qsg2_lib.py, qsg2_stageA.py / .out / .json, qsg2_ka.py / .out / .json,
qsg2_stageBC.py / .out, qsg2_results.json, qsg2_results_MUTATE.json, qsg2_stageBC_MUTATE.out, qsg2_stageD.py / .out /
.json, qsg2_report.py / .out / .json, *.err (wall times), parts/ (CAMB spectra, ratio tables; 6 MB).
