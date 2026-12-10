# OSP2 RESULT: stiffness keys on local densities, mu_eff(rho_b) and mu_eff(rho_b, n), by an overlap test

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings never pooled.
Criteria `FROZEN_CRITERIA.md` (commit 82369102a0, committed alone before any script). `out:N` = line N of `osp2.out`.

## The word

**LOCAL-DENSITY KEYS CLOSED (conditional on D and the budget bracket)**, on both footings (out:215-216).
- The forest (where the stiffness must be at least 17.0 per Mpc) and the KiDS host wells (where it must be at most
  1.00 / 0.765 per Mpc) share baryon densities. They also share cold densities. This holds for every host mass
  (1e10, 1e11, 1e12 Msun) and every bracket b in {1, 3, 10}, on both footings (out:66-74, 120-128). So a key that is any
  function of rho_b, or of (rho_b, n), would need two different values at the same argument.
- **The overlap does not need ASSUMPTION D or the bracket.** The forest's mean point alone (x = 1) still overlaps every
  well (T5, out:206-213). Even with D narrowed to [0.3, 3] every cell stays CLOSED (out:175-192).

## T1: the sites (canonical; alt within 0.1 %, out:38-62)

| site | bound (per Mpc) | epoch | rho_b (kg/m^3) | n (kg/m^3) | source |
|---|---|---|---|---|---|
| forest | >= 17.02 | z 2-3 | 1.134e-27 to 2.688e-25 | 6.13e-27 to 1.45e-24 | FLH1 FROZEN:52; census_A.md:25 |
| z 3400 | >= 198.25 | z 3400 | 1.652e-17 (mean) | 8.94e-17 | MK1 RESULT.md:50; KD1 FROZEN:64 |
| BBN | >= 8.89e6 | T 0.1 MeV, z 4.26e8 | 3.24e-2 (mean) | 0.175 | CP02 RESULT.md:7; BBN_STATIC_AUDIT.md:22 |
| lensing web | >= 10 | NOT TRACED | not used | not used | census_A.md:117 (C56) |
| KiDS 1e10 / 1e11 / 1e12, b = 1 | <= 1.00 / 0.765 | z 0.1-0.5; r 1 kpc to 222 / 702 / 1000 kpc | 5.59e-28 to 1.6e-19 / 1.6e-18 / 1.6e-17 | 3.02e-27 to 1.30e-25 / 7.69e-25 / 5.99e-24 | MK1 RESULT.md:55, :69; SLR2a FROZEN:109; FN4c FROZEN:28 |
| SPARC 1e9-1e11, b = 1 | <= 7.08 / 5.62 | z 0; r 1-30 kpc | 4.20e-28 to 1.6e-20 ... 1.6e-18 | 2.27e-27 to 1.06e-24 ... 3.10e-23 | MK1 RESULT.md:54; SLR2a FROZEN:109 |

- Well upper ends are baryon budgets at 1 kpc; bracket b multiplies them. The n upper end is FLH1's hydrostatic excess
  at the ceiling (zero point 2 r_out), plus the mean.
- SPARC exponential-disc mid-plane (beside, frozen R_d): 2.0e-20 to 6.6e-20 kg/m^3 at 1 kpc (out:26-34).
- Every number on neon_push/01_THEORY.md:143 traced: 198 (MK1:50), 8.89e6 (CP02:7), KiDS 1.00 / 0.765 (MK1:55), SPARC
  7.08 / 5.62 (MK1:54). Gap factor 8.890e6 / 1.162e7 (out:35, 63).

## T2 / T3: overlap matrix (canonical / alt identical in word)

| large \ small | KiDS (all M_b, b) | SPARC (all M_b, b) |
|---|---|---|
| forest | T2 CLOSED, T3 CLOSED (18 / 18 cells per footing) | T2 CLOSED, T3 CLOSED |
| z 3400 | T2 NOT CLOSED except 1e12 at b = 3, 10; gaps 0.010-2.010 dex; T3 NOT CLOSED everywhere (n gap 7.17 / 7.40 dex) | NOT CLOSED, gaps 0.010-3.010 dex |
| BBN | NOT CLOSED, gaps 14.30-17.30 dex | NOT CLOSED, gaps 15.30-18.30 dex |

- **Slopes** where open are all positive: mu must rise with rho_b. z 3400 vs KiDS needs d ln mu / d ln rho_b = +1.14 to
  +238 (canonical) and +1.20 to +254 (alt); the steep values sit at the 0.010-dex gaps. BBN vs KiDS needs +0.40 to
  +0.49 (out:84-119, 138-173).
- These open pairs do not rescue a key. The forest/KiDS pair is closed, and any function of the local densities must
  meet both bounds at the shared densities.

## T4: the dark-ages window (out:194-203)

The cosmic mean baryon density equals 1e-24 / 1e-21 / 1e-19 kg/m^3 at z = 12.35 / 132.5 / 618.8 (alt 12.36 / 132.55 /
618.89). Record bounds that apply inside this window:
- SLR2b K4 H6, linear growth at k = 1 h/Mpc: (D/D_ref)^2 = 0.530 / 0.513 against 0.835. It FAILS for a rho_b key whose
  soft densities equal the mean at z 3.1-29.9 (SLR2b RESULT.md:17, :35-37).
- census_B R5, cold on minihalo scales from horizon entry (census_B.md:23).
- MK1 row 2, the CMB-lensing Jeans line 2.512e4, flagged unvalidated (MK1 RESULT.md:3-13, :51).

## T5: sensitivity (out:205-213)

- The smallest forest bracket that still overlaps is x = 1 (the mean only), on both footings.
- The budget can shrink below b = 1e-6 (the grid floor) and the pair still overlaps.
- Margins at x = 1, b = 1:
  - upper end: 7.15 / 8.15 / 9.15 dex for 1e10 / 1e11 / 1e12;
  - lower end: 1.68 dex, set by mean(z 2) against mean(z 0.1);
  - budget taken at r_out instead of 1 kpc: +0.12 / -0.39 / +0.15 dex canonical, +0.24 / -0.26 / +0.15 alt.
- So the pair overlaps somewhere inside every well. For 1e11 at b = 1, the overlap is not at the outermost radius.

## Profile lemma

Both budget(r) = 3 b M_b/(4 pi r^3) and D(r) = Phi(r_ref) - Phi(r) fall as r grows. Hence the union over the graded radii
of the per-radius rectangles [rho_lo, budget(r)] x [n_lo, n_hi(r)] is the r = 1 kpc rectangle. The rectangle test is
therefore exact for the radial profile reading.

## Controls (all pass)

- **K0a.** mu_F = 17.0243 / 17.0235 per Mpc against 17.0 (out:3, 5).
- **K0b.** rho_b0 = 6.2052e-9 / 6.2029e-9 Msun/pc^3 against SLR2b's 6.2085e-9; relative difference 5.3e-4 / 9.0e-4 (out:4, 6).
- **K1.** The planted pair reads NOT CLOSED, gap 6.000000 dex (out:7).
- **MUTATE** (`osp2_MUTATE.out`, exit 1).
  - M-a, the forest at z = 0 (the brief's mutant): 0 cells change. As disclosed before freezing, the z 0 forest still
    lies inside the wells' interval.
  - M-b, the forest at z = 3e4: 36 cells change. Every forest/KiDS and forest/SPARC cell flips to NOT CLOSED, with gaps
    of 0.85-4.85 dex. **It BITES.**
- **SI check** (`osp2_si_check.out`). The four interval edges of canonical forest/KiDS 1e12 b1, and the gap and slope
  of alt z3400/KiDS 1e12 b1, are recomputed with no shared code: relative difference 0.

## Fixed paragraph

This is a statement about stiffness keys that are functions of local densities alone. It rests on the record's forest
and host-well bounds, on ASSUMPTION D and on the budget bracket. It does not cover keys on any of the following, several
of which have their own failed lanes on record:
- gradients or accelerations: AKD1, BREAKS AT A1 (closure_2026_11_10/AKD1_acceleration_keyed_dust/RESULT.md:3);
- tides: TDK1, FAILS COSMOLOGY (closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md:15);
- expansion: TK1, BREAKS AT TURNAROUND (closure_2026_11_10/TK1_expansion_keyed_dust/RESULT.md:3);
- virial state: SS2, FAIL / FAIL (closure_2026_11_09/SS2_virial_gated_conversion/RESULT.md:1);
- history: SLR2b K2-T PARTIAL, K2-N FAILS (closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:14-15); TM2, no candidate
  (rebuild_2026_10_22/TM2_time_lag_memory/README.md:1);
- a clock that is not static.

It derives nothing about rule 6, which stays an input. kappa = 1/2, 5.41 and L* stay FITTED.

## What the record already had, and what is new

Already on record:
- SLR2b graded a baryon-density key K4, mu_K -> F(rho_b): FAILS AT H6 by the background track, because the KiDS soft
  densities equal the cosmic mean at z 3.1-29.9 (RESULT.md:17, :35-37; FROZEN_CRITERIA.md:38, :68).
- SLR2b also graded a delta_b key K3: FAILS AT H7 / H9, KiDS against the forest (RESULT.md:16).
- So the brief's premise that this class was "never graded" holds only for the two-variable key and for the direct
  overlap form.
- The cold term's own density is a closed key (FLH1 RESULT.md M3; census_A C15-C16).
- STIFF1 (deepseek_push, not graded here) places the band with the stiffness rising with rho_b (>= 198 at 1e-21,
  <= 1.00 at 1e-24). This lane asks instead whether the record's large-mu and small-mu sites can be separated by density
  at all.

New here:
- The direct overlap: the forest and the KiDS / SPARC wells share both rho_b and (rho_b, n), with no growth model needed.
- The two-variable key closed.
- The profile lemma.
- Robustness to D (x = 1) and to the bracket (b < 1e-6).
- z 3400 sits 0.010 dex from the b = 1 budget at 1 kpc for 1e12 hosts, and overlaps at b >= 3.
