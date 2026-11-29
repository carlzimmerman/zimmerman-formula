# QSG3R RESULT: does the clock's central fold seed a black hole? (2026-11-19)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.

Criteria `FROZEN_CRITERIA.md` (sha256 d9963fbb..., sealed 03:08:41 UTC, `SEAL.md`); one amendment, `AMENDMENT_A1.md`
(the TTT patch definition, before any KA2 number). Built only from COL1, FB1, MK1, a0kit and F1A's B2 cold fits.

## Verdict
**H-FOLD EXCLUDED / H-FOLD EXCLUDED (canonical / alt). NOT ADOPTED.** All six known answers pass; all three MUTATE arms
bite as required.
- **Action (A)'s own terms (reading P): K4 bites first.** I gave the fold the most favourable geometry (every core shell
  at r = 0 at once) and a generous energy budget. Even so, at no mu_K bracket, footing or mass does a fold put the
  hole's own mass inside 1e3 R_s. The best case (mu_K 8.9e6 per Mpc, log M_b 10.9) reaches 1.0e-3 of what is needed.
  At log M_b 10.45 that is 1.0 Msun inside 1e3 R_s(1e4), against 1e4. Nearest miss, a reported bracket (eps 3 kpc,
  z_i 20): 0.25 at 1e3 R_s, and 8e-6 at R_s itself.
- **Caps switched off (reading I, idealized): K4 bites first.** Even pressureless test particles do not reach a point.
  S0's own Plummer core spreads the arrival times; BBKS shapes give three frequencies; tidal spin gives a disc. The best
  of these puts 7.5e-4 Msun inside 1e3 R_s(1e4) (ratio <= 7.9e-8).
- **Exact sphere, zero spin, caps off (I0, measure zero, sets no label): K1 bites first.** The whole core charge,
  1.87e5 Msun, becomes a hole. That is 125 times the M33 limit (1500 Msun), and the same hole would sit in every S0 host.

## Deciding masses (reading P, S0 = eps 1 kpc, z_i 10, log M_b 10.45, eps (1000 km/s)^2, canonical; Msun)
| mu_K per Mpc | inside 1 pc | 0.01 pc | R_s(1e4) | 1e3 R_s(1e4) | 1e3 R_s(10^6.9) | 1e3 R_s(10^7.7) |
|---|---|---|---|---|---|---|
| 0.1 | 680 | 0.076 | 2.7e-13 | 9.2e-9 | 5.8e-4 | 0.019 |
| 1 | 762 | 0.16 | 2.7e-12 | 8.6e-8 | 2.3e-3 | 0.046 |
| 198 | 1.9e4 | 18 | 5.4e-10 | 1.7e-5 | 0.38 | 6.0 |
| 2.512e4 | 1.87e5 (all) | 2.3e3 | 6.8e-8 | 2.2e-3 | 48 | 763 |
| 8.9e6 | 1.87e5 (all) | 1.87e5 (all) | 3.2e-5 | 1.0 | 2.3e4 | 1.87e5 (all) |

Alt agrees to two digits except in the flux-cap term, which is 1.21 times larger. The flux cap alone holds
a0 r^2/G = 671 / 815 Msun inside 1 pc and 0.067 / 0.081 inside 0.01 pc. For 1e4 Msun inside 1e3 R_s(1e4), mu_K would
have to be at least 2.6e9 to 3.4e10 per Mpc. That is 300 to 3800 times the BBN line, and 4e8 to 3e10 times the galaxy
lines (MK1: SPARC <= 7.08, KiDS <= 1.00).

## Derivation 1: what holds charge at the fold (`s1_fold_bound.py`)
- **Law sector.** |K P| < a0, so Gauss limits the polarization charge inside a sphere to a0 r^2/G: 671 Msun at 1 pc,
  7e-10 Msun at R_s(1e7). This extends COL1's observation: the flux-cap wall cannot hold a hole's charge either.
- **Dust term.** The excess charge must sit in n_d = mu_K^2 h/K, with energy density K n_d^2/(2 mu_K^2) (n = 1).
- **The bound.** Cauchy-Schwarz gives U >= 3 G M_d^2/(2 mu_K^2 r^3). Energy gives U <= 2 M_all eps + 1.5 G M_all^2 mu_K
  (a Hardy-Littlewood-Sobolev allowance for self-gravity). So M_d(<r) grows at best like r^1.5; a hole needs M ~ r.
- **Small mu_K makes the dust stiffer.** Only very large mu_K softens it, and the record's galaxy rows forbid that.
  Every hydrostatic n = 1 body has radius pi/mu_K; for 10^7.7 Msun its compactness is 6.8e-6 even at 8.9e6 per Mpc.

## Derivation 2: geometry with the caps off (`s2_shape_spin.py`)
- **I-a (S0's Plummer core).** Arrival t_f + c r0^2 (c = 0.023 at log M_b 10.45), so M(<R) ~ 4 pi n R/(c v'): 785 Msun
  inside 1 pc, 7.5e-4 inside 1e3 R_s(1e4).
- **I-b (BBKS ellipsoid, nu 3).** My conditional-Gaussian sampler (gamma 0.572; roundest 1 %: e = 0.056) gives sheets:
  5e-11 Msun inside 1e3 R_s(1e4).
- **I-c (TTT spin).** My 128^3 Monte Carlo (12 realizations, 156 patches) gives median lambda 0.022, 1st percentile
  0.0038: 9e-12 Msun. A clock-shear bracket Omega/omega0 = 1e-6 still gives only 2.7e-3.
- **What 1e4 Msun inside 1e3 R_s(1e4) would take:** Omega/omega0 <= 5e-10, axes equal to 4e-9, and the anharmonic
  spread 1.5e7 times smaller.

## Derivation 3: if a hole forms anyway (`s3_growth_kills.py`; reported)
- **Growth.** t_Edd = 0.4505 Gyr, so the e-fold is 50.05 Myr at eps_r 0.1. Seeds needed for 10^6.9 / 10^7.3 / 10^7.7
  by z 7.04: from z 10, 2.8e4 / 7.0e4 / 1.8e5 (duty 1) or 4.7e5 / 1.2e6 / 3.0e6 (duty 0.5); from z 20 at duty 1,
  80 / 200 / 505.
- **S0's I0 seed** (1.87e5 at t_f) grows to 1.03e7 (duty 1) or 1.4e6 (duty 0.5).
- **Population stand-in** (seed = x^3 (Om_d/Om_m)/(18 pi^2) M_h, about 4.7e-6 M_h at x 0.1; Press-Schechter): the
  QSO1 abundance can be met at duty 1. But at every x an M33 analog's seed is 3.8e4 to 2.4e6, so K1 bites.
- **I0 kills.** K1 bites (M33; NGC 205 at 3.8e4). K2 passes at duty 1 (2.8e-4 cMpc^-3) and bites at 0.5. K3 passes for
  seeds alone (53 Msun/Mpc^3). With exact radial infall it bites by 460 times (2.8e8): 0.83 M_b of clock charge
  reaches r = 0 by z 0.

## Known answers (all PASS)
| | line | result |
|---|---|---|
| KA1 S0 focus time vs COL1 (8 rows) | <= 1 % | 0.0824 vs 0.0823 etc.; worst 1.6e-3 |
| KA2 TTT median lambda | [0.02, 0.10] | 0.022 (16-84 %: 0.011-0.054) |
| KA3 n = 1 dust collapse vs the bound (3 runs) | <= 1; >= 0.05 at bounce | max 0.50 (N 400 / 800 agree), 0.44 |
| KA4 BBKS median e, analytic vs grid | 30 % | 0.163 vs 0.156 |
| KA5 Eddington integrator / KA6 Lane-Emden pi/mu | 1e-6 / 1e-4 | 1.2e-12 / 1e-9 |

**MUTATE** (`*_MUTATE.*`, `grade_MUTATE.out`), all bite: MUT-P (dust energy 0, a0 x 1e30) flips K4 in P to PASS and
moves P's first kill to K1; MUT-I (sphere, no spin, homogeneous core) flips K4 in I; MUT-L (both, kill lines removed)
flips the label to CONSISTENT (a grader check, disclosed as such).

## Disclosures and limits
- **Before the seal** I made mental order-of-magnitude estimates; A1 is the only amendment. Two runs crashed before
  printing numbers (a stage-1 surface event, a stage-2 bookkeeping key).
- **KA2 sits just above its lower line.** The 32 Mpc box drops long-wavelength shear and biases lambda low (A1). The
  graded readings use the generous 1st percentile anyway.
- **FROM MEMORY:** the BBKS transfer and Sugiyama shape; 1.0624, (3 pi/4)^2, 18 pi^2, delta_c 1.686; M33's baryon mass
  of about 1e10 Msun; sigma8 near 0.81 (my check from A_s gives 0.883, so the abundances are generous).
- **PROVISIONAL (web abstracts):** M33 < 1500 (astro-ph/0107135, AJ); NGC 205 < 3.8e4 at 3 sigma (astro-ph/0502493,
  ApJ 628, 137); rho_BH 4.6 (+1.9, -1.4) e5 (h/0.7)^2 (astro-ph/0311619, MNRAS 351, 169); NGC 205 6.8 (+95.6, -6.7) e3
  (arXiv 1901.05496, ApJ 872, 104; from a search summary only).
- **Not settled:** GR beyond Newtonian order (self-consistent here, since h <= eps keeps h/c^2 <= 1e-5); hierarchical
  assembly; baryon dissipation (the action has no dissipative term, and dissipation only lowers U); a non-quadratic K(Q)
  (MK1's requirement); a post-caustic completion with a new soft scale (P would need mu_K >= 2.6e9 per Mpc equivalent).

**Compute.** Final logs 168 s (s1 17.8, s1 MUTATE 17.9, KA3 1.2, s2 101.0, s2 MUTATE 18.4, s3 11.4, grade 0.2);
crashed runs 0.3, 0.6, 100.4 s; debug probes about 20 s. **Total about 4.8 min**, one thread, peak RSS 0.84 GB, nothing
downloaded. **Files:** `qsg3r_lib.py`, `s1_fold_bound.py`, `s1b_dust_ka3.py`, `s2_shape_spin.py`, `s3_growth_kills.py`,
`grade.py`, their `.out` / `.json` (and `_MUTATE`), run logs `run_*.txt`.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
