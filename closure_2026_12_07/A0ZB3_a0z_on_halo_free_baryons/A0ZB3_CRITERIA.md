# A0ZB3: A0ZB1's a0(z) branches re-graded on halo-free baryons, on slope AND level (criteria, frozen before any number)

2026-12-07. Opened under the owner's "we need to open all lanes to see if we can get closure" (the LCDM-assumption audit of
today: the a0(z) front's "flat a0 EXCLUDED" rests on MUSE-DARK III bins whose a_bar comes from a disc + DC14 LCDM-halo
decomposition with a FITTED stellar mass, `real_research/A0Z_MUSE_DARK_III_CONFRONTATION.md:185`). Adopts nothing. kappa = 1/2
FITTED. The standing law (STANDING.md line 80): g^2 / (a0 + g) = g_N, i.e. nu_std(y) = 1/2 + sqrt(1/4 + 1/y), y = g_bar / a0.

## What was known when this was written (disclosed; nothing of A0ZB3 computed)
- A0ZB1 (closure_2026_12_06, origin 3bd929a5aa): on Alcock's four digitised bins, c68: flat F (both footings) T1 EXCLUDED, T2
  28.8 / 3 EXCLUDED; D rho_DE(z) T1 and T2 EXCLUDED; C rho_crit(z) = alt x E(z): T1 71.0 / 4 EXCLUDED, T2 5.49 / 3 CONSISTENT.
- A0ZB2: LCDM-native proxy P (zcommon.lcdm_native, M 1e12) shape on the same bins, c68: 4.04 / 3 CONSISTENT.
- CFG198 (route ii = SED M* x (1 + mu_mol) + HI, thin exponential disc, CFG198's g_obs = D_i g_bar,i, kernel nu_mono): b_i
  +0.789 [+0.514, +1.071], b_ii -0.041 [-0.467, +0.360]; flat, E(z), III's law all inside. Its "level 0.25-0.65 dex ABOVE both
  footings" was WITHDRAWN by CFG199 as an artefact of CFG198's g_obs scale (3-7 x the model's own v^2 / R_e).
- CFG199 (model's own velocity at R_e; reading b = v / sin i, no pressure, a LOWER bound): b_i +0.63, b_ii -0.22 [-0.77,
  +0.30] (III's law just excluded); route (i) lowest-third level -10.14.
- CFG236 / CFG262: reading bD (b plus the asymmetric-drift term D1) best supported; CFG262 route (ii) s* (implied a0 /
  canonical) 0.46 / 1.02 / 0.36 at z 0.52 / 0.88 / 1.20 (kernel RAR, its s* estimator).
So the task brief's "level 0.25-0.65 dex ABOVE both footings" is the withdrawn CFG198 number; it is carried here only as a
known-answer row (R-b), not as the level.

## Data and sample
`data_assembly/musedark_catalogues/musedark_numeric.csv` and the 126 external `true_Vrot.dat` files (hashes per the data chat's
manifest, re-checked in K0). Sample S = CFG198's chain (finite z, logMstar_phot, DC14_logMdisk, fDM_at_Re, Re_kpc,
gas_density; has_bulge 0; 0 < fDM_at_Re < 1), expected 109. Code: CFG236_common (imported read-only; its routes(), load_dat(),
gperp_reading(), invert(), a0_from() unchanged).

## Primary construction (frozen)
- g_obs = g_c from reading bD: v_c^2 = (v_f(R_e) / sin i)^2 + 0.92 x 1.678 x sigma_f(R_e)^2, g_obs = v_c^2 / R_e (CFG236 D1).
- Baryons, route (ii), "R199" geometry (CFG236 mode R199): g_bar,ii = (1 - fDM) g_obs x [g_thin(M_ii) + g_HI] / [g_thin(M_fit)
  + g_HI], M_ii = M*_SED (1 + mu_mol). (1 - fDM) g_obs is the model's own baryonic acceleration, linear in M_fit, so the
  ratio replaces the fitted mass by the SED + H2 mass in the model's own geometry: the DC14-fitted M* cancels. Stated
  caveat: the geometry factor is read through fDM, an output of the same DC14 fit; the thin-disc geometry (R-c) is the
  row with no fDM at all.
- Kernel: nu_std (the standing law). D = g_obs / g_bar,ii; implied a0 = g_bar,ii / y*(D) for D > 1.05 (CFG198 floor).

## Branches (as A0ZB1, with the task's two additions); footings canonical 9.3603e-11, alt 1.1312e-10, never pooled
- F flat: a0 = footing.
- D rho_DE(z): footing x sqrt(rho_DE(z) / rho_DE(0)), CPL w0 -0.752, wa -0.86 (A0ZB1's function).
- E a0 proportional to E(z): footing x E(z), Omega_m 0.3153 (A0ZB1). The alt row IS A0ZB1's C.
- III III's law: (1.0 + 1.59 z) x 1e-10 (CFG190 / CFG198); no footing, one row.
- P LCDM proxy (A0ZB2's rival, like for like on the same baryons): footing x lcdm_native(z) (M 1e12, dlogc 0; = 1 at z = 0).
  LCDM has no a0: P's level is the proxy anchored to the same z = 0 footing; labelled ANCHORED, not an LCDM prediction of
  the level.

## Tests and words (95 %, face value, statistical only; c68 / c95 does not arise: per-galaxy bootstrap)
- SLOPE (S): b_ii = Theil-Sen slope of log10 implied a0 on z over galaxies with D > 1.05; 95 % CI from 10,000 bootstrap
  resamples over S (seed 3, keep defined rows; CFG198's method). Branch reference slope = OLS of log10 a0_branch(z) on z
  over the same galaxies. Word: EXCLUDED if the reference slope lies outside the CI, else NOT EXCLUDED. The slope is the
  same for both footings except where the footing enters the branch shape (it does not for F, D, E, P): printed per footing.
- LEVEL (L): per galaxy r = log10 g_obs - log10 [g_bar,ii nu_std(g_bar,ii / a0_branch(z))], defined for EVERY galaxy in S
  (no censoring); statistic = median r; 95 % CI from 10,000 bootstrap resamples (seed 4). Word: EXCLUDED if the CI excludes
  0, else NOT EXCLUDED; direction printed (data ABOVE / BELOW the branch). Information beside it: s_L = the factor on the
  branch's a0 that zeroes the median r (in log10), and the median r per z-third.
- HOLDS / FLIPS against A0ZB1 (c68): slope word vs A0ZB1 T2, level word vs A0ZB1 T1 (EXCLUDED AT FACE VALUE = EXCLUDED;
  CONSISTENT / DISFAVOURED = NOT EXCLUDED). A0ZB1 words: F (both) S EXCLUDED, L EXCLUDED; D (both) S EXCLUDED, L EXCLUDED;
  E-alt (= C) S NOT EXCLUDED, L EXCLUDED; E-canonical S NOT EXCLUDED (shape is footing-free), L: no A0ZB1 row (NEW).
  III: no A0ZB1 row (NEW). P: slope vs A0ZB2 c68 (NOT EXCLUDED); level NEW. A level that HOLDS EXCLUDED but with the
  direction reversed (A0ZB1: data ABOVE every branch) is printed as "HOLDS (direction REVERSED)".

## Robustness rows (each re-reads every S and L word; a word is ROBUST only if it is the same in the primary and every row,
otherwise "row-dependent" with the rows named)
- R-a g_obs reading b (no pressure term: a lower bound).
- R-b g_obs = CFG198's D_i g_bar,i scale with CFG198's thin-disc baryons (mode R198; the withdrawn level scale), kernel nu_std.
- R-c thin-disc geometry with the primary bD g_obs: g_bar,ii = g_thin(M_ii) + g_HI (no fDM anywhere).
- R-d Sigma_HI = 0; R-e Sigma_HI = 15 (the prior bounds).
- R-f mu_mol x 0.5; R-g mu_mol x 2 (H2 rows).
- R-h kernel nu_mono; R-i kernel nu_RAR (kernel rows; nu_RAR is NOT the law, it is the README's exponential, a row only).
- R-j route (iii), SED stars without H2.
- R-k slope word from the censoring-free residual slope: Theil-Sen slope of r on z, bootstrap CI (seed 5); EXCLUDED if the
  CI excludes 0 (primary construction).

## Known-answer controls (run first in the script; any failure prints CONTROLS FAILED and no word is read)
- K0 every true_Vrot.dat hash matches the manifest; |S| = 109.
- K1 CFG198 route (i) and route (ii) Theil-Sen slopes reproduced (mode R198, kernel nu_mono, CFG198 floor): +0.789 and
  -0.041 to 0.0015 (CFG236 vectorised inversion, not CFG198's brentq).
- K2 CFG199 reading b, route (ii) R199 and route (i), kernel nu_mono: b_ii -0.20 to -0.22 and b_i +0.63 to +0.65 (to 0.01
  of the CFG199 json values); route (i) lowest-third median level -10.14 to 0.01.
- K3 A0ZB1's T1 / T2 recomputed from its four bins with copied formulas: F_can T1 680.11, T2 28.83 (to 0.01).
- K4 nu_std satisfies g^2 / (a0 + g) = g_N for g = nu_std(y) g_N (rel 1e-12, y in 1e-4 to 1e4); invert(nu_std(y)) = y (1e-9).
- K5 planted level: g_obs := g_bar,ii nu_std(g_bar,ii / a0_can) (primary baryons): F-canonical median r = 0 (1e-9) and L NOT
  EXCLUDED; F-alt L EXCLUDED (BELOW). Planted shape: implied a0 slope = 0 (1e-6).
- K6 planted-rise power check (in-process): g_obs x 10^(0.8 (z - median z)) at fixed baryon RATIO (R199: D unchanged), so
  log a0 gains exactly +0.8 (z - zmed): b_ii must rise by 0.800 +- 0.001 and F must read S EXCLUDED. If F stays NOT EXCLUDED,
  print LOW POWER beside every slope word.
- MUTATE twin (`MUTATE=1`, separate outputs `*_MUTATE*`): the same planted 0.8 dex / z rise applied to the real g_obs in
  every row before grading. It must print F slope EXCLUDED in the primary; it is a failing world by design, its words are
  not read.

## By-hand expectations (from the disclosed record; written before any A0ZB3 number)
- HE1 slope: b_ii near -0.2, CI about -0.75 to +0.3: F, D, P NOT EXCLUDED (F and D FLIP from A0ZB1); E (+0.26) NOT
  EXCLUDED, borderline; III (+0.30) borderline either way.
- HE2 level: implied a0 BELOW canonical by 0.1 to 0.4 dex on route (ii) (CFG262 s* 0.36-1.02); in g, r of order -0.05 to
  -0.15 for F-canonical. F-alt, E, III and P read L EXCLUDED, BELOW; F-canonical either way. Every level word that is
  EXCLUDED HOLDS with the direction REVERSED (A0ZB1's data sat ABOVE every branch).
- HE3 the level words are NOT robust: R-a (no pressure) lowers g_obs by 0.15-0.4 dex and R-b raises it by 0.5-0.75 dex.
- HE4 K6 passes with power (planted 0.8 against a CI half-width of about 0.5).

## Output
`a0zb3.py` -> `a0zb3.out`, `a0zb3.json`; `MUTATE=1` -> `a0zb3_MUTATE.out`, `a0zb3_MUTATE.json`. Lean: `A0ZB3.lean` (decide, the
primary words from the printed integers) must exit 0; `A0ZB3_MUTATE.lean` (one claim contradicting a printed word) must exit 1.
Run under `nice -n 15`, `OMP_NUM_THREADS=1`. Any departure after a number is seen goes in a separate DEPARTURE file, committed
alone, with the old result printed beside.
