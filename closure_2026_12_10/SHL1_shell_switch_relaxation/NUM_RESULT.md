# SHL1 numbers: shells of the conserved charge through a falling clock-time stiffness
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA.md` sections 1, 3, 4. Code `shl1.py` -> `shl1.out`, `shl1.json`; `shl1.py --mutate` ->
`shl1_num_MUTATE.out`, `.json` (renamed, see departure 1); log `run_shl1.txt`; `TRACE.md`. Cold dark energy; footings
never pooled. 400 shells, 400 exterior cells to 30 Mpc, dt = T_min/50; main run 340 s, mutate 33 s, one thread.
## Words (section 4, literally: a known answer failed)
- WORD: canonical: RC BAND: NOT EVALUABLE. LENS BAND: NOT EVALUABLE. Damping: NOT EVALUABLE.
- WORD: alt: RC BAND: NOT EVALUABLE. LENS BAND: NOT EVALUABLE. Damping: NOT EVALUABLE.
- Reason: KA4 FAILS as frozen. A 5 % outward kick folds the charge long before 5 Gyr (6e10, canonical, mu_f):
  uniform kick (0.05 v_c on every shell): the first shell reaches the held core and meets its neighbour after
  0.021 Gyr; kick tapered to zero at r_min: fold after 0.419 Gyr at 3.06 kpc (phase mixing of shells with r-dependent
  periods). The fold time is resolution-stable (0.40-0.49 Gyr for 200-800 shells, T/50-T/100; scratch, run_shl1.txt).
  Energy up to the fold: 8.9e-5 / 2.7e-4 of the kick KE (line 1e-3); the H1 identity part passes (1.5e-4, line 0.02).
- Everything below is computed and printed as information; no gate word is drawn from it.
## Known answers
| KA | result | line | verdict |
|---|---|---|---|
| KA1 static stays static (6e10 can., mu_i, 5 Gyr) | max abs(r/r0 - 1) 2.9e-9 | 1e-5 | PASS |
| KA2 stiff period (point 6e10, mu 1e-4, +1 %) | 9.96 / 30.2 / 100.8 kpc: +5.4e-4 / +2.8e-4 / +2.3e-4 | 1e-2 | PASS |
| KA3 stiff rest radius | max rel 4.3e-8; TFD1's C_0 formula vs labels 4.3e-8 | 1e-6 | PASS |
| KA4 energy | kick runs fold at 0.021 / 0.419 Gyr of 5; H1 identity 1.5e-4 | 1e-3, 2 % | FAIL |
| KA5 slow switch 200 Gyr (6e10 can.) | max abs D at r <= 30 kpc 0.0000 (all eight within 2e-4) | 0.01 | PASS |
| KA6 convergence (2x shells, dt/2) | H1 0.00026 dex (all reported D); H2, H3 D(t2) 0.00003, fold time shift < 1e-4 Gyr | 0.005 | PASS |
| Static family (12 states x 2) | max abs(a/g) <= 9.2e-11; solve_ivp q(<r) <= 1.8e-5; core cold / M_b(<1 kpc) <= 2.6e-3 | 1e-8, 1e-4, 1 % | PASS |
- MUTATE: (a) m held at mu_i: max abs(D(t0) - D(t2)) <= 6.2e-13 for all six; (b) period without (1 + g/a0) at 9.96 kpc:
  0.269 vs measured 0.170 Gyr (-37 %), fails KA2; (c) linear phantom force: the start state folds at once (KA1 fails).
  All behave as frozen (exit 0).
## Static states: edge of the charge (start at 17.02 -> g_f at mu_f), kpc; log10 g_f / g_law(baryons) at 5..300 kpc
| footing, M_b | edge | log g_f/g_law at 5, 10, 20, 30, 50, 100, 200, 300 |
|---|---|---|
| can. 1e9 | 29.9 -> 69.9 | +.000 +.000 +.001 +.004 +.013 -.130 -.432 -.608 |
| can. 6e10 | 87.4 -> 318.8 | +.000 +.000 +.000 +.001 +.005 +.026 +.119 +.232 |
| can. 2e11 | 113.7 -> 455.8 | +.000 +.000 +.000 +.001 +.003 +.019 +.097 +.205 |
| alt 1e9 | 28.3 -> 65.4 | +.000 +.000 +.001 +.002 +.008 -.171 -.473 -.649 |
| alt 6e10 | 83.5 -> 331.6 | +.000 +.000 +.000 +.001 +.003 +.016 +.079 +.167 |
| alt 2e11 | 109.4 -> 481.7 | +.000 +.000 +.000 +.001 +.002 +.012 +.063 +.143 |
Beside (20 M_b) edges: can. 19.1->25.8, 65.0->174.9, 88.0->280.4; alt 17.9->23.6, 61.9->167.3, 84.1->277.9 kpc.
## D = log10 g/g_f at 5, 10, 20, 30 | 50, 100, 200, 300 kpc (q_tot 59.5 M_b)
D(t_2) (same for every history): can. 1e9 +.014 +.069 +.245 +.393 | +.160 0 0 0; 6e10 +.009 +.039 +.156 +.303 |
+.551 +.724 +.333 +.046; 2e11 +.011 +.041 +.155 +.300 | +.560 +.893 +.613 +.331. alt 1e9 +.015 +.072 +.251 +.354 |
+.124 0 0 0; 6e10 +.010 +.040 +.159 +.308 | +.556 +.695 +.333 +.071; 2e11 +.011 +.042 +.157 +.303 | +.561 +.890 +.608 +.353.
| run | first fold (Gyr; after switch start; radius) | D(t_0) | max abs D, last 2 Gyr |
|---|---|---|---|
| can. 1e9 H1 | 8.003; 4.70; 14.7 kpc | - | - |
| can. 1e9 H2 / H3 | 10.536 / 5.135; 1.83; 7.9 kpc | - | - |
| can. 6e10 H1 | none | .000 -.000 .001 -.001 / .001 .031 -.152 -.295 | .000 .001 .002 .001 / .005 .031 .161 .295 |
| can. 6e10 H2 / H3 | 8.911 / 3.510; 0.210; 8.1 kpc | - | - |
| can. 2e11 H1 | none | -.000 .000 .000 -.000 / -.001 -.006 -.023 -.157 | .000 .000 .001 .000 / .001 .009 .079 .182 |
| can. 2e11 H2 / H3 | 8.757 / 3.356; 0.056; 349 kpc | - | - |
| alt 1e9 H1 | 7.595; 4.29; 13.7 kpc | - | - |
| alt 1e9 H2 / H3 | 10.503 / 5.102; 1.80; 7.8 kpc | - | - |
| alt 6e10 H1 | none | -.000 .001 -.001 -.002 / .003 .037 -.163 -.307 | .000 .001 .002 .002 / .004 .037 .169 .307 |
| alt 6e10 H2 / H3 | 8.926 / 3.525; 0.225; 8.3 kpc | - | - |
| alt 2e11 H1 | none | .000 .000 -.000 -.001 / .001 -.003 -.036 -.163 | .000 .000 .001 .001 / .002 .008 .076 .172 |
| alt 2e11 H2 / H3 | 8.719 / 3.318; 0.018; 180 kpc | - | - |
Gate rows as information (not words): G-RC passes for H1 at 6e10 and 2e11 (both footings, max abs D <= 0.0021) and is
FOLD for 1e9 H1 and for every H2 / H3; G-LENS is LAGS for H1 at 6e10 / 2e11 (0.295 / 0.182 can., 0.307 / 0.172 alt;
no sign change at the failing radii) and FOLD elsewhere. Damping (H3, 6e10, 10 kpc): the run folds at 0.21 Gyr, before
the A_early window opens. D just before each fold and its largest size before the fold are in `shl1.out`.
## Beside: q_tot 20 M_b, H1
can. 1e9 fold 8.417 Gyr at 15.2 kpc; 6e10 fold 12.543 at 81.6 kpc; 2e11 no fold, D(t0) -.000 -.000 -.000 -.001 /
.001 -.001 -.004 -.093, max last 2 Gyr .000 .000 .001 .001 / .002 .001 .045 .107. alt 1e9 fold 8.091 at 14.5; 6e10
fold 12.063 at 76.7; 2e11 no fold, D(t0) ... -.017 -.120, max last 2 Gyr .049 .128 at 200 / 300 kpc.
Not a gate (largest abs D over the last 2 Gyr at radii with T(r) shorter than the time since the history ended): H1
6e10 0.005 / 0.004 (5-50 kpc), 2e11 0.009 / 0.008 (5-100 kpc) can. / alt; beside 2e11 0.002 / 0.005; folded runs none.
## Period table (T4c, Hernquist, g = law of g_N; Gyr at 5, 10, 20, 30, 50, 100, 200, 300 kpc)
| | periods | T = t0-ts (5.37 Gyr) at | T = t0-t2 (10.77 Gyr) at |
|---|---|---|---|
| can. 1e9 | 0.80 2.18 6.04 11.0 23.6 66.5 188 345 | 18.5 kpc | 29.5 kpc |
| can. 6e10 | 0.087 0.246 0.717 1.34 2.93 8.41 24.0 44.2 | 74.4 | 117.7 |
| can. 2e11 | 0.048 0.129 0.373 0.703 1.56 4.53 13.0 24.1 | 111.8 | 176.5 |
| alt 1e9 / 6e10 / 2e11 | 0.81 ... 345 / 0.092 ... 44.2 / 0.051 ... 24.1 | 18.4 / 74.1 / 111.3 | 29.5 / 117.4 / 176.0 |
The lead's scratch values (0.17 Gyr at 10 kpc for 6e10) match a point mass (KA2: 0.170 Gyr), not the Hernquist baryons.
## Energy ledger
H1 (all 12 runs incl. beside, up to the end or the fold): H rises from -5.0e53 to -5.3e52 J (can. 6e10; 2e11 -4.8e54 to
-5.3e53) as the falling stiffness pumps +4.47e53 / +4.26e54 J; dH/dt = -(m_t/2K) int S^2 dV closes to 1.0e-4 to
2.0e-4 of the pumped energy in every H1 run. Steps (H2 at z 0.5, H3 at t_2, same positions): H jumps from -5.00e53 to
+2.63e53 J (can. 6e10), -2.20e50 to -2.08e49 (1e9), -4.79e54 to +1.26e56 (2e11); drift afterwards (to the fold)
1.2e-4 to 1.4e-4 of the jump for 1e9 and 6e10, 9.3e-3 (can.) / 1.2e-2 (alt H2) for 2e11. Kinetic energy at the fold:
2.9e53 J (6e10 can.), 1.25e56 J (2e11 can.).
## CTS1 growth gates (cited, `TRACE.md` section 3; nothing recomputed)
H1: CTS1's floor rows match on z <= 2 only: `W_canonical_hi|dust>z3` / `W_alt_hi|dust>z3` arm S PASS all three gates
(T^2 0.921 / 0.899); the literal floor fails all three. H2: not graded by CTS1. H3: not graded by CTS1 exactly;
nearest step rows z_s 2.0 (dust above z 2) dchi2 0.030 / 0.037, PASS G-H5c and G-H5a.
## Departures (all listed, small ones included)
1. Output name: `shl1_MUTATE.out` collides on this case-insensitive file system with the Lean agent's `shl1_mutate.out`;
   my mutate runs overwrote that Lean file (not recoverable; must be regenerated with build_shl1.sh). Mine are now
   `shl1_num_MUTATE.out` / `.json`.
2. Held core as a wall: the criteria do not say what happens when the first shell reaches r_min; no charge crosses
   it (elastic reflection, counted). Zero reflections in every graded run; 2 in the uniform KA4 kick.
3. KA4 kick profile not frozen: read as 0.05 v_c(r) on every shell; a taper (1 - r_min/r) reported beside. Both fold.
4. Field residual: brief's 1e-12 q_tot is at the rounding floor near 30 Mpc; 123 solves stopped between 1e-12 and
   1.7e-11 of q_tot (accepted up to 1e-10, counted in `shl1.out`).
5. Crossing-time limiter: a step is split into equal substeps when neighbours could close a tenth of their gap
   (largest split per run printed; 1 for every unfolded run, up to 1313 near folds). Needed for the 2e11 steps.
6. Energy: each cell's charge carries the mean v^2 of its two edges (core edge at rest); gravity with q linear in r
   between shells, core q0 spread like the baryons, constant baryon self-energy dropped. 7. KA6 on folded runs compares
   D(t_2) and the fold time. 8. RINGS / LAGS read at the failing radii of a band; a fold is FOLD regardless of D.
   9. Static check shoots rho(r_min) so q = q_tot at the solver's edge. 10. T4c uses Hernquist g_N and g = law(g_N).
## Flags (not explained away)
- 2e11 start states hold charge beyond the phantom's capacity once the cold mass is released: G q/(a0 r^2) up to 1.44
  (can.) / 1.28 (alt) near 90 kpc. After a step the outward acceleration is 278 / 433 g, H jumps by a factor ~26 and
  the edge shells fold within 0.06 / 0.02 Gyr. The step histories are explosive for this mass.
- The smooth model has no pressure in the stiff regime: any displacement larger than the shell spacing ratio folds by
  phase mixing (KA4). This is why KA4 cannot be met over 5 Gyr, and why every step history folds.
- 1e9 folds even on the slow floor (4.3-4.7 Gyr after z 2, 14 kpc), where T(r) exceeds the switch time.
- Lens band on H1 (6e10, 2e11): charge lags at 200-300 kpc with D -0.15 to -0.31 at t_0 (g below g_f).
Limits as section 5 of the criteria (isolated galaxy, static baryons, frozen start, nothing past the first fold, no
clusters); no LAYOUT word is drawn; rule 6 stays an input.
