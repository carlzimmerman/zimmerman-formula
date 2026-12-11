# MMR1 RESULT: form B's mass shortfall is NOT one function of one variable. NO SINGLE CURVE on both footings, not fragile

Criteria `FROZEN_CRITERIA.md` (commit 222076ffe0, alone, before any script or number). Carl's decision (2026-12-11).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No
network; only record inputs on disk; no raw data committed. Departures D1-D6 in `DEPARTURES.md`.

R = M_obs / M_B, where M_B is form B's law on the baryons alone (no cold charge, no cap, no external field), read at each
data set's own measurement radius with that set's own estimator.

## Words

| footing | primary (SLACS Chabrier, f* 0.034, h0672) | B1 Salpeter | B2 f* 0.0615 | B3 X-COP measured stars | final |
|---|---|---|---|---|---|
| canonical | NO SINGLE CURVE | NO SINGLE CURVE | NO SINGLE CURVE | NO SINGLE CURVE | **NO SINGLE CURVE** |
| alt | NO SINGLE CURVE | NO SINGLE CURVE | NO SINGLE CURVE | NO SINGLE CURVE | **NO SINGLE CURVE** |

## R per set (medians, 16-84 percentiles; canonical / alt)

| set | n | at | R canonical | R alt |
|---|---|---|---|---|
| SPARC (control) | 153 | outermost point | 0.98 (0.75-1.34) | 0.90 (0.69-1.23) |
| KiDS-ISO (B21, G100-G300) | 12 | 0.1-0.35 Mpc | 1.05 (0.96-1.31) | 0.96 (0.87-1.19) |
| SLACS, Chabrier | 70 | R_E | 1.86 (1.53-2.18) | 1.79 (1.49-2.09) |
| SLACS, Salpeter (B1) | 70 | R_E | 1.17 | 1.13 |
| KiDS-G11a (B21, G1M, G3M) | 8 | 0.76, 1.9 Mpc | 1.06 (0.73-1.15) | 0.96 (0.67-1.05) |
| G13a OUTER M1 / M2 / M3 | 3 stacks | ~2 Mpc | 0.60 / 0.91 / 1.56 (+-0.36 / 0.16 / 0.12) | 0.55 / 0.83 / 1.43 |
| X-COP | 12 | R500 | 1.64 (1.52-1.76) | 1.52 (1.40-1.63) |

Beside (no word): the G13a INNER band (G-IN-Mall) gives R 2.47 +- 1.14 / 2.26 and MID T1-T3 1.16 / 1.75 / 2.27
(canonical). KiDS with the law alone is not short anywhere, including G1M and G3M; the record's G11a fail is a fail of the
rule-6 model, not of the law on the baryons.

## The curve test (canonical; alt alike)

| variable | sigma_int (dex) | Spearman rho | sets failing the pull (b) | sets failing leave-one-out (c) |
|---|---|---|---|---|
| M_b,tot | 0.135 | +0.56 | SLACS (+8.9), KiDS-G11a (-4.8) | SLACS (+14.3), KiDS-G11a (-6.4) |
| Sigma_b (= y_N, D3) | 0.125 | +0.54 | SPARC (-4.4), G13a (+3.4), X-COP (+4.9) | SPARC, G13a, X-COP |
| g_N/a0 | 0.125 | +0.54 | as Sigma_b | as Sigma_b |
| V_b | 0.122 | +0.59 | SPARC (-3.4), SLACS (+5.8) | SPARC, KiDS-ISO, SLACS, G13a |
| r/r_ta | 0.125 | -0.43 | SPARC (-4.3), G13a (+3.6), X-COP (+4.8) | SPARC, G13a, X-COP |

Every variable meets (a) sigma_int <= 0.20 and (d) Spearman. None meets (b) and (c), so no variable carries all six
sets. The closest is M_b,tot with Salpeter stars (B1): sigma_int 0.107, all pulls inside 3, and leave-one-out fails only
for KiDS-G11a (canonical) or KiDS-G11a and SLACS (alt).

## What disagrees, in plain terms

- **Same acceleration, different R.** At g_N/a0 ~ 0.06-0.1, the SPARC outer discs read R ~ 1 and the X-COP clusters at
  R500 read R ~ 1.6. This is the old galaxies-versus-clusters split, now inside one test.
- **Same baryonic mass, different R.** At M_b ~ 1e11-2e11 Msun, SLACS inside R_E reads 1.9 at Chabrier, while the
  KiDS lenses of the same mass read ~1 from 0.1 to 2 Mpc. Only Salpeter stars bring SLACS near the KiDS level.
- **Within the clusters,** R falls outward and rises with mass: inner band 2.5, MID 1.2-2.3, OUTER 0.6 / 0.9 / 1.6
  from the low- to the high-mass tercile.
- **Where the shortfall is:** in the centres of the most massive systems (SLACS inside R_E; X-COP inside R500; the
  clusters' inner band; the top mass tercile at 2 Mpc). It is not in their outskirts: the KiDS lenses out to 2 Mpc and
  the two lower cluster terciles at 2 Mpc sit at or below the law. This is information only. The frozen ONE CURVE
  branch (section 7, the comparison with rule 6) was not reached, so no target is named. For the record, rule 6 places
  its charge out toward r_ta, which is the opposite of where these sets put the shortfall.

## Checks

| check | result |
|---|---|
| K0-SLACS | median F_* B 0.5367 / 0.5588 (Chabrier), 0.8571 / 0.8836 (Salpeter) vs SLX1 0.537 / 0.559 / 0.857 / 0.884: PASS; SLX1's K0a-K0d (incl. Newton B = 1) PASS |
| K0-KiDS | unpatched rule-6 harness chi2 199.11175882823 / 195.82665415201 vs 199.1117588282 / 195.8266541520: PASS |
| K0-G13a | G-OUT-M3 Z 4.4081338 / 4.0736807 vs 4.408134 / 4.073681; X-COP line 0.01289 vs 0.0129: PASS |
| K0-law | Newtonian baryons give R_KiDS 6-98 and R_G13a 7.8-11.1 (law-only brings them to ~1); the law-only G13a prediction equals the grader's own reference C* to <= 1.1% in every key (D4) |
| K-SPARC (control) | median R 0.982 / 0.904 |
| K-XCOP | M_FORW(<R500) / M500 (Ettori 2019) median 0.977 (0.873-1.079) |
| K r_ta | RGK1's xta is an exact M_b^(-1/6) law (max deviation 1e-13 dex), so r_ta extends to cluster masses exactly |
| MUTATE | 200 permutations of (R, sigma, N_obj): 0 of 200 read ONE CURVE on either footing: BITES (nearly empty here, since the primary already fails, D5) |
| K-plant (D1, post hoc) | a planted one-variable curve with the real x, the real errors and 0.10 dex scatter reads ONE CURVE in 0.98 / 0.84 / 0.86 / 0.86 / 0.74 (canonical) and 0.98 / 0.82 / 0.78 / 0.82 / 0.58 (alt) of 50 draws: the test can say ONE CURVE |
| Lean | none (no algebra beyond R = 1/(F_* B); criteria section 6) |
| peak RSS | KiDS 1.56 GB, clusters < 0.1 GB, main 0.18 GB |

## Files

- `mmr1_kids.py` / `.json` / `.out`: KiDS per bin and window, law-only and Newtonian.
- `mmr1_clusters.py` / `.json` / `.out`: the cluster chain in base, law and Newton modes, plus the per-cluster log.
- `mmr1_main.py` / `.json` / `.out`: assembly, tests, brackets, MUTATE, K-plant.
- Plots: `mmr1_R_vs_X_canonical.png`, `mmr1_R_vs_X_alt.png` (log R against the five variables, with the joint
  monotone fit).
- `run_*.txt`: console logs.

## Limits

- M_B uses the spherical, isolated law. With no external field, M_B is an upper value, so R is a lower value. The KiDS
  harness includes neighbours (a1) and a host term with the same law.
- The variables mix 3-D enclosed baryons (all sets) with each set's own estimator for M_obs: projected for SLACS and
  the lensing sets, hydrostatic for X-COP, rotation for SPARC.
- G13a carries only 3 stacks. Its pull failures come from the stacks' small errors.
- Sigma_b and g_N/a0 are proportional by definition within a footing (D3), so the test has four independent variables.
