# A0ZB3 RESULT: A0ZB1's a0(z) branches on halo-free baryons, slope and level (2026-12-07)

Criteria: `A0ZB3_CRITERIA.md`, origin d85538edf0, committed alone before any number. One run, no departure. Adopts nothing.
kappa = 1/2 FITTED. Run: `OMP_NUM_THREADS=1 nice -n 15 python3 a0zb3.py` (about 1 minute); `MUTATE=1` for the twin.

## Controls (all pass; run before any word)
- K0: 882 of 882 file hashes match; |S| = 109.
- K1: CFG198 reproduced: b_i +0.7889 (record +0.789), b_ii -0.0408 (record -0.041).
- K2: CFG199 reading b reproduced: b_ii -0.2161, b_i +0.6333, lowest-third level -10.1435 (all exact to 4 decimals).
- K3: A0ZB1 F_canonical reproduced: T1 680.11, T2 28.83.
- K4: nu_std is the standing law g^2 / (a0 + g) = g_N (2e-16) and inverts (2e-13).
- K5: a planted flat-canonical world reads F_can level NOT EXCLUDED (median r 0), F_alt EXCLUDED BELOW (-0.033), slope 0.
  87 of 109 galaxies carry a planted root. In the other 22, the SED + H2 baryons alone exceed the total (D < 1).
- K6: a planted 0.8 dex/z rise moves b_ii by exactly +0.8000, and flat reads slope EXCLUDED (CI [+0.143, +1.006]). The test
  has power, so no LOW POWER label is needed.
- MUTATE twin (`a0zb3_MUTATE.*`): the same rise is put on every g_obs. The primary reads flat slope EXCLUDED, as required.
  This is a failing world by design, and its words are not read.

## Primary (reading bD, SED M* + H2 in the model's own geometry, the DC14-fitted mass cancels, kernel nu_std)
b_ii = **-0.239 [-0.657, +0.206]** dex per unit z (n 85; D <= 1.05 in 9 low-z and 15 high-z galaxies). The level is read on
all 109 galaxies: r = log10 g_obs - log10 g_pred, median with a 95 % bootstrap CI. s_L is the factor on the branch's a0
that zeroes the median r.

| branch | ref slope | SLOPE | vs A0ZB1 | median r [95 %] | LEVEL | vs A0ZB1 | log10 s_L |
|---|---|---|---|---|---|---|---|
| F flat, canonical | 0.000 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.048 [-0.161, **-0.0006**] | EXCLUDED, BELOW | HOLDS, direction REVERSED; row-dependent | -0.156 |
| F flat, alt | 0.000 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.084 [-0.197, -0.032] | EXCLUDED, BELOW | HOLDS, direction REVERSED; row-dependent | -0.238 |
| D rho_DE(z), canonical | -0.047 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.057 [-0.169, **+0.0001**] | NOT EXCLUDED | **FLIPS**; row-dependent | -0.157 |
| D rho_DE(z), alt | -0.047 | NOT EXCLUDED | **FLIPS**, ROBUST | -0.093 [-0.204, -0.031] | EXCLUDED, BELOW | HOLDS, direction REVERSED; row-dependent | -0.240 |
| E a0 ~ E(z), canonical | +0.258 | EXCLUDED | **FLIPS**; row-dependent | -0.140 [-0.241, -0.102] | EXCLUDED, BELOW | NEW | -0.419 |
| E a0 ~ E(z), alt (= A0ZB1's C) | +0.258 | EXCLUDED | **FLIPS**; row-dependent | -0.175 [-0.275, -0.136] | EXCLUDED, BELOW | HOLDS, direction REVERSED | -0.501 |
| III's law (1 + 1.59 z) | +0.299 | EXCLUDED | NEW; row-dependent | -0.220 [-0.318, -0.182] | EXCLUDED, BELOW | NEW | -0.598 |
| P LCDM proxy, canonical anchor | +0.123 | NOT EXCLUDED | HOLDS (A0ZB2); row-dependent | -0.091 [-0.181, -0.037] | EXCLUDED, BELOW (ANCHORED) | NEW | -0.254 |
| P LCDM proxy, alt anchor | +0.123 | NOT EXCLUDED | HOLDS (A0ZB2); row-dependent | -0.123 [-0.217, -0.072] | EXCLUDED, BELOW (ANCHORED) | NEW | -0.336 |

## Robustness (the rows where a word differs from the primary)
- **Flat and rho_DE(z) slopes are NOT EXCLUDED in all 11 rows**: g_obs, geometry, gas, H2, kernel, route (iii), and the
  censoring-free residual slope R-k.
- **E(z) slope** is NOT EXCLUDED in R-a (no pressure), R-b (CFG198 scale), R-d and R-e (gas bounds) and R-j (no H2).
  **III's law** is NOT EXCLUDED in R-a, R-b, R-d and R-e. R-k (censoring-free) excludes E(z), III and P.
- **LCDM proxy slope** is EXCLUDED in R-c (thin disc), R-g (H2 x 2) and R-k. Flat is not excluded in any of these rows.
- **The level is not robust for any branch.** R-b (CFG198's withdrawn g_obs scale) lifts every r by +0.10 to +0.16.
  R-j (no H2) puts flat, D and P ABOVE and EXCLUDED. R-f (H2 x 0.5), R-e (Sigma_HI 15) and the nu_mono / nu_RAR kernel rows
  make flat-canonical NOT EXCLUDED. R-a (no pressure) and R-c (thin disc, 51 of 109 with D < 1) push every branch further
  BELOW. III's law is the most stable level word: EXCLUDED BELOW in every row except R-j.

## Against interest, stated plainly
- **The level.** The task brief's "0.25-0.65 dex ABOVE both footings" is CFG198's number, which CFG199 withdrew.
  - On the model's own velocity with halo-free baryons, the data sit **BELOW** every branch.
  - Flat-canonical needs a0 x 0.70 (log10 s_L -0.156). At face value its level reads EXCLUDED, by 0.0006 dex at the CI's
    upper end.
  - The alt footing needs a0 x 0.58 and reads EXCLUDED.
  - Neither word survives the gas, H2 and kernel rows. CFG262 put this recipe's systematic half-width at 0.7-0.9 dex in a0.
- **The pressure term.** Reading bD carries the asymmetric-drift term (median factor 1.6 on v^2). Without it (R-a), every
  branch is lower still: flat-canonical r is -0.159 and s_L is -0.415.
- **The baryons.** In 22 of 109 galaxies, the SED + H2 baryons alone exceed the model's total. This is a statement about
  the baryon model against the dynamics, not about the law.

## Reading
- On baryons that do not pass through the DC14 LCDM-halo fit, **A0ZB1's slope exclusion of flat a0 does not hold**. Flat
  and rho_DE(z) are NOT EXCLUDED in every row (FLIPS).
- The rising branches go the other way. a0 ~ E(z) (A0ZB1's only shape-consistent branch) and III's law read slope EXCLUDED
  in the primary (FLIPS for E). That word is gas- and pressure-dependent.
- A0ZB2's LCDM proxy rival, graded like for like on the same baryons, reads slope NOT EXCLUDED as flat does (HOLDS). It
  loses that word in three rows where flat keeps it.
- **On level, every branch reads BELOW the data's requirement except D-canonical, and no level word is robust.** A0ZB1's
  level exclusions HOLD in word but with the direction REVERSED. They now say the halo-free baryons plus the law
  over-predict the totals, where A0ZB1's bins sat above every branch.
- The record's standing grade, printed beside: MUSE-DARK III is NON-DIAGNOSTIC. These are face-value statistical words on
  one GalPaK3D/DC14 model output per galaxy plus an SED mass. Nothing here shows which stellar mass is right (CFG236).
  Adopts nothing.

## Hand expectations (frozen), scored
- HE1 (b_ii near -0.2, CI about -0.75 to +0.3; F, D, P not excluded; E and III borderline): **hit**. b_ii is -0.239
  [-0.657, +0.206]. E and III fell on the EXCLUDED side.
- HE2 (level BELOW; F-can r -0.05 to -0.15; F-alt, E, III, P EXCLUDED BELOW): **hit**, with F-can at the edge (-0.048).
  D-canonical NOT EXCLUDED was not forecast.
- HE3 (level words not robust): **hit**.
- HE4 (K6 has power): **hit**.

## Files
`A0ZB3_CRITERIA.md`, `a0zb3.py`, `a0zb3.out`, `a0zb3.json`, `a0zb3_MUTATE.out`, `a0zb3_MUTATE.json`, `A0ZB3.lean`
(`A0ZB3_lean.out`: exit 0), `A0ZB3_MUTATE.lean` (`A0ZB3_MUTATE_lean.out`: exit 1, as required), `README.md`.
