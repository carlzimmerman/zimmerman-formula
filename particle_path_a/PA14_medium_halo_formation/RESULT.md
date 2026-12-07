PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA14 result: dark-medium halos from the medium's own formation physics fail G* on SPARC half A

Criteria: `PA14_CRITERIA.md` (61a8684695, committed alone before any galaxy number). Departure D1:
`PA14_DEPARTURE_D1_POST_RESULT.md` (d037c37218, POST-RESULT, committed alone before use). Script: `pa14.py`, giving
`pa14.out` / `pa14.json` (frozen), `pa14_D1.out` / `.json` (D1), `pa14_MUTATE.out` / `.json` (twin), `cache/` and
`run_*.log`. Lean: `PA14.lean` exits 0 and `PA14_MUTATE.lean` exits 1 (`compile*.txt`). kappa = 1/2 and 5.41 FITTED.
Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.

## Words (halo rows use no a0, so each holds on both footings; printed per footing, never pooled)

- **Frozen word: NOT EVALUABLE**, on both footings, for both rows and the lane. K3 (compiler identities, tolerance
  1e-9) read 1.5e-4. The cause is one identity, the C1 one. The solver stored M at the first caustic by linear
  interpolation, but the compiler reads its table log-log.
- **Via D1 (POST-RESULT): NO REGISTERED MEDIUM-FORMED ROW PASSES G* ON HALF A**, on both footings. D1 takes M at the
  first caustic from the compiler's own interpolator. K3 then reads 1.7e-15, and every other control is unchanged.
  - TA FAILS G*.
  - C1 FAILS G*.
  - Each fails all three parts: free rms, the U window and fixed-Upsilon rms.
  - The C1 numbers do not move at any printed digit (free 0.140309 frozen, 0.140304 via D1).

| row | free rms | U_median | fixed-Upsilon rms | G* (canonical) | G* (alt) | T2.SPARC alone |
|---|---|---|---|---|---|---|
| TA: M_ta = 6.41 M_b | 0.1538 | 1.00 | 0.2619 | FAILS (all three parts) | FAILS (all three parts) | FAILS |
| C1: 6.41 M_b inside the first caustic | 0.1403 | 0.82 | 0.2172 | FAILS (all three parts) | FAILS (all three parts) | FAILS |
| form B law-only, canonical (PA12, reproduced by K0) | 0.0507 | 0.57 | 0.1195 | FAILS (fixed part) | - | PASSES |
| form B law-only, alt | 0.0517 | 0.52 | 0.1056 | - | FAILS (fixed part) | PASSES |
| PA7 D M-Du none (LCDM inputs), same galaxies | 0.0956 | 0.54 | 0.1713 | FAILS | FAILS | FAILS |

Subset g_b < 0.1 a0 (information): TA reads 0.2292 / 0.4008 canonical and 0.2170 / 0.3932 alt. C1 reads 0.1914 / 0.3363
and 0.1811 / 0.3296. Form B reads 0.0769 / 0.1153 and 0.0788 / 0.1178.

**What the word covers.** This one class, the collisionless w = 0 dark medium. This one infall solution: self-similar,
epsilon = 1, radial orbits, EdS. This background: native omega_b, no Lambda in the infall. This mass rule: the observed
stars and cold gas times 6.41, with no missing baryons. It is not a statement about dark media in general. Half B stays
unread.

## Formation and controls

The formation calculation is Fillmore-Goldreich / Bertschinger secondary infall, solved by iteration. The first solve
used tau_max 3e3 from a cold start. The main solve used 1e4, warm-started from the first.

| check | result |
|---|---|
| K0: PA7 D, four combos, through this harness | 0.11147253770, 0.09557398575, 0.11803730531, 0.10124169845 (diff 0.0); form B G* diff 0.0: PASS |
| K1 (a): local slope rises inward to 3/4 | 0.6949 / 0.7105 / 0.7221 on [1e-2, 3e-2] / [4.6e-3, 1e-2] / [1.5e-3, 4.6e-3]: PASS (innermost within 0.75 +- 0.04) |
| K1 (b): first caustic (Bertschinger 0.364) | 0.3636: PASS |
| K1 (c): M(1) = 1, converged | 1 to 1e-12, last change 1.4e-3 < 2e-3: PASS |
| K2: tau_max 3e3 vs 1e4 | 0.0018 dex (<= 0.01): PASS |
| K3: compiler identities | frozen 1.5e-4: MISSED (1e-9). Via D1, 1.7e-15: PASS |
| K4: planted pass through G* | free 0.0204, U 0.50, fixed 0.0209: PASSES as it must |
| K4: planted fail (halo mass x 10^0.5) | free 0.0762, U 0.30, fixed 0.1918: FAILS as it must |
| twins on TA | X x 2 moves the rms 18.3 %, omega_b x 4 moves it 8.2 %, shuffle 41.6 %: 3 of 3 bite |
| MUTATE: r_ta ~ t^1 | caustic 0.3291, slope 0.65: K1 fails, exit 1. Caught. |

The infall solution gives M(lambda) = 0.0633 at lambda = 0.01 and 0.675 at the first caustic. A data point below
lambda_a = 1.5e-3 takes the analytic lambda^(3/4) asymptote: 83 of 1664 points. r_ta at Upsilon 0.5 runs from 72 to 1231
kpc (median 299).

## Reading (information, not a word)

- **The halos come out too light.** At each galaxy's outermost point, the medium supplies a median of 10^-0.61, about a
  quarter, of the acceleration the data need beyond the baryons (88 galaxies, Upsilon 0.5).
  - The free Upsilon goes to the top of its grid to compensate, which is why U_median is 1.00 for TA.
  - The by-hand expectation (section 6 of the criteria) was this direction, a factor of 2 to 3 short in dwarfs. It
    came out larger.
  - X76 (route E) found the same direction for fair-share halos.
- **More mass does not rescue the shape.** POST HOC, a global multiplier k on M_ta scanned over 10^0 to 10^2:
  - The best free rms is 0.1132, at k = 10^0.68 (about 4.8 times the observed budget). There U falls to 0.33 and the
    fixed part reads 0.1580.
  - No k passes T2.SPARC alone, and no k passes G*.
  - So the r^(-9/4) self-similar cusp misfits these curves at any normalisation, not only at the counted-once one.
- **The native ratio X = 5.27** in place of 5.41 reads 0.1550, U 1.02, fixed 0.2655. Nothing changes.
- **Against PA7's LCDM-input halos.** PA7's D M-Du none halos read 0.0956 free and 0.1713 fixed. Taken from formation
  physics on the observed budget instead, the halos read worse on both parts. Neither passes.

## Verified and inferred

**Verified by computation here:** every number above, from one run with fixed seeds through PA12's imported G*.

**Inferred, not checked:**
- That Lambda's effect on the turnaround density would not rescue the rows. Lambda raises the turnaround overdensity,
  which shrinks r_ta and concentrates the halo. The POST HOC multiplier scan suggests that shape, not level, is the
  binding problem, but it does not test this.
- That a less idealised infall would change the inner profile. Non-radial orbits, a finite-curvature peak or mergers
  are the ingredients X44 named for c_f of about 4. They are new ingredients, not in this lane.

## Open

- A pass would need either a mass rule that counts more than the observed baryons, or an inner profile that is not the
  radial-orbit cusp.
  - Counting more than the observed baryons is a missing-baryon reservoir, and would be a new assumption.
  - A different inner profile needs angular momentum, a core from the medium's own pressure (another class), or a
    baryon response.
  - Each is a new lane with its own frozen criteria.
- The self-interacting class (DS) would need its own gravothermal formation history before it could be built this way.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. A pass would not be an adoption.
Adopts nothing.
