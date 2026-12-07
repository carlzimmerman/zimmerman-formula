# A0ZB4 RESULT: A0ZB3's level gap, split by pressure support and by baryon-mass shape (2026-12-07)

Criteria: `A0ZB4_CRITERIA.md`, local e2cd95685c, committed alone before any number. One run, no departure. Adopts nothing.
Run: `OMP_NUM_THREADS=1 nice -n 15 python3 a0zb4.py`, about 15 minutes. `MUTATE=1` runs the twin.

## Verdict
**UNDECIDED for all nine branch rows**: F, D and E on each footing, III, and the LCDM proxy on each footing.
- The frozen planted-world gates failed, so neither split's words may enter the overall word.
- P1 failed: the planted +30 % asymmetric-drift error is detected in only 27 of 200 realisations, so Split 1 is NOT
  TRUSTED.
- P3 failed: a planted pure a0 x 0.70 offset is called "mass calibration" in 53 of 200 realisations, so Split 2 is NOT
  TRUSTED.
- P2 passed: the planted +0.08 dex mass error was called mass calibration in 146 of 200.
- This is the lane's answer: with these data and this construction, the frozen tests cannot attribute the gap.

## Controls
- K1: A0ZB3's primary was reproduced, with b_ii -0.238558 and all nine median r values to 4e-7.
- K2: a0_emp = g_obs (x - 1) equals A0ZB3's implied a0 to 3e-15.
- K3: the levers were confirmed by finite difference.
  - At fixed g_b, Neon's levers 2 + 1/(x-1) and -(1 + 1/(x-1)) hold.
  - In A0ZB3's primary (R199) construction, the velocity lever is exactly 1, because x = g_obs / g_b does not depend on
    the velocity.
- Planted worlds (F_can, 200 realisations each):

| world | sigma 0.10 (gating) | sigma 0.20 (stress) | gate |
|---|---|---|---|
| P1 AD +30 % | S1b negative 27, positive 1, none 172 | negative 14, positive 3 | **FAIL** (needs >= 140 negative) |
| P2 mass +0.08 dex | mass 146, flat 10, not separated 44 | mass 162 | PASS |
| P3 a0 x 0.70 | flat 74, mass 53, not separated 73 | mass 137, flat 0 | **FAIL** (biased toward "mass") |

- In P3, S1b gives a false positive in 7 of 50 realisations, always with the + sign.
- The real data's robust scatter of R is **0.614 dex**, three times the gating world's 0.200. The planted worlds are
  therefore optimistic, and the real-data shape test has less power than even the stress row.
- MUTATE twin (model B made degenerate with A): P2 fails with 0 of 200 called mass, as required. Lean: `A0ZB4.lean` exit
  0, `A0ZB4_MUTATE.lean` exit 1.

## What the real data show (information only, NOT TRUSTED by the frozen gates)
- **The gap is organised by v/sigma, steeply.**
  - r (flat-canonical) is +0.149 [+0.090, +0.211] in the rotation-dominated tercile (f_AD 1.16, v/sigma 3.1).
  - It is -0.136 in the middle tercile (f_AD 1.60).
  - It is -0.281 [-0.366, -0.219] in the pressure-dominated tercile (f_AD 3.24, v/sigma 0.8).
  - The trend slope is -0.886 [-1.086, -0.661] per dex of f_AD. Every branch shows the same slope, between -0.86 and -0.90.
- In the rotation-dominated tercile, the data sit **ABOVE** flat on both footings (s_L +0.36 canonical, +0.28 alt). They
  are consistent with E(z)-alt and with III's law (CIs contain 0).
  - The whole "BELOW" gap of A0ZB3 comes from the dispersion-dominated two thirds.
  - P1 shows that a 30 % mis-set drift coefficient produces a trend far smaller than this, so the size is not explained by
    an AD-coefficient error of that order. In R199, f_AD may also correlate with q (fDM, mass ratio).
- **Mass-shape test on the real data:**
  - Model B is preferred for every branch: Delta AIC +19.5 (F_can) to +43.6 (III). The thin-disc row T gives +25 to +38.
  - The X15 row (x > 1.5) reverses flat: F_can -5.0, FLAT A0 OFFSET.
  - The joint fit runs to the delta bound (3.0), which marks it as degenerate.
  - With P3's bias toward "mass", none of this is evidence.
- **S2b:**
  - R falls with g_b / a0 (slope -0.50 [-0.84, -0.22] for flat). That is the direction model B predicts, and also the
    direction P3's bias produces.
  - r against f_H2 shows no significant trend (-0.21 [-0.66, +0.29]).

## Hand expectations, scored
- HE1 (shape test NOT SEPARATED on real data): **missed**. The real data read B for every branch, though NOT TRUSTED.
- HE2 (no pressure trend): **missed**, and by a wide margin. The steep v/sigma trend is the lane's main piece of
  information.
- HE3 (P2 and P3 pass at 0.10): **half**. P2 hit; P3 missed.

## Reading
- The frozen rule attributes nothing. Neither split has enough power or freedom from bias at the real scatter.
- Not graded, but plain: A0ZB3's below-the-footings level is not uniform. Rotation-dominated MUSE-DARK discs sit at or
  above flat a0, and the deficit lives in the dispersion-dominated galaxies, where the asymmetric-drift and pressure
  treatment (or whatever tracks sigma / v) dominates the total.
- The next lane that can test this needs a split with power by construction. Candidates are a pre-registered v/sigma cut,
  or the no-pressure reading beside bD, frozen in advance.
- Standing grade beside: MUSE-DARK III NON-DIAGNOSTIC. Adopts nothing.

## Files
`A0ZB4_CRITERIA.md`, `a0zb4.py`, `a0zb4.out` / `.json`, `a0zb4_MUTATE.out` / `.json`, `A0ZB4.lean` (`A0ZB4_lean.out`),
`A0ZB4_MUTATE.lean` (`A0ZB4_MUTATE_lean.out`), `README.md`.
