# DR4KN1 result: does the excess scale with acceleration (G M / s^2) or with orbital speed squared (G M / s)?

## The word

| footing | word | frozen rule alone |
|---|---|---|
| canonical | **NO WORD (twin failed)** | NO POWER |
| alt | **NO WORD (twin failed)** | NO POWER |

Failed twins: TW-N (Newton assigned to a description in 15 % / 35 % of sky pairs, limit 10 %) and TW-X (mutated cell caught
in 70 % of U skies, limit 80 %; V 100 %). The power twins TW-L and TW-C also failed, except TW-C on the alt footing (D-KN1-03).

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings never pooled: no a0 enters the data statistic; a0 enters only the
planted law templates. Rule 6 stays ADOPTED. Statistical errors only. Nothing here says data confirm, support, rule out or
close anything. Criteria `FROZEN_CRITERIA.md` (a8fa3e3cb7, committed alone before any cell excess); code and outputs
0418f23842 (`kn1_result.out`, `kn1_second_path.out`); departures D-KN1-01 to 03.

## In plain words

A law of gravity should make the extra speed of wide pairs depend on mass and separation through G M / s^2. A hidden
companion that adds a fixed velocity should make it depend on G M / s. We sorted about 50,000 pairs into five total-mass
classes and twelve separation bins. We gave each mass class its own flat level and asked which mass exponent p in M^p / s
best describes where the excess sets in. The data give p = +1.38 +- 0.70 (U +1.44 +- 1.30, an open interval; V +1.36 +- 0.82).
An independent second fit gives +1.43 +- 0.74. The three descriptions fit almost equally well: summed over both samples,
chi2 is 138.2 for acceleration, 137.0 for orbital speed and 140.0 for separation only, with 104 degrees of freedom at each
fixed p. A difference of about 1 in chi2 separates nothing.

The mocks show why. When the planted signal is strong and clean, the method returns the textbook exponent. The unscreened
law gives p = +0.48 / +0.45 (canonical / alt), and a fixed added velocity gives +0.96. But the two inputs that matter here
come back with no usable exponent. The project's slight boost gives +0.12 / +0.85 with a sky-to-sky spread of 1.1. DR4TR1's
realistic companion populations give -0.68 (central) and -0.40 (HI corner) with spreads of 1.0 to 1.1. A realistic companion
population is not a fixed added velocity: its fraction and its light depend on the stars' masses. So in this estimator it
does not carry the p = 1 signature the idea assumed. At these sample sizes, a slight boost and the realistic companions
cannot be told apart by how the excess scales with mass. The per-sky errors from the chi2 profile are also about two times
too small (D-KN1-03). That is why Newton skies sometimes land far from a reference, and why the twins fail.

## Data (5 total-mass classes x 12 separation bins; 60 cells in U, 58 in V)

| | chi2 ACCELERATION (p 1/2) | chi2 ORBITAL SPEED (p 1) | chi2 SEPARATION ONLY (p 0) | free p minimum | p-hat (path 1) | p2 (path 2) |
|---|---|---|---|---|---|---|
| U (dof 53) | 70.51 | 70.16 | 70.98 | 70.06 | +1.44 +- 1.30 (open) | +0.65 +- 1.25 |
| V (dof 51) | 67.64 | 66.81 | 69.02 | 66.61 | +1.36 +- 0.82 | +1.86 +- 0.93 |
| U + V | 138.15 | 136.97 | 140.00 | | **+1.38 +- 0.70** | **+1.43 +- 0.74** |

Differences (U + V): chi2(speed) - chi2(accel) = -1.18; chi2(sep) - chi2(accel) = +1.85. Second path PASSES in U, V and
combined (|p1 - p2| <= max sigma). Joint-profile minimum (information) p = +1.40. Best fits: the excess grows toward wide
separations (A = -0.07 in U, -0.12 in V, onset z0 near -0.7 / -0.4). The class offsets fall with mass: U +0.13 to +0.04, V
+0.18 to +0.12 from K1 to K5 at p = 1/2. The data cells scatter about 1.1 (U) to 1.2 (V) times more than the Newton skies
(bootstrap against sky sigma). Cleanest RUWE third (information): p runs to the scan edge (+2.50, open) in both samples;
chi2 acc / speed / sep U 64.0 / 63.4 / 64.4, V 55.9 / 55.1 / 56.7.

Against the frozen references, the data's distances are d_L = 1.65 (canonical) / 0.69 (alt) from the slight-boost exponent
and d_C = 2.70 from the central-companion exponent. That is within 2 of the law reference on both footings, but short of
the 3 required from the companion reference. Rule 1 (NO POWER) takes precedence in any case.

## Template exponents in this estimator (20 calibration sky pairs each; median of combined p, SEM)

| template | p (path 1) | SD over skies | p2 (path 2) | mean chi2(speed) - chi2(accel) |
|---|---|---|---|---|
| Newton (H0tw) | +1.00 +- 0.37 | 1.31 | +0.53 | -0.26 |
| slight boost TP6 canonical (1.0725) | +0.12 +- 0.32 | 1.13 | +0.47 | +0.34 |
| slight boost TP6 alt (1.0900) | +0.85 +- 0.33 | 1.19 | +0.29 | +0.02 |
| unscreened law H2 canonical | **+0.48 +- 0.10** | 0.36 | +0.41 | +2.31 |
| unscreened law H2 alt | **+0.45 +- 0.06** | 0.22 | +0.50 | +5.00 |
| fixed added velocity COMP | **+0.96 +- 0.17** | 0.62 | +0.72 | -1.34 |
| DR4TR1 companions, central | -0.68 +- 0.32 | 1.12 | -0.61 | +0.51 |
| DR4TR1 companions, HI corner | -0.40 +- 0.27 | 0.95 | +0.01 | +2.29 |

The external field enters the law templates through `gamma_of_y(..., y_extN(a0))` and B_M1. With it, the unscreened law
still reads close to p = 1/2 in this estimator.

## Power (power skies 20-39; fraction assigned to its own description, at 3 sigma / 2 sigma)

| template | canonical | alt |
|---|---|---|
| slight boost TP6 (own footing) -> ACCELERATION | 0.00 / 0.05 | 0.05 / 0.30 |
| unscreened law H2 (own footing) -> ACCELERATION | 0.10 / 0.50 | 0.35 / 0.75 |
| central companions CC -> ORBITAL SPEED | 0.00 / 0.25 | 0.25 / 0.50 |
| HI companions CHI -> ORBITAL SPEED | 0.15 / 0.55 | 0.70 / 0.70 |
| fixed added velocity COMP -> ORBITAL SPEED | 0.05 / 0.05 (reads ACCELERATION 0.45 / 0.70) | 0.05 / 0.05 (reads ACCELERATION 0.50 / 0.75) |
| Newton, assigned to either | 0.15 | 0.35 |

The law reference and the companion reference sit 1.8 (canonical) and 3.3 (alt) combined SEMs apart. rec_L and rec_C
are both below 0.5 on both footings, so the frozen rule reads NO POWER. The textbook added velocity (COMP, p +0.96) is
mostly assigned to ACCELERATION. That is because the frozen companion reference is the realistic population's p (-0.68),
not 1. The references, not the scaling idea, decide the labels here.

## Twins

| twin | canonical | alt |
|---|---|---|
| TW-L unscreened law -> ACCELERATION (>= 0.5) | 0.10 FAIL | 0.35 FAIL |
| TW-C HI companions -> ORBITAL SPEED (>= 0.5) | 0.15 FAIL | 0.70 PASS |
| TW-N Newton assigned to neither (>= 0.9) | 0.85 FAIL | 0.65 FAIL |
| TW-X mutated cell K3 x 3-5 kAU x 1.15 caught (>= 0.8 each sample) | U 0.70, V 1.00 FAIL | same |

## Caveats

- POST HOC on samples already examined (criteria section 9). Statistical errors only.
- The per-set exponent error, half the chi2 <= min + 1 interval, is too small by about two times for weak signals (D-KN1-03).
  The data's +-0.70 is probably understated by a similar factor.
- p is weakly constrained by design. The mass classes span 0.43 dex in median log M, so the onsets under p = 1/2 and p = 1
  differ by only about 0.2 dex in separation.
- The logistic onset with fixed width (0.25 dex) is one choice of smooth function. The exponents a template returns are
  specific to this estimator. That is why they were measured in mocks rather than assumed.
- The realistic companion model (DR4TR1) is itself PROVISIONAL (field-star statistics from memory, in that lane). Its
  exponent depends on how companion fraction and blending vary with mass.
- The data cells scatter 10-20 % more than the Newton skies. Cell sigmas come from the skies alone.
- V is DR4UX1's scratch copy (sha256 equals the committed record), not rebuilt. The cell grid uses each set's own pipeline
  masses. The mock skies' masses come from their own noisy distances and, for the companion skies, their blended light.
