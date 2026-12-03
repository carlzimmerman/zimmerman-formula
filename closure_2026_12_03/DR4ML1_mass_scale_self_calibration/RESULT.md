# DR4ML1 result: a mass scale by mass class, self-calibrated on close pairs

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings,
and the frozen pipeline's mass relation stays the registered one. Nothing is adopted. kappa = 1/2 and 5.41 FITTED; k (the
fit's normalisation) is a different quantity. Footings never pooled. Rule 6 stays ADOPTED. Statistical errors (plus the
calibration's own error where stated). Nothing here says data confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md` (0635966d61, committed alone before any f); code and outputs 46f567184e (`ml1_result.out`,
`ml1_result.json`); departures D-ML1-01 to 04 in `DEPARTURES.md`.

## The words

| footing | word 1 (mass dependence of f) | after the calibration |
|---|---|---|
| canonical | **NO WORD (twin TW-D failed)**; the frozen rule reads MASS SCALE DEPENDS ON MASS | **BOOST SURVIVES THE MASS CALIBRATION** |
| alt | **NO WORD (twin TW-D failed)**; the frozen rule reads MASS SCALE DEPENDS ON MASS | **BOOST SURVIVES THE MASS CALIBRATION** |

The boost word rests on the within-class rise (+0.040 +- 0.007, 5.3 sigma, both footings) and, on the canonical footing,
also on the shell's calibrated gamma-hat (3.1 sigma). **A planted companion population also reads BOOST SURVIVES in 20 of
20 sky pairs**, so this word says the excess is not a mass-relation error; it does not say what the excess is.

## In plain words

The close pairs (0.3-2 kAU), where every theory in play is Newtonian, move faster than Newton with the catalogue masses,
and by different amounts in different mass classes: the pairs would need -5 % to +14 % more mass within 250 pc and +2 % to +22 % in
the shell, the most for pairs with a star below 0.5 solar masses and the least for pairs of two stars above 0.8. That
pattern is significant across all pairs (p 3e-5 within 250 pc, 0.004 in the shell). But it nearly disappears in the cleanest
RUWE third (p 0.11 and 0.93; mean f 1.04 and 1.05). So most of the class-to-class spread travels with RUWE, which points at
unresolved companions or measurement quality rather than at the mass relation itself. This lane cannot separate those
causes. Rescaling each class's masses so its close pairs read Newtonian removes the close-pair excess, as it should. It does
not remove the wide-pair excess. **Inside every mass class the velocities still rise from close to wide separations**
(averaged +0.040 +- 0.007; +0.021 +- 0.011 within 250 pc, +0.055 +- 0.010 in the shell). That rise is unchanged by any mass
factor that is uniform within a class. A mass-relation error predicts no rise inside a class; the twin with a planted smooth
mass error gives -0.002. gamma-hat with its normalisation free barely moves (it was already blind to level). With k fixed at
1, the calibration takes away about half of the excess: 250 pc +0.120 -> +0.054, shell +0.223 -> +0.127 (canonical). The
size of the within-class rise sits between the slight-boost template (+0.025 per class in the TP6 twin) and the companion
template (+0.037). It is about the same in every class (homogeneity chi2 17.9 / 11), and it does not grow with the class's
top-RUWE fraction (slope -0.35 +- 0.15). That is not the pattern a companion population scaled by RUWE would give, but the
COMP twin also rises about evenly across classes, so this does not separate the two either.

## f per mass class (factor on the pair mass that brings the 0.3-2 kAU pairs to the conditioned Newton skies)

| class | U f (all) | U f (clean third) | V f (all) | V f (clean third) |
|---|---|---|---|---|
| C1 both >= 0.8 | 0.951 +- 0.041 | 0.918 +- 0.077 | 1.023 +- 0.031 | 1.046 +- 0.085 |
| C2 >= 0.8 with 0.5-0.8 | 1.072 +- 0.040 | 0.964 +- 0.065 | 1.129 +- 0.031 | 1.098 +- 0.078 |
| C3 >= 0.8 with < 0.5 | 1.042 +- 0.031 | 1.021 +- 0.061 | 1.057 +- 0.063 | 1.024 +- 0.106 |
| C4 both 0.5-0.8 | 0.959 +- 0.044 | 0.984 +- 0.080 | 1.130 +- 0.032 | 1.019 +- 0.057 |
| C5 0.5-0.8 with < 0.5 | 1.143 +- 0.022 | 1.065 +- 0.059 | 1.216 +- 0.038 | 1.098 +- 0.072 |
| C6 both < 0.5 | 1.112 +- 0.028 | 1.147 +- 0.052 | 1.171 +- 0.081 | 0.998 +- 0.141 |
| weighted mean; chi2 / 5 (p) | 1.078; 28.6 (3e-5) | 1.036; 8.9 (0.11) | 1.114; 17.6 (0.004) | 1.052; 1.3 (0.93) |

The second path (per-bin pooling) agrees with path 1 within sigma_f in every class (PASS). Cross-check: f from 0.3-1 kAU
leaves 1-2 kAU residuals of -0.04 to +0.04, all within 1.5 sigma.
BMS1's SB2 comparison (r = 0.958, masses 4 % BELOW the relation) covers M_G 0.6-9 only, above about 0.47 solar masses.
Here, most classes ask for MORE mass, not less. The two measure different things (a dynamical mass against a
velocity-matched factor that absorbs companions), so they are not in conflict and are not compared further.

## Before and after the calibration (2-30 kAU pairs; Delta = gamma-hat minus the 64 Newton skies' mean)

| footing | sample | Delta k free, before -> after | Delta k = 1, before -> after | after: from Newton / slight boost / registered 250 pc (k free) |
|---|---|---|---|---|
| canonical | U (250 pc) | +0.091 +- 0.036 -> +0.091 +- 0.039 | +0.120 +- 0.018 -> +0.054 +- 0.021 | +2.34 / +0.48 / -1.18 sigma |
| canonical | V (shell) | +0.089 +- 0.029 -> +0.092 +- 0.029 | +0.223 +- 0.014 -> +0.127 +- 0.020 | +3.14 / +0.67 / -1.54 sigma |
| alt | U | +0.104 +- 0.039 -> +0.098 +- 0.041 | +0.128 +- 0.018 -> +0.052 +- 0.022 | +2.39 / +0.20 / -1.45 sigma |
| alt | V | +0.104 +- 0.028 -> +0.080 +- 0.027 | +0.235 +- 0.015 -> +0.124 +- 0.018 | +2.99 / -0.37 / -2.89 sigma |

Shell minus 250 pc after calibration: k free +0.001 +- 0.049 (canonical), -0.018 +- 0.049 (alt). With k = 1 the gap
shrinks from +0.103 +- 0.023 (4.6 sigma) to +0.073 +- 0.029 (2.5 sigma) canonical, and from +0.107 to +0.072 (2.5 sigma) alt.

Binned excess (all classes), close / mid / rise: U before +0.038 / +0.054 / +0.016 +- 0.011, after +0.001 / +0.017 /
+0.016 +- 0.011; V before +0.058 / +0.106 / +0.048 +- 0.010, after -0.002 / +0.049 / +0.051 +- 0.010 (4.6 -> 5.3 sigma).
Before calibration these match DR4SX1 (+0.038 close) and DR4UX1 (V rise +0.047).

Brightness thirds after calibration, canonical k free (U / V): A_0 +0.018 / +0.092, A_1 **+0.218 / +0.179**, A_2 +0.029 /
+0.046 (before: -0.042 / +0.084, +0.220 / +0.181, +0.059 / +0.051). The middle third's high gamma-hat is untouched by the
mass calibration. Registered subsets (information; the skies here lack cut 12 and the vtilde-error cut): U before +0.113
(DR4BF1's registered-catalogue value +0.131), V before +0.042 (DR4BF1 +0.066).

## Within-class rise rho_c = q(2-30 kAU) / q(0.3-2 kAU) - 1 (unchanged by the calibration)

| | C1 | C2 | C3 | C4 | C5 | C6 | mean |
|---|---|---|---|---|---|---|---|
| U | +0.044 +- 0.038 | -0.009 +- 0.028 | -0.004 +- 0.024 | +0.104 +- 0.040 | +0.018 +- 0.023 | +0.031 +- 0.021 | +0.021 +- 0.011 (2.0 sigma) |
| V | +0.052 +- 0.021 | +0.033 +- 0.017 | +0.112 +- 0.041 | +0.053 +- 0.023 | +0.091 +- 0.028 | +0.079 +- 0.051 | +0.055 +- 0.010 (5.5 sigma) |
| U + V | | | | | | | **+0.040 +- 0.007 (5.3 sigma)** |

Clean RUWE third: U +0.005 +- 0.020, V +0.045 +- 0.019. Templates per class (twin means): TP6 +0.011 to +0.036, COMP +0.016
to +0.056, planted mass error -0.014 to +0.008, Newton -0.014 to +0.009.

## Twins (20 sky pairs each; mock skies treated exactly as data)

| twin | reads | verdict |
|---|---|---|
| NULL (Newton) | DEPENDS 5 %; REMOVED 95 % / 90 % | PASS |
| TW-M smooth mass error (phi = 1 + 0.30 (0.9 - m)+), Newton | f recovered within 0.02 of planted in every class; DEPENDS 85 %; REMOVED 85 % / 80 %; k = 1 fake boost +0.066 (U) -> -0.005 after | PASS |
| TW-B slight boost TP6 | f flat (DEPENDS 0 %); Delta +0.067 -> +0.067 (U), +0.072 -> +0.071 (V) | PASS |
| TW-B2 boost 1.25 | SURVIVES 100 % | PASS |
| TW-C companions (COMP) | f flat (1.01-1.05); rho-bar +0.037; SURVIVES 100 % | reported |
| TW-D C3 x 1.15 | caught U 85 %, V 40 % | **FAIL** (D-ML1-01) |

A code mutation (each f applied to the mirrored class) moves the calibrated close pool from +0.001 to +0.025 in U (bites;
D-ML1-03).

## Caveats

- POST HOC on samples and statistics already examined (disclosed in the criteria). Statistical errors only, plus calibration
  draws.
- Word 1 has no word: TW-D found a single mutated class in only 40 % of shell skies (V's C3 has 855 close pairs).
- The boost word cannot tell gravity from hidden companions: the companion twin reads SURVIVES every time, and its
  within-class rise (+0.037) is close to the data's (+0.040). The clean-third f being flat suggests that much of the
  class-dependent f is companion- or quality-driven, not a mass-relation error.
- f is a velocity-matched factor. It absorbs anything that speeds up close pairs (companions, noise underestimates), not only
  mass errors.
- The calibrated references scale only the skies' gN; the noise part of vtilde and the mass-range cut are not rescaled
  (criteria section 5).
- U and V lack cut 12 and the vtilde-error cut. The registered-subset rows use U / V skies, so they differ from DR4BF1's
  registered values (+0.113 vs +0.131 at 250 pc; +0.042 vs +0.066 in the shell).
- The within-class rise is driven by V. U alone gives +0.021 +- 0.011 (2.0 sigma), and its clean third gives +0.005 +- 0.020.
- The mass classes use the pipeline's own masses. A star misclassified by the mass error itself would blur the classes.
- PROVISIONAL (from memory, not checked): low-mass photometric relations are the least certain.
