# HCR1 RESULT (2026-12-08): G10c's HUD low STANDS on both footings when the red teams' justified corrections are combined

**Word: STANDS (canonical), STANDS (alt).**

On the joint justified corner, the median for the 105 HUDs is:
- canonical **-0.422 [-0.502, -0.285]**;
- alt **-0.459 [-0.540, -0.323]**.

The line is -0.10. The upper end falls short by 0.185 dex (canonical) and 0.223 dex (alt).

**LCDM** was run on the same joint chain with LCU1's ingredients. Its median is -0.27 to -0.46 across its 8 combinations; the primary combination (R1 + NFW) gives **-0.361 [-0.495, -0.265]**. Every combination reads FAILS LOW.

The status of this lane:
- TEST lane. Criteria: `HCR1_CRITERIA.md`, committed alone before any code or combined number (origin 6a8f40b3ae). The code was committed before its first run.
- The lane was not blind (the criteria list what the author knew).
- Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
- Cold dark energy is a gravitating field component, never a particle.

Run:
- `nice -n 15 python3 -I -B hcr1.py`: 3457 s, one process.
- `hcr1.py --mutate`, then `hcr1_lean.py`, `lean HCR1.lean` and `lean HCR1_MUTATE.lean`.

## What was combined, and how

Every element below acts jointly inside one per-object chain: HIW1's HI-profile forward model with INC2's posterior-weighted inclination solve, and the law nu = 1/2 + sqrt(1/4 + 1/y) at 3 r_h. Elements are never combined by adding dex shifts. Treatments that set the same quantity count as one element.

Per-correction numbers are on the canonical footing: the 105-HUD median when that element alone moves to its best level, measured from HIW1's central -0.647.

| element (treated by) | justified levels (J) | best alone | J corner pick |
|---|---|---|---|
| Inclination: HIW1's estimator and q0, INC2's shape family x beta x b/a, and RTG10's sigma are one element | INC2 measured-shape families T35, O50, R45; betas measured on the HUDs' own selection margins (0, 0.70, 1.04, 1.11, 1.12); b/a used or population; or HIW1's Durbala per-galaxy b/a | +0.144 (T35, beta 1.12, population: -0.503). Durbala: +0.017 | T35, beta 1.12, population |
| Rotation-curve shape R_t / R50,HI (HIW1) | 0.25, 0.5, and 0.715 (fit to Shi+2021's AGC 242019 curve: R_t 4.50 +- 1.28 kpc over R50,HI 6.3 kpc) | +0.060 (0.715) | 0.715 |
| HI turbulence sigma (HIW1; acts jointly with the asymmetric drift) | 4, 6, 8, 10 km/s | +0.016 (10) | 4 (after the ascent) |
| Pressure support / asymmetric drift | on (central) | n/a | on |
| Distance scale: HIW1's H0 and TRG1's coherent flow are one element | H0 67 / 70 / 74 | +0.024 (74) | 74 |
| Stellar M/L_r (HIW1) | x0.5 / x1 / x2 | +0.028 (x0.5) | x0.5 |
| Helium (HIW1) | 1.33 / 1.36 | 0 (1.33 is already central) | 1.33 |
| Baryon geometry (HRC1's thin-disc force vs UDP1's point mass) | point / disc | 0: the disc lowers it to -0.673 | point |
| HI flux scale (HIW1) | J+ only (no published coherent offset located) | +0.032 (x0.9) | J+ only |
| External field (UDP1) | not a correction (form B as graded is the isolated law) | the corner is unchanged at 0.01 a0 (-0.422) and at 0.05 a0 (-0.422 [-0.499, -0.282]) | n/a |

Four red-team results enter no corner:
- RDU1: no observed variable carries the gap.
- HIW1's route E: deepens the low by 0.21.
- HRC1's resolved rows: these are not width rows.
- Lelli's i = 15 deg for AGC 114905: a fit, not a measurement.

**Joint and sum of singles.** On the J corner the joint gain over central is +0.225 (canonical) and +0.227 (alt). The single best gains sum to +0.272 / +0.274. Combining is mildly sub-additive here: a lower inclination puts more of the width into turbulence. That is the opposite of Pal 4, where the corner overturned the rejection.

## Corners (105 HUDs; median with UDP1's boot_median 95 % interval)

| chain | canonical | alt | reading |
|---|---|---|---|
| UDP1 (i 60 deg) | -0.698 | -0.735 | |
| HIW1 central | -0.647 [-0.732, -0.517] | -0.686 | STANDS |
| HIW1 corner (one-factor lane's own corner) | -0.419 [-0.530, -0.303] | -0.458 | STANDS |
| INC2 favourable (one-factor) | -0.453 [-0.560, -0.335] | -0.493 | STANDS |
| **J corner (justified, joint)** | **-0.422 [-0.502, -0.285]** | **-0.459 [-0.540, -0.323]** | **STANDS / STANDS** |
| J+ corner (every red-team bracket end; information): thin O20 shape, R_t 1.0, HI x0.9 added | -0.264 [-0.373, -0.153] | -0.302 [-0.439, -0.204] | STANDS / STANDS |

Information on the canonical J corner:
- Newton (baryons only): +0.459 [+0.352, +0.578].
- MOND with a0 = 1.2e-10: -0.471.
- HUDs below baryons-only Newton: 8 of 105 (23 of 105 on the central chain).

Even the generous J+ corner, which adds the unmeasured thin-disc shape, still misses the line by 0.053 (canonical) and 0.104 (alt).

## Like for like: LCDM on the same chains (LCU1's ingredients, seeds and draws)

| chain | R1+NFW | R1+DC14 | R2+NFW | R2+DC14 | R3+NFW | R3+DC14 | R4+NFW | R4+DC14 | form B can. |
|---|---|---|---|---|---|---|---|---|---|
| central | -0.661 | -0.641 | -0.660 | -0.609 | -0.680 | -0.634 | -0.680 | -0.600 | -0.647 |
| J corner | **-0.361** [-0.495, -0.265] | -0.328 | -0.313 | -0.269 [-0.374, -0.146] | -0.324 | -0.288 | -0.462 | -0.378 | **-0.422** |

On the central chain LCDM reproduces LCU1. On the J corner every combination reads FAILS LOW (p_low 0). LCDM gains more than form B from the same corrections (+0.30 against +0.23). The M/L x0.5 and H0 74 baryons lower its abundance-matched halo while form B's deep-regime g changes only as M_b^(1/2). Even so, no LCDM combination reaches the line: its best upper end is -0.146 (R2 + DC14). Under the same rules the HUDs still count against LCDM.

## Reported beside the word

- **FRIDA (9 rows, HIW1's chain; not in the word).**
  - Canonical: J corner (i - 1 sigma, R_t 0.715, sigma 4, M/L x0.5) gives -0.220 [-0.473, **-0.074**], which reaches the line. J+ gives -0.096.
  - Alt: J corner gives -0.258 [-0.512, -0.112], which stays below. J+ gives -0.133 [.., +0.145].
  - This is the same split as HIW1: FRIDA's 9 rows with measured HI inclinations and large errors can reach the line; the 105 cannot.
- **AGC 114905 (separate).**
  - Measured levels: i 29 (31 +- 2), D 77.2 (78.7 +- 1.5), M/L x0.5.
  - Canonical: -0.727 -> -0.658, and Delta + 2 s is -0.420.
  - Alt: -0.765 -> -0.697.
  - Both stay far below -0.10.

## What it means for G10c / G10 (no word change)

Combining the red teams' justified corrections jointly recovers about 0.23 dex of the 0.65 dex low. That is less than the sum of the single steps, and leaves the 105-HUD upper end about 0.19 dex (canonical) short of the line. The P4R1 lesson (combined factors overturning a rejection) does not carry over to the HUDs. G10c's FAILS stands, and so does G10's. The relabel route RTG10 found for G10b and G10d is not available here.

What remains is the same as before. Only an inclination for the whole population well below every measured selection model, together with a still-rising curve, approaches the line: J+ reaches -0.15, still short.

The same corrections leave LCDM failing too, by -0.27 to -0.46. The HUD wall remains a joint problem, not one that separates the law from LCDM.

## Checks

All pass.

| check | result |
|---|---|
| K0a law | gl(y)/y equals nu to 1.4e-14 |
| K0b HIW1 central | all-central chain reproduces hiw1_table per row to 5e-5; median -0.6466 |
| K0c HIW1 corner | -0.419 [-0.530, -0.303]; FRIDA upper -0.038, exact |
| K0d INC2 | central -0.573 and favourable -0.453 [-0.560, -0.335], exact |
| K0e UDP1 / LCU1 | UDP1 -0.6982; LCU1 R1 + NFW -0.6610 |
| K1 planted law | planted central 0.0000, planted J corner +0.246 / +0.245: REACHES on both footings |
| K2a MUTATE, nu = 1 | form B equals Newton at the J corner to 1e-16 |
| K2b MUTATE, all-off | equals central Newton to 5e-5 |
| K2c MUTATE, word flip | flipped words fail the consistency check on both footings (bites) |
| Lean | `HCR1.lean` has 206 theorems (every printed reading, both lane words, information cells), all by `decide`, exit 0; `HCR1_MUTATE.lean` (canonical lane word flipped) exits 1 |

## Limits

- R_t,meas rests on one tabulated resolved HUD curve, and the cap and J+ cover the rest.
- The M/L calibration spread and the HUD shape sources are cited as INC2 / HIW1 cited them (PROVISIONAL).
- The disc-geometry element used HIW1's Wang+2016 HI size and FRIDA's median profile for every HUD.
- LCDM keeps LCU1's h = 0.7 for its halos at H0 74 (its frozen ingredient).
- No download. hiw1.py, inc2.py, lcu1.py, mir1.py and hrc1.py were read only and sha256-pinned.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
