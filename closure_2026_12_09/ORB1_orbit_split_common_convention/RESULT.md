# ORB1 RESULT: CLU1's rotation-versus-dispersion split under one common mass convention

**Word, both footings: SURVIVES.** The split between the low-density rotators and the Coma ultra-diffuse galaxies, at
matched y, stays above 2 sigma in all 108 convention cells on each footing (weakest +0.79 +- 0.20 dex, 3.96 sigma).
No stellar-mass convention closes it. Closing it would take about 14 times more stellar mass in the Coma UDGs
(M/L_R ~ 18).

**But it is not an orbit-structure effect as such.** The dispersion-supported systems are not robustly above
*ordinary* rotating discs at the same y:
- COMA minus SPARC (S3): +0.32 at the record convention, falling to +0.16 +- 0.10 (1.6 sigma) under a Salpeter IMF with
  radial anisotropy (beta = +0.5). Word: CONVENTION-DRIVEN.
- X-ray ellipticals minus SPARC (S2): +0.21 to +0.33 at 1.6-2.5 sigma, and +0.09 +- 0.14 when their IMF is heavier
  than the discs'. Word: CONVENTION-DRIVEN.

By the frozen reading, the split is carried by the low-density rotators sitting low (CLU1 clue 1). It is not carried by
dispersion support lifting systems above the law. A single rotation-support term does not fit the families
(rms 0.34 dex).

Opened on Carl's words in chat 2026-12-09, "Yes, start it". Criteria `FROZEN_CRITERIA.md` were committed alone first
(origin cfe7231369). **Information only: adopts nothing, changes no gate word (record 10 / 5 / 2).** kappa = 1/2 and
5.41 FITTED. Footings never pooled. No web fetch. Departures D1-D6 are in `DEPARTURES.md`.

Files:
- `orb1.py` -> `orb1.out`, `orb1.json`
- `orb1_MUTATE.out` / `.json`
- `orb1_lean.py` -> `ORB1.lean` (exit 0) and `ORB1_MUTATE.lean` (exit 1)

## 1. What was varied (each applied to every family alike)

Stellar mass:
- **M0** record.
- **M1** Salpeter everywhere (x1.543, Humphrey's own Kroupa/Salpeter ratio).
- **M2** Chabrier (x0.924).
- **M3** population synthesis everywhere:
  - Bell g-r on RAW10's single DR10 chain for 91 HUDs and AGC 114905;
  - 0.5 L[3.6] for McQuinn;
  - Upsilon[3.6] 0.5 / 0.7 for SPARC;
  - the published SSP M/L for Coma;
  - Kroupa SPS for the ellipticals.
- **M3S** M3 with Salpeter.
- **M4** IMF made heavier on the dispersion side only (adverse bracket).

Dispersion estimator for Coma:
- Wolf (record), Walker, Errani;
- spherical Jeans in form B's field with beta -0.5 / 0 / +0.5.

Hydrostatic bias for the ellipticals: b = 0 / 0.1 / 0.2.

Rotators are always V^2/R at the measured radius.

## 2. The split per convention (canonical; alt within 0.01 dex except the medians, shown after the slash)

Value at the Wolf estimator and b = 0, with the bootstrap SD and 95 % CI. The range is over all estimator and b cells
of that row.

| stellar mass | S1: COMA minus low-density rotators, matched y | S1 range (min sigma) | S3: COMA minus SPARC, matched y | S3 range (min sigma) | S2: ellipticals minus SPARC | S_fam (unmatched) | medians COMA / HUD / ellipticals, canonical (alt) |
|---|---|---|---|---|---|---|---|
| M0 record | **+0.82 +- 0.13** [+0.64, +1.17] | +0.72..+0.91 (4.1) | +0.32 +- 0.09 | +0.22..+0.35 (2.2) | +0.24 +- 0.13 | +0.70 +- 0.08 | +0.315 / -0.507 / +0.216 (+0.275 / -0.545 / +0.194) |
| M1 Salpeter | +0.73 +- 0.10 [+0.55, +0.97] | +0.62..+0.75 (5.5) | +0.26 +- 0.09 | **+0.16**..+0.29 (**1.6**) | +0.21 +- 0.13 | +0.60 +- 0.08 | +0.216 / -0.521 / +0.072 |
| M2 Chabrier | +0.83 +- 0.14 | +0.72..+0.85 (4.0) | +0.34 +- 0.09 | +0.23..+0.36 (2.3) | +0.24 +- 0.13 | +0.71 +- 0.08 | +0.333 / -0.504 / +0.241 |
| **M3 pop-synth** | **+0.82 +- 0.13** [+0.66, +1.14] | +0.71..+0.94 (4.1) | +0.32 +- 0.09 | +0.22..+0.35 (2.2) | +0.24 +- 0.13 | +0.70 +- 0.08 | +0.315 / -0.507 / +0.216 |
| M3S pop-synth, Salpeter | +0.73 +- 0.11 | +0.63..+0.75 (5.4) | +0.26 +- 0.09 | **+0.16**..+0.29 (**1.6**) | +0.21 +- 0.13 | +0.61 +- 0.08 | +0.216 / -0.523 / +0.072 |
| M4 adverse IMF | +0.69 +- 0.10 | +0.59..+0.73 (5.6) | +0.27 +- 0.09 | +0.16..+0.29 (1.7) | **+0.09 +- 0.14** | +0.57 +- 0.08 | +0.216 / -0.507 / +0.072 |

Coma estimator, under M3 (canonical; the COMA median, then S1 and S3):

| estimator | COMA median | S1 | S3 |
|---|---|---|---|
| Wolf | +0.315 | +0.82 +- 0.13 | +0.32 +- 0.09 |
| Walker | +0.323 | +0.94 +- 0.13 | +0.33 +- 0.10 |
| Errani | +0.312 | +0.82 +- 0.20 | +0.32 +- 0.10 |
| Jeans beta -0.5 | +0.340 | +0.84 +- 0.14 | +0.35 +- 0.10 |
| Jeans beta 0 | +0.287 | +0.79 +- 0.13 | +0.29 +- 0.10 |
| Jeans beta +0.5 | +0.213 | +0.71 +- 0.14 | +0.22 +- 0.10 |

The estimator and anisotropy move COMA by at most 0.13 dex. The IMF moves it by 0.10.

Stellar mass hardly moves the rotators. The HUD median shifts by 0.016 at most, because gas dominates their baryons.
The colour masses of M3 change nothing at three decimals.

The orientation stress test is printed beside and is not part of the word. It uses ORI1's family-level HUD readings:
- about 50 % of HUDs HI-aligned: S1 +0.77 (6.3 sigma);
- all HUDs HI-aligned: S1 +0.67 (5.7 / 5.4 sigma).

| footing | S1 word (cells > 2 sigma) | S3 | S2 | S_fam |
|---|---|---|---|---|
| canonical | **SURVIVES (108 / 108)** | CONVENTION-DRIVEN (99 / 108) | CONVENTION-DRIVEN (53 / 108) | SURVIVES (108 / 108) |
| alt | **SURVIVES (108 / 108)** | CONVENTION-DRIVEN (99 / 108) | CONVENTION-DRIVEN (55 / 108) | SURVIVES (108 / 108) |

## 3. The within-family hints (Holm over 6 per footing)

| test | canonical rho (p) | alt rho (p) | word |
|---|---|---|---|
| W1a SPARC, grader Upsilon: residual vs M_b, at fixed y | -0.287 (1.2e-4) | -0.238 (1.6e-3) | SIGNIFICANT |
| W1b SPARC, fixed SPS Upsilon 0.5 / 0.7 | +0.063 (0.41) | +0.065 (0.39) | NOISE |
| W2a SPARC bulge share at fixed y, grader Upsilon | +0.015 (0.85) | -0.037 (0.63) | NOISE |
| W2b bulge share, fixed Upsilon | +0.049 (0.52) | +0.058 (0.45) | NOISE |
| W3a HUD: residual vs inclination, at fixed y | -0.304 (3.5e-3) | -0.304 (3.6e-3) | SIGNIFICANT (Holm over 6; CLU1's SUGGESTIVE was over 34) |
| W3b HUD, colour stellar masses | -0.276 (8.5e-3) | -0.276 (8.5e-3) | SIGNIFICANT |

What these say:
- **SPARC mass trend: M/L-fit convention.** It disappears at a fixed population-synthesis Upsilon. It does not share
  the split's cause.
- **Bulge share, an orbit-structure proxy not built from g_obs: nothing.** Inside SPARC, more dispersion-supported
  galaxies do not sit higher at fixed y.
- **HUD inclination trend: unchanged by M/L.** It cannot be separated from orbit structure with committed data: q mixes
  thickness and inclination, and a HUD V/sigma would be built from g_obs. Its size and sign point to projection
  (ORI1).

## 4. Section 5 (run because S1 SURVIVES): the simplest phenomenology, frozen

The fit uses one point per family under M3 / Wolf / b = 0. F_rot = V_rot^2 / (V_rot^2 + 3 sigma^2).

| family | F_rot | median | fit |
|---|---|---|---|
| SPARC-R5 | 0.98 | -0.003 | -0.513 |
| HUD | 0.90 | -0.507 | -0.457 |
| FRIDA | 0.91 | -0.356 | -0.467 |
| AGC 114905 | 0.74 | -0.973 | -0.359 |
| TDG | 0.49 | -0.629 | -0.196 |
| MCQ | 0.76 | -0.239 | -0.369 |
| COMA | 0 | +0.315 | +0.125 |
| G10d | 0.1 (assumed) | +0.216 | +0.060 |

- Fit: **residual = +0.125 - 0.650 F_rot** (alt: +0.094 - 0.657 F_rot).
- rms **0.34 dex**, so a single F_rot term does **NOT** describe the families. SPARC discs and HUDs both rotate
  (F_rot 0.98 vs 0.90) yet sit 0.5 dex apart; the tidal dwarfs have the least rotation support of the rotators and sit
  lowest. A second variable (surface density / gas, CLU1 clue 1) is needed.
- Frozen prediction, for the record only:
  - dSphs and globulars: +0.13 / +0.09;
  - S0 discs (F_rot 0.5-0.8): -0.20 to -0.39 / -0.23 to -0.43.
- The globular and dSph numbers already on the record are not blind and already disagree in sign among themselves:
  - Pal 4 -0.29, NGC 2419 -0.11 and Pal 14 -0.17 sit low;
  - the classical dSphs sit +0.28 / +0.24 (KSD1, form B with own clocks).
- S0s are the clean test. A blind S0 sample sitting near 0 at matched y would say again that rotation support is not
  the variable.

## 5. Controls

| control | result | as frozen |
|---|---|---|
| K0 CLU1 family medians, both footings | all 8 families equal to <= 1e-9; CSV to 4 decimals; SPARC-R5 recompute 9e-16; QX18 recompute 5e-7 | **FAILS** only on the Wolf identity line: 0.0163 dex vs 0.01 (table rounding, D3) |
| K1 planted split | +0.40 recovered as +0.48 (4.1 sigma, within 0.10); planted 0 -> +0.08 (0.7 sigma) | pass |
| K2 family-label null (one point per family, 28 pairs) | COMA + G10d is the top pair: exact p = 1/28 = 0.036, both footings | pass |
| K2b within-family shuffled null | 10 / 200 canonical, 13 / 200 alt (1,000 more: 43 and 44 / 1000, nominal 50) | alt **FAILS** at the nominal-rate threshold (D4) |
| K3 Jeans solver | Plummer aperture sigma 3.5e-5; virial identity at beta 0 / +-0.5 <= 1.6e-4; Wolf in a flat field 1.000 | Wolf on a self-gravitating Plummer 0.769 **FAILS** as frozen (D2; first-run analytic-formula bug D1) |
| MUTATE (COMA signs flipped) | K0 COMA fails on both footings; S1 turns CONVENTION-DRIVEN | bites |
| Lean | ORB1.lean exit 0 (108 cells per footing, pass counts, S1 word, Holm 2 of 6, K2 1/28); false twin exit 1 | pass |

The run of record exits 1 because of the three as-frozen control lines. Each is a test-design or tolerance issue
(DEPARTURES D2-D4), not a fault in the split numbers. The split numbers rest on K0's exact medians, K1, K2, K3's
solver checks and MUTATE, all of which pass.

## 6. By-hand guess against outcome

- S1 SURVIVES, ~0.7-0.8 dex at 3-4 sigma: right. It came out at 4-8 sigma; the weakest cell is 3.96.
- M/L cannot close it: right. Closing needs Coma x14.
- S2 does not survive Salpeter: right in substance. It never passes 2 sigma cleanly, and closes under M4.
- S3 ~+0.3 SURVIVES or UNDECIDED: it came out **CONVENTION-DRIVEN**, at +0.16 under Salpeter with radial orbits.
- K2 p = 1/28: right.
- W1a SIGNIFICANT, W1b NOISE, W2 NOISE: right.
- W3a = W3b: right, but SIGNIFICANT rather than SUGGESTIVE (Holm over 6, not 34).
- A single F_rot term fails: right (rms 0.34).

## 7. What this means for the theory

- CLU1's ~0.8 dex split is real data, not a mass-to-light bookkeeping artefact. Under every common convention tried,
  low-density rotators sit 0.6-0.9 dex below Coma's dispersion-supported UDGs at the same y.
- But the dispersion-supported systems sit only 0.1-0.35 dex above ordinary SPARC discs, and that excess closes within
  the IMF and anisotropy brackets.
- So "the boost depends on orbit structure" is not what the data ask for. The variable that separates the families is
  the one CLU1 ranked first: low surface density with gas-rich rotation sits low.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
