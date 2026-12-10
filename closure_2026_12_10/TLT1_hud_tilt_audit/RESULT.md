# TLT1 RESULT (2026-12-10): is disc inclination the last systematic in G10c?

**Verdict, plain words: these cubes cannot settle it. At the Gault+2021 resolution (2-3 beams across each disc) no
method measures the HUD tilts well enough. In law-obeying mocks, the outer HI shape of a disc planted at 10 deg looks
like one at 40-50 deg. The kinematic fit overestimates low tilts by 5-36 deg. The two outside tilt sources (optical and
Gault's published values) leave the deficit where it was, at -0.80. Tilt is still the one systematic that could erase
G10c: 6 of 9 law-required tilts are allowed by the HI shape. But nothing here shows that it does, and a low tilt would
rescue LCDM just as much.**

The word is **NOT EVALUABLE / NOT EVALUABLE**: no method passes all of its controls. If every method were treated as
qualified, the lines would read TILT EXPLAINS PART, with the largest lift +0.49 dex. That lift comes from calibrated
tilts sitting at the 10-degree floor of flat calibration curves, so it is not a measurement.

Criteria: FROZEN_CRITERIA.md (43a1b8bf17, committed alone before any code or number). Departures D1-D4 in
DEPARTURES.md. Run: `tlt1_run.py data`, `k2`, `mocks` (433 mocks), then `tlt1_final.py`. `TLT1.lean` exit 0.
Information only: adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled. Cold dark
energy is a gravitating field component.

## Medians on RHC1's 9 rows (Delta by V-rescale of RHC1's frozen v1 fits)

| method | n | median Delta can / alt | shift vs RHC1 | qualified? | LCDM like for like (8 combos) |
|---|---|---|---|---|---|
| RHC1 v1 (K0) | 9 | -0.788 / -0.827 | 0 | - | -0.83 to -0.63, FAILS LOW |
| (a) HI isophote, mock-calibrated, q0 0.3 | 9 | **-0.519 / -0.557** | +0.27 | no: K1 fails by 4 NaN mocks; M2 hides the deficit (-0.32) | -0.54 to -0.24 |
| (b) kinematic only, mock-calibrated | 9 | **-0.293 / -0.333** | +0.49 | no: K1 FAIL (+15.7 deg, -0.26 dex); 5/9 agree with (a) | -0.28 to -0.14, FITS |
| (c) optical DR10 q, q0 0.3 | 8 | -0.811 / -0.849 | -0.02 | no: 3/8 agree with (a) | -0.84 to -0.64, FAILS LOW |
| (d) Gault Table 3, q0 0.1 | 9 | -0.803 / -0.842 | -0.02 | no: 4/9 agree with (a) | -0.85 to -0.65, FAILS LOW |
| info: (b) raw, uncorrected | 9 | -0.633 / -0.672 | | | |
| info: (a) uncalibrated | 9 | -0.907 / -0.945 | | | |
| info: Gault q0 0.4 / MP kinematic (n 6) | | -0.883 / -0.845 (can) | | | |

No method reaches -0.10. The methods that lift the median are the ones the mocks say cannot see low tilts.
Whatever tilt lifts form B's rows lifts LCDM's too: under (b), LCDM even FITS. Tilt does not separate the two theories.

## Per galaxy (deg)

| galaxy | v1 | (a) cal [raw] | (b) cal [raw] | (c) optical | (d) Gault | i_req can | i_req allowed by HI shape? |
|---|---|---|---|---|---|---|---|
| AGC 114905 | 35.7 | 10.5 floor [30.7] | 45.3 [47.1] | 33.9 +- 21 | 26 +- 19 | 14.0 | yes |
| AGC 122966 | 24.4 | 17.7 +- 13 [34.0] | 10.0 floor [12.6] | - | 39 +- 15 | 10.1 | yes |
| AGC 219533 | 39.5 | 52.5 +- 13 [55.2] | 13.9 +- 13 [32.7] | 58.2 +- 16 | 41 +- 12 | 17.0 | **no** |
| AGC 229110 | 39.9 | 10.5 floor [42.2] | 10.0 floor [10.6] | 47.2 +- 8 | 54 +- 15 | 21.8 | yes |
| AGC 238764 | 85.0 | 10.5 floor [52.4] | 47.9 +- 15 [65.8] | 34.8 +- 12 | 48 +- 23 | 27.5 | yes |
| AGC 248937 | 31.8 | 10.5 floor [36.0] | 10.0 floor [10.0] | 48.4 +- 16 | 44 +- 13 | 6.5 | **no** (marginal: 7.7-13.4) |
| AGC 248945 | 56.2 | 10.5 floor [38.5] | 28.1 +- 16 [55.6] | 38.5 +- 9 | 41 +- 20 | 22.1 | yes |
| AGC 334315 | 31.4 | 38.9 +- 7 [42.4] | 28.6 +- 7 [30.9] | 36.4 +- 11 | 41 +- 8 | 15.4 | **no** |
| AGC 749290 | 48.3 | 50.2 +- 35 [53.1] | 10.0 floor [24.3] | 53.2 +- 7 | 44 +- 17 | 16.2 | yes |
| AGC 748738 (info) | 44.2 | 58.6 +- 10 | 10.0 floor | 44.0 +- 14 | 41 +- 14 | - | - |
| AGC 749251 (info) | 36.5 | 22.1 +- 16 | 70.0 ceiling | 26.6 +- 10 | 36 +- 23 | - | - |

- **Agreement:** the per-galaxy spread across methods is 12-44 deg. The chi^2 test passes on 7 of 9 rows, but only
  because the errors are large. AGC 229110 and 248937 disagree at 95 %. Only AGC 334315 is tight: all four methods read
  29-41 deg, and its law-required 15 deg is excluded.
- **i_req:** on 8 / 9 galaxies some method lies within its own 1 sigma of i_req. The HI shape allows i_req on 6 / 9
  and forbids it on 219533, 334315 and, marginally, 248937. The allowed cases rest on wide or floor-pinned intervals,
  not on a measured round disc.

## Mock calibration (35 law mocks per cube, truncated-disc truth)

- **(b) kinematic:** below 30 deg it overestimates i by +5 (AGC 334315) to +36 deg (AGC 229110), averaged per galaxy.
  On 8 of 11 cubes the mean recovered i is not monotone in the true i, and the sd reaches 27 deg.
- **(a) HI shape:** the mean axis ratio at a true 10 deg is 0.63-0.90, against 0.985 for a thin disc. For 229110,
  238764, 248937, 248945 and 749290 the curve is flat from 10 to 60 deg. So an observed q of 0.65-0.83 is consistent
  with ANY low tilt, and the inversion lands on the 10-degree floor. That floor is the lower edge of an unconstrained
  range, not a reading.
- Only AGC 334315, 219533, 114905 and 122966 have usable curves.

## Controls

- **K0 PASS:** -0.7879 / -0.8271, and i_req matches RHC1's i_10 to 0.000 deg.
- **K1** (36 law mocks at i_true 12-28; 4 v1 fits fail with NaN Delta at a fitted i of 76-85 deg, counted as failures
  by the letter):
  - (a): mean(Delta - oracle) -0.028, mean(i - i_true) +4.8 deg, mean Delta -0.051. It passes every number, but FAILS
    by the letter because of the 4 NaN mocks. It recovers low tilts on average only because the flat curves send
    everything to the floor.
  - (b): FAIL (-0.263 dex, +15.7 deg).
  - RHC1's v1 as run: mean Delta -0.597 on law mocks at low tilt, overestimating i by +20 deg. That is RHC1's -0.11
    bias, much larger at low tilt.
- **MUTATE:**
  - M1 (a0 x 10): every median moves -0.48, so the test is not void.
  - M2 (12 mocks planted -0.60): (b) reads -0.417, a PASS. (a) reads -0.320, a FAIL: the floor-mapping half-hides a
    real deficit. That makes (a)'s lift partly an artefact by construction.
- **K2** (RHC1's SPARC control):
  - (i) Reproduced: 0.059.
  - (ii) With the tilt and PA held at Iorio+2017 it still FAILS: 0.110, worst DDO 168 at 0.152 (flux-quality flag).
    DDO 87 improves (0.186 -> 0.151; signed +0.116 -> +0.055) and DDO 168's sign error vanishes (-0.136 -> -0.025),
    but the scatter stays. **Tilt is part of what fails K2, not all of it.**
  - (iii) On the SPARC cubes the raw methods miss Iorio's tilts by -7 to +11 deg ((a)) and by -7 to +5 deg ((b)).

## DeepSeek's AGC 748816 clue

- **The arithmetic is REPRODUCED:** optical 63.23 deg -> -0.649 / -0.686; at 29 deg -> -0.119 / -0.156; share 0.82.
- **Per galaxy**, the same pattern (HI tilt far below optical, removing >= 50 % of the deficit) appears:
  - (a): 5 / 8 (114905, 229110, 238764, 248937, 248945), every one a floor value.
  - (b): 4 / 8 (219533, 229110, 248937, 749290), three of them floor values.
  - Gault's published tilts: 0 / 8.
- So the pattern recurs only where the measurement is unconstrained. Where the tilt is measured (334315) or published
  (Gault), it does not.
- AGC 114905's record C+D cube reads 28.3 (shape, raw) and 30.3 +- 1.3 (kinematic, raw), close to RAW_CUBE's 25 +- 4.
  Its law-required tilt is 14 deg.

## Two readings, at equal strength

**Law reading.**
- At this resolution nothing excludes tilts of 10-25 deg on 6 of 9 discs.
- The mocks show a strong low-tilt overestimate: +20 deg in RHC1's own v1 on law mocks, reading -0.60 at the true
  low tilts.
- Calibrated HI tilts lift the median to -0.29 / -0.52.
- AGC 748816's 29 deg MALS tilt is the one high-resolution datum, and it sits near the line.

**Data reading.**
- The independent tilts (optical; Gault's q0 0.1 and 0.4; MP's kinematic) all leave the median at -0.80 to -0.88.
- The lifts come only from calibrations that cannot tell 10 deg from 50 deg.
- The best-measured disc (AGC 334315) excludes its required tilt.
- A low-tilt rescue would rescue LCDM equally, so G10c would stay a shared result either way.

What would decide it: tilts measured at >= 5 beams across. That means higher-resolution HI (the HI105 / MeerKAT plan),
or stellar or Halpha kinematic position angles and tilts. Re-fitting these cubes will not do it.
