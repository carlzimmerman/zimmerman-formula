# RHC1 RESULT (2026-12-09): resolved HI kinematics of the HUDs with one 3-D forward model

**Verdict, plain words: the deficit is not a single-dish artefact. Fitted from their own resolved cubes, the HUDs sit
deeper below the law, not closer to it. The frozen word is still NOT EVALUABLE on both footings, because no version of
the forward model passes every control.**

Frozen FM v1 fits Carl's Gault+2021 cubes (9 of 11 pass quality):
- **Median Delta:** -0.79 / -0.83 (canonical / alt).
- **Against the single-dish rows:** on the 7 galaxies that also have a RAW10 row, the resolved fit reads -0.78 / -0.82,
  against -0.55 / -0.59 from single-dish widths. The paired shift is -0.28 dex, the wrong direction for an artefact.
- **Mock bias:** law-obeying mocks with the same set-up read -0.11, so even allowing for it the median is about -0.68.
- **Tilt needed:** to reach -0.10, a galaxy would need a tilt of 6-28 deg. The fitted tilts are 24-85 deg.
- **LCDM like for like:** FAILS LOW in all 8 combinations (-0.63 to -0.83).
- **Correlates:** the deficit does not detectably track stellar surface density at fixed mass, gas fraction, colour or
  dispersion (all |rho| <= 0.48, p >= 0.24, n 8-9).

Had the controls passed, the frozen lines would read **STANDS**. They did not:
- K2 (SPARC dwarfs) fails under every FM version.
- K1 fails by its letter with the Gault templates.

Adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled. Cold dark energy is a
gravitating field component, never a particle.

Criteria: FROZEN_CRITERIA.md (5dd075dfbd, committed alone before any download) + AVAILABILITY.md. Departures:
DEPARTURES.md (D-pre.1/2, D0-D3; D4 committed alone, 0504921ebb, before any Gault HUD cube was fitted; D5 says openly
that v1 was run on the HUDs after v4 failed). Run: `rhc1_run.py huds` (v1), `huds V4`, `k0`, `k1`, `k1g`, `k2`
(+ `V2`, `V3`, `V4`), then `rhc1_final2.py`. Peak RSS 2.3 GB.

## Words (frozen section 6)

| footing | n_C | median Delta (v1) | paired shift vs RAW10 (n 7) | controls | word | lines without controls |
|---|---|---|---|---|---|---|
| canonical | 9 | **-0.788** | **-0.278** | K2 FAIL (all versions), K1 FAIL (Gault templates) | **NOT EVALUABLE** | STANDS |
| alt | 9 | **-0.827** | **-0.281** | same | **NOT EVALUABLE** | STANDS |

`RHC1.lean` (exit 0): both words, the STANDS reading if the controls had passed, both medians below -0.10, K2 over its
lines (v1 and v4), MUTATE.

## Data

- **Carl's own browser download** of Gault+2021 "HI data cubes" (HIimages.tar.gz, 170,950,807 B, sha256 8a8ad6ab...).
  It holds 11 reduced VLA cubes: 3 arcsec pixels, 15-18 arcsec beams, 3.9 km/s channels.
- **AGC 114905** has two cubes, both reported. Gault's cube gives -0.863 / -0.901; the record's C+D cube (K0) gives
  -0.700 / -0.738. The median with the C+D cube in its place is -0.776 / -0.815.
- **AGC 242019** (Shi+2021 ring table, class T): -0.354 / -0.392, as information.
- **SPARC controls:** LITTLE THINGS DDO 154, DDO 168, DDO 87. Downloads total 1.5 GB, with no raw visibilities.
  Hashes are in MANIFEST.sha256.

## The resolved HUDs (frozen FM v1; full table `rhc1_table.csv`)

| galaxy | i (FM) | R_last kpc | Delta can / alt | bare Newton | i needed for -0.10 | RAW10 single-dish |
|---|---|---|---|---|---|---|
| AGC 114905 (Gault) | 35.7 +- 5.7 | 13.8 | -0.863 / -0.901 | -0.042 | 14.0 | - |
| AGC 122966 | 24.4 +- 8.0 | 14.6 | -0.846 / -0.884 | +0.009 | 10.1 | - |
| AGC 219533 | 39.5 +- 6.5 | 24.3 | -0.776 / -0.815 | +0.201 | 17.0 | -0.482 |
| AGC 229110 | 39.9 +- 4.2 | 17.1 | -0.574 / -0.613 | +0.401 | 21.8 | -0.549 |
| AGC 238764 | 85.0 +- 3.4 | 40.8 | -0.769 / -0.809 | +0.647 | 27.5 | -0.490 |
| AGC 248937 | 31.8 +- 8.7 | 18.2 | -1.442 / -1.480 | -0.595 | 6.5 | -0.802 |
| AGC 248945 | 56.2 +- 3.9 | 18.5 | -0.788 / -0.827 | +0.253 | 22.1 | -0.158 |
| AGC 334315 | 31.4 +- 4.2 | 18.2 | -0.683 / -0.721 | +0.140 | 15.4 | -0.586 |
| AGC 749290 | 48.3 +- 8.2 | 20.7 | -0.955 / -0.995 | +0.076 | 16.2 | -0.754 |
| AGC 748738 | quality FAIL (model / mask flux 3.36) | | | | | -0.882 |
| AGC 749251 | quality FAIL (model / mask flux 2.03) | | -0.020 (not used) | | | -0.183 |

- The bare-Newton median is +0.14: the HUDs sit close to Newtonian gravity from their baryons alone.
- Some fits still zig-zag between half-beam nodes, for example AGC 334315 and AGC 219533's outer nodes. That is the v1
  defect K2 exposed, and the per-galaxy Delta averages over the outer nodes.

## LCDM like for like (LCU1 as LAW2, the same 9 rows, FM baryons)

| combination | R1+NFW | R1+DC14 | R2+NFW | R2+DC14 | R3+NFW | R3+DC14 | R4+NFW | R4+DC14 |
|---|---|---|---|---|---|---|---|---|
| median | -0.755 | -0.719 | -0.677 | -0.631 | -0.686 | -0.653 | -0.828 | -0.777 |
| word | FAILS LOW | FAILS LOW | FAILS LOW | FAILS LOW | FAILS LOW | FAILS LOW | FAILS LOW | FAILS LOW |

G10c stays a SHARED FAIL on resolved data.

## Correlates (v1, n 9; colour n 8; 10,000 permutations)

| variable | rho (canonical = alt) | p |
|---|---|---|
| stellar surface density at fixed M_b | -0.30 | 0.42 |
| gas fraction | +0.38 | 0.31 |
| g - r | -0.48 | 0.24 |
| FM dispersion | +0.30 | 0.44 |

None is detected. With n = 9, only strong trends would show.

## Controls (all versions)

| control | FM v1 (frozen) | FM v4 (D4) |
|---|---|---|
| K0 AGC 114905 C+D vs RAW_CUBE (window -0.837 +- 0.20) | PASS (i 23.5, row -0.701) | FAIL (i 20, row -0.488) |
| K1 30 mocks, AGC 114905 template | PASS -0.037 +- 0.041 | - |
| K1 30 mocks, Gault templates (the frozen set-up) | FAIL by letter: NaN mocks; 17 of 30 fail quality; the 13 passing read **-0.109 +- 0.043** | - |
| K2 SPARC (median <= 0.05, each <= 0.10) | FAIL 0.059 (DDO 168 0.136, DDO 87 0.186) | FAIL 0.046 (DDO 87 0.109) |
| MUTATE a0 x 10 | HUD median moves -0.49: not void | - |
| HUD fits themselves | 9 / 11 pass quality | 6 / 11 at the tilt bound or with a velocity node at 0 / > 300 km/s: not usable |

What K2 taught (D4):
- With the right tilt, the kinematic fit recovers SPARC to 0.03 dex: local normalisation, nodes one beam apart, the
  geometry held at Iorio+2017's values.
- At HUD-like resolution, neither the moment-0 shape nor the kinematics recovers a tilt to better than 10-15 deg. On the
  SPARC controls the error runs LOW in i, which means high V and a Delta pushed toward the law.
- On law-obeying mocks the bias runs the other way (-0.11).
- Neither bias is near the 0.7 dex gap between the HUDs and the -0.10 line.

## Two readings, at equal strength

**Law reading.**
- No control passes cleanly, so the record cannot certify any resolved number.
- Tilts of 2-beam discs are uncertain by 10-15 deg.
- Some outer nodes zig-zag.
- Each HUD's distance is a flow distance, and the stellar masses use one M/L.

**Data reading.**
- Every resolved method and cube gives a deep deficit. The only number near the line is the one fit that fails quality.
- The paired shift against single-dish widths is -0.28: resolving the discs makes the problem worse, not better.
- Matching the law would need tilts of 6-28 deg, well below the fitted 24-85 deg and MP2020's published HI
  tilts (33-66 deg).
- The mock bias (-0.11) and the SPARC tilt bias (toward the law) are each a few tenths at most.
- LCDM fails the same rows.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
