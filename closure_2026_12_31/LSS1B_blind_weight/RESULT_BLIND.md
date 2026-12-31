# LSS1B: the weight of 26 small satellites, second program, written blind

**Computed.** The line-of-sight spread of star speeds inside the projected half-light radius Rh, from the isotropic Jeans equation, for 26 satellites and three bodies (L, S, F), plus body L with Plummer stars. The program was written from a written brief only, without sight of the first program or its numbers. Full table: `blind_weight.out`.

| body | G = median log10(measured / predicted) | off by 3 or more |
|---|---|---|
| L (cold charge ends at the edge) | +0.9337 | 19 of 26 |
| S (cold charge up to 13.07 Ms) | +0.3048 | 11 of 26 |
| F (cold charge without end) | +0.1073 | 3 of 26 |
| L with Plummer stars | +1.0826 | 20 of 26 |

Every G is positive: the predicted spreads are too small, for body L by a factor of about 8.6 in the median.

- Body L has no cold charge in 11 of 26: aquarius_2, bootes_1, eridanus_4, hercules_1, leo_4, reticulum_2, segue_1, tucana_2, tucana_4, ursa_major_1, ursa_major_2. With Plummer stars, 22 of 26.
- Cold charge to at least 0.5 Rh and at least the stellar mass inside 4/3 Rh: carina_1, draco_1, fornax_1, leo_1, leo_2, sculptor_1.
- Body L in km/s, predicted (measured): draco_1 4.07 (9.6), fornax_1 13.21 (12.1), segue_1 0.13 (4.0), ursa_minor_1 3.18 (8.9).

**Checks.** All PASS. Hernquist alone against brute-force projection: -0.03 per cent. The law is met to 2.3e-13. In SI, segue_1's central pull is 4.55e-13 m/s^2 against an edge of 6.43e-13, so no cold charge. For draco_1 the measured spread asks for 2.20e7 Msun inside 4/3 Rh and body L has 3.36e6, 0.153 of it. PASS on that last line means the SI and program masses agree, not that the body meets the measurement.

**Assumed where the brief was silent.**
1. "Light-weighted mean" is taken of the squared spread, then the root. Averaging the spread itself gives G / N3 of +0.949 / 19 (L), +0.308 / 12 (S), +0.116 / 3 (F).
2. The factor (60/61)^2 is kept in the stars' pull everywhere, so the central pull is G Ms/a^2 times 1.0336. This decides carina_2, whose cold charge ends at only 0.0007 Rh. Without the factor, 12 satellites have none, and G / N3 are +0.961 / 20 (L), +0.305 / 11 (S), +0.108 / 4 (F).
3. Plummer stars are followed to 3000 Rh.
4. The measured error is used as listed; Rh, spread and stellar mass carry no further error.

Three satellites sit on the line of 3 for body L: aquarius_2 (2.9995, not counted), tucana_4 (2.986, not counted), willman_1 (3.007, counted). N3 for L is therefore firm only to about one or two.

The variants in points 1 and 2 were run by a scratch script that swaps those lines of `blind_weight.py`; they are not in `blind_weight.out`.

LSS1B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
