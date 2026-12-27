# K19: two statements of the flagship paper about data, checked. Both have to go

2026-12-26. Rules: [FROZEN_CRITERIA_K19.md](FROZEN_CRITERIA_K19.md), committed alone first. Program [kappa19_data_side.py](kappa19_data_side.py), [output](kappa19_data_side.out), [numbers](kappa19_results.json). One program, no second reader. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled. **The derivation inside TVP uses no data and is not touched.**

## A. "One classical draw of a0 per galaxy is excluded by the scatter of the radial-acceleration relation": **THE EXCLUSION FALLS**, on both footings

The paper set 0.105 dex, what a draw predicts, against 0.056 dex, what is observed. The two are not alike. The 0.056 dex is what is left **after** each galaxy's star masses were fitted to its own rotation curve, and that fit hides a galaxy's own a0.

I gave each of the 175 SPARC galaxies one draw of a0, with no noise at all, and read the result with the record's own grader:

| | canonical | alt |
|---|---|---|
| a draw leaves (middle of 200 skies; 90 per cent range) | 0.034 dex (0.028 to 0.050) | 0.038 dex (0.030 to 0.054) |
| the same with the quoted speed errors | 0.038 | 0.041 |
| observed | 0.0541 | 0.0537 |
| skies in which the draw alone exceeds the observed scatter (190 of 200 needed) | 5 of 200 | 12 of 200 |

- **The fit does hide it.** With the star masses held instead, a draw leaves 0.065 / 0.068 dex, about 1.9 times as much ([sabotage run](kappa19_data_side_MUTATE.out)). Even then the line of 190 skies in 200 is met on alt only (193), not on canonical (184).
- **With every point counted equally** a draw leaves 0.051 / 0.055 dex and the galaxies show 0.151 / 0.157. That does not exclude it either.
- **Measured directly**, a draw means a scatter of log a0 of 0.210 dex from galaxy to galaxy. The paper itself quotes 0.176 dex, left in SPARC after errors in distance, tilt and star mass are allowed for ([SB2](../AGENTS_2026_12_17_KRXIV_HARVEST/SB2_SPARC_replication_2612_25635.md)), and the publication that lane repeats has 0.19 +- 0.03. A draw per galaxy lies 0.7 errors from that.
- This is **no proof that galaxies do draw their own a0**. The size of that scatter hangs on the noise model (0.18 to 0.37 dex), and 47 of the 153 galaxies drop out of the fit. If it is real, it speaks against TVP, against frozen v3s and against every law with one a0 ([TSC1](../../closure_2026_12_17/TSC1_tvp_a0_scatter/TSC1_RESULT.md)). (Corrected later the same day: this point first said that distances, tilts and star masses make the scatter. They are already taken out of it.)

**The baryonic Tully-Fisher check was read wrongly.** A draw predicts 0.052 dex there, half of the 0.103 dex observed. The paper said this "has the same sense". K4's own output says "not decisive", and that is right.

**What stays.** The reason for the quantum reading of TVP-3 is TCV1 alone: the field is one patch over the whole horizon, so a classical field has one random value for all galaxies, not one per galaxy, and hits 1/2 only by chance. That is an argument about the theory, not a measurement.

## B. The measured kappa the paper compares with is superseded

`0.530146 +- 0.037425` joins 0.551 +- 0.043 and 0.465 +- 0.076. The record replaced both on 19 October 2026: both mix two Hubble constants, and the first also holds the star masses of bulges fixed. The combined value in force is [CFG493](../../campaign_fresh_gravity/CFG493_kappa_combined/README.md)'s, of 8 October:

| | canonical | alt |
|---|---|---|
| **measured kappa** | **0.417 +- 0.095** | **0.345 +- 0.078** |
| alpha = 2 kappa | 0.83 +- 0.19 | 0.69 +- 0.16 |
| 1/2 lies above it by | 0.80 errors | 1.63 errors |
| Milgrom's 0.4607 by | 0.44 | 1.27 |
| P-ME's 0.5319 by | 1.07 | 1.91 |
| the swapped dictionary's 0.4244 by | 0.08 | 0.91 |
| kappa = pi (Unruh matching) by | 8.9 | 9.7 |
| of K11's eleven candidates, within 2 errors | 10 | 8 |

- **The sign turns.** Against the old value 1/2 was 0.8 errors too low; against the value in force it is too high, and every rival above 1/2 is higher still. The nearest rival is no longer P-ME but the swapped dictionary, which the old value had put out.
- **The measurement chooses nothing.** Its error is 23 per cent. Telling 1/2 from the nearest rival with d = 3 (0.4855) at 2 sigma needs 1.45 per cent, and from P-ME 3.19 per cent ([K11](K11_FORECAST.md)). Shared calibrations alone leave 9.3 per cent (CFG493), so more galaxies of the same kind do not get there.
- kappa = pi stays excluded, on both footings.

## Where this goes

Version 1.23 of the flagship paper, its next version 1.24 ([10.5281/zenodo.25688914](https://doi.org/10.5281/zenodo.25688914)) and version 1.2 of the short note ([10.5281/zenodo.25675633](https://doi.org/10.5281/zenodo.25675633)). K4, K5, K8, K9 and K11, their outputs and pages stay as run, with a note that points here; where they quote 0.530146 or the exclusion, this page governs.

What was known before the rules were written is listed there. The sample-averaged ratio of 1.353, below K4's own line of 1.5, had been in K4's output since the first day. It was a warning, and the paper printed it without heeding it.
