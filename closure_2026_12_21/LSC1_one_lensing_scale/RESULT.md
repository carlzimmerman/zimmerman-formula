# LSC1 result: one lensing scale does not close the clusters

Criteria: `FROZEN_CRITERIA.md` (a272e0bb4e, committed alone before any script). kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled; they
agree on the cluster path to 0.001 in Z. Information only: this lane changes no gate word and adopts nothing. Not blind (disclosed in the criteria).

| part | question | word |
|---|---|---|
| A | is HSC above KiDS on eRASS1 clusters, by our own measurement? | **NO VERDICT [FRAGILE]**: +0.073 +- 0.037 dex (1.97 sigma, line 2) |
| B | does pointed lensing sit below survey lensing on heavy clusters? | **NO VERDICT**: -0.058 +- 0.037 dex |
| C | does form B pass every sample on one scale? | **DOES NOT CLOSE: KiDS, HSC, XXL, eFEDS [FRAGILE]** |
| D | does any physical function of the baryons pass on one scale? | **STILL NONE**: smallest possible largest score 2.66 (line 2) |

## 1. The KiDS stacks needed a correction, and it works against form B
The record's cluster stacks use each galaxy's point redshift and one shear bias. The KiDS team's own calibrated redshift distributions and shear biases
raise the KiDS-Legacy signal by 5 to 8 % at cluster redshifts 0.2 to 0.4 (median 5.6 %).

| outer heavy key, G-OUT-M3 (h 0.672 / 0.686), limit 2 | shear as in the record | calibrated |
|---|---|---|
| the gate card's cell (stars 0.034, A4 gas) | +1.26 / +1.55 | **+1.89 / +2.03** |
| measured stars, catalogue gas | +1.80 / +1.96 | **+2.41 / +2.42** |
| stars 0.034, catalogue gas | +3.66 / +3.38 (MIC1) | +4.17 / +3.76 |

**So G13a's present pass sits on the line once the shear is calibrated**: one of its two cells goes over by 0.03. The gate cell was not in the frozen
list; it is reported because part K bears on it directly. The word is Carl's to set, not this lane's.

## 2. The one correction that seemed to rescue the fit is not a correction
Fitting PSF leakage tile by tile instead of by patch (X7's bracket; M3A1's C4e, "a third of the need"; RTG13 row 6; CSC1's row 6) brings the
calibrated cells to +0.98 / +1.32 (gate card) and +1.54 / +1.75 (measured inputs). It must not be used:
- A leakage cannot know a cluster's mass. This one grows with it (+0.61, +1.16, +2.95 M_sun/pc^2 for the light, middle and heavy thirds, 1.42 to 3 Mpc,
  KiDS-Legacy) and is zero in the cross direction (+0.04 +- 0.40).
- **Injection test** (`lsc1_inject*.out`): a noise-free halo signal is put on the real galaxies around the clusters, then the same tile fit is run on it.
  Whatever the fit "finds" there is the clusters' own shear, taken out.

| 1.42 to 3 Mpc, M_sun/pc^2 | stored per-tile "leakage" | taken from the clusters' own signal | left over |
|---|---|---|---|
| KiDS-1000, light / middle / heavy | +0.75 / +1.12 / +2.15 | +0.76 / +1.21 / +1.69 (7.9, 6.4, 4.8 % of it) | -0.01 +- 0.47 / -0.09 +- 0.45 / +0.46 +- 0.40 |
| KiDS-Legacy, light / middle / heavy | +0.61 / +1.16 / +2.95 | +0.79 / +1.25 / +1.87 (8.9, 6.9, 5.4 %) | -0.18 +- 0.55 / -0.09 +- 0.40 / +1.08 +- 0.33 |

- **On KiDS-1000, the catalogue X7, M3A1 and CSC1 used, nothing significant is left.** M3A1's PARTLY "rests on C4e alone", and CSC1's "REACHES THE LINE"
  needs that row (without it CSC1's own O1 table reads STANDS, +2.34 to +2.72). Both words lose their support. They are not edited here.
- On KiDS-Legacy the heavy third keeps +1.08 +- 0.33 that the test does not explain. Even taken as real, the measured-inputs cell stays over the line
  (+2.11 / +2.18); the gate card's cell would read +1.58 / +1.78.
- An earlier, simpler test (template against cross-shear noise, `lsc1_tile.out`) read NOT SHOWN. It only sees noise being absorbed, not smooth signal.

## 3. What one scale does to form B
HSC-shear levels lowered by the published HSC against KiDS difference (+0.212 +- 0.082 relative, 0.0835 +- 0.029 dex; arXiv 2402.08456 v1, Sec. 4.1);
measured stars, catalogue gas. Data over form B, h 0.672:

| sample | as in the record | one scale | score, worse h |
|---|---|---|---|
| pointed lensing (LoCuSS, CCCP, CLASH, SPT) | -0.025 +- 0.010 dex | same | up to -1.75 |
| X-COP | -0.011, rms 0.074 | same | -0.42, +1.48 |
| KiDS heavy clusters, outer | +0.066 +- 0.034 | +0.091 +- 0.034 | +2.42 |
| HSC eRASS1 stack, outer | +0.152 +- 0.028 | +0.068 +- 0.040 | +2.02 |
| HSC groups, eFEDS 2e14 / 5e13 | +0.282 / +0.405 | +0.198 / +0.321 | +2.83 / +2.82 |
| HSC on XXL groups | -0.025 +- 0.046 | -0.108 +- 0.054 | -2.00 |

The worst miss falls from 7.1 to 2.8 sigma, but no choice of inputs in the sweeps brings every sample inside 2.
- **The offset does not say which survey is right.** If HSC is right and KiDS is low, the KiDS heavy key reads about +3.9 sigma and HSC stays at up to 7.1.
  Pointed lensing agrees with KiDS (-0.013 +- 0.048 dex) and sits 0.090 +- 0.044 below HSC, which leans towards KiDS at 2 sigma and no more.
- **KiDS alone is not a strong exclusion**: its three independent mass groups give chi-square 7.6 to 7.8 for 3, p 0.05.
- **The groups contradict each other.** eFEDS and XXL are both weighed with HSC shear, sit at nearly the same baryon mass, and differ by 0.31 +- 0.08 dex
  against form B (3.7 sigma). No shift of the shear scale and no rule tied to the baryons can close that. Leaving XXL out is the only single removal
  that lets a physical function through (1.85 to 1.95).

## 4. Part D
Class C (cold share only adds, never rises with mass) stops at 2.66 and 2.68 in the two layouts, through the real graders. Class A (any shape at all)
opens by the letter at 1.89, with a zigzag between 0 and 2.5 times the record's share inside 0.4 dex of mass; with X-COP's full line 1.98 in one
layout, 2.06 in the other. No mechanism does that. CFF1's "no function" is therefore, on one scale, a statement about physical functions.

## Checks
KA1 PASS (0.00000 dex). KA2 PASS. KA3 NOT RUN (files gone), replaced by KA3b: M3A1's own code on the Legacy inputs FAILS as written (0.024) and PASSES
(0.0000) once a galaxy on a redshift-bin edge goes to KiDS's bin. KA4 PASS (4e-16). KP PASS (4000 mocks, scatter off by 0.21, line 0.30; see D4).
NULL PASS (+0.022 +- 0.042). MUTATE BITES (-0.013 to +0.137). Solutions agree with the real graders to 0.08 or better.

## What this leaves
- Heavy clusters with measured inputs: a 2.4 sigma excess at 1.4 to 3 Mpc in KiDS, nothing inside 1.4 Mpc, agreement with pointed lensing and X-COP.
- Groups: two samples from the same shear survey that disagree with each other.
- To move the gate: a survey-team eRASS1 shear profile on one calibrated scale, and gas for eFEDS and XXL measured the same way.
