# QW23_APERTURE_SCAN — RESULT (2026-12-14)

**Word: APERTURE-ROBUST / APERTURE-ROBUST (canonical / alt).** Criteria `FROZEN_CRITERIA.md`,
committed alone at `c19e43ed03` before any script or number in this folder. K0 PASS (R 500
reproduces QW21 Part A exactly: +0.0655 / 0.0023 / +28.42 / 9,854); K1 PASS (permutation at
1000 kpc: z >= 5 in 0/200, z >= 3 in 0/200); runtime 110 s. Information only: a pointer on the
QW19-22 second-argument lead; adopts nothing; changes no gate word.

## Question

QW21 Part A's finder-independent quiescent-fraction coefficient (fixed 500 kpc aperture,
+-1000 km/s window) named one untested item: "a fixed 500 kpc samples compact and extended
groups differently". Does the coefficient survive a change of the fixed sky-plane aperture?

## The scan (identical code path, aperture radius varied; both footings identical)

| R_ap (kpc) | kept after rule | kept after regime cut | F4 coefficient (dex per SD) | jackknife SE | z | median sigma (km/s) | median N | median rrms (kpc) | s / s_500 |
|---|---|---|---|---|---|---|---|---|---|
| 250 | 2,669 | 2,669 | **+0.0836** | 0.0049 | **+17.15** | 253.5 | 5 | 152 | 1.277 |
| 350 | 5,816 | 5,815 | **+0.0776** | 0.0034 | **+23.00** | 254.6 | 6 | 206 | 1.185 |
| **500 (K0)** | **9,855** | **9,854** | **+0.0655** | **0.0023** | **+28.42** | 262.4 | 6 | 281 | 1.000 |
| 700 | 12,342 | 12,342 | **+0.0551** | 0.0022 | **+25.43** | 269.2 | 7 | 374 | 0.842 |
| 1000 | 13,133 | 13,133 | **+0.0473** | 0.0021 | **+22.71** | 283.4 | 9 | 512 | 0.722 |

Gate G-A (positive and z >= 5 at every R_ap in {350, 700, 1000}): **APERTURE-ROBUST** on both
footings (the footings coincide to the printed digits; the regime cut excludes at most one group
at the new apertures: 5,816 -> 5,815 at 350 kpc, none at the others).

## Reading

- The coefficient is positive and z > 17 at every aperture: the quiescent-fraction lead is not an
  artefact of the 500 kpc choice.
- It falls monotonically with aperture (+0.084 -> +0.047) while the median group sigma rises
  (253 -> 283 km/s) and median N rises (5 -> 9): the expected dilution by field interlopers at
  larger radii. The 500 kpc aperture was **not** the one that maximised the effect — the inner
  aperture gives the largest coefficient.
- Caveats (not tested): the samples differ across apertures (kept 2,669 at 250 kpc vs 13,133 at
  1000 kpc), so the scan is a same-recipe robustness check, not a matched-sample comparison;
  adaptive apertures (scaled to each group's own size) and the anisotropy floor (QW22, 1,643
  groups < 2,000) are untouched.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
