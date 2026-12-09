# RAW13 RESULT: G13a with the gas rebuilt from raw eRASS1 photons. The frozen word is NOT EVALUABLE on both footings (the X-ray plant recovers the gas level but not the outer slope). The reading the controls support (V1: raw gas, record slope) puts G-OUT-M3 at +1.32 / +1.14 on both footings, under the line Z <= 2.

Written 2026-12-09.
- Criteria and ledger: `FROZEN_CRITERIA.md` and `ASSUMPTIONS_LEDGER.md`, local 048662f407 (origin b8076e4ba3),
  committed alone before any photon was read.
- Code: 4625163745 and 6ed9f71e6a, both before the fit. Departures D1-D4: `DEPARTURES.md`.
- Numbers: `raw13_fit.out` / `.json` (X-ray), `raw13.out` / `.json` (grade), `raw13_k1diag.out`.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is never a particle. Rule 6 and P9 stay ADOPTED.
- **Adopts nothing and changes no gate word. G13a stays FAILS until Carl dates a decision.**

## What was done

G13a's miss is carried by one input: the gas mass of the M3 clusters, eRASS1's catalogue MGAS500 x 10^0.005
(about 27 in Z per dex). This lane rebuilt that input from raw data.

- **Data.** eRASS1 DR1 events in 0.6-2.3 keV, with vignetted exposure maps: 110 sky tiles, 4.5 GB, from the official
  archive.
- **Our own steps.** Masks for DR1 point sources and neighbouring clusters, background from a local annulus, an analytic
  free-free emissivity (Born Gaunt factor) with lines folded into a swept fraction, and the grader's own gas shape.
- **Fit.** A Poisson fit per catalogue tercile, against the catalogue gas inside the catalogue's R500, used as an
  aperture only. No hydrostatic equilibrium, no NFW and no catalogue temperature anywhere.
- **Grading.** Through ZN4's own grader. K0: the driver reproduces ZN4 exactly, |dZ| 0. The shear side (KiDS-1000,
  ZN4's stack) is untouched.

## The gas, from the raw photons (footing-independent)

| | d = lg(raw gas / catalogue MGAS500) | outer slope s |
|---|---|---|
| M1 | +0.186 +- 0.022 | 2.93 +- 0.77 |
| M2 | +0.128 +- 0.009 | 2.53 +- 0.34 |
| **M3 (G13a)** | **+0.116 +- 0.006** (model-light cylinder check +0.091) | 2.33 +- 0.31 (**not recovered by the plant**, D3) |
| X-COP, same route against its own XMM gas (symmetry row) | **d_X +0.010** (5 clusters: -0.050 to +0.028) | n/a |

- The record used +0.005 for M3 (GS4: pointed, X-ray-bright samples, 4 clusters in M3). The raw photons of the 109 M3
  clusters read +0.116 at the catalogue's own radius.
- The same route reads X-COP's deep XMM gas to within +0.01 dex. So the absolute calibration of the route is not what
  lifts M3: calibrated on X-COP (V3), M3's raw gas sits at +0.106.
- 325 of 326 clusters enter the fit. 1eRASS J124500.4+023128 (M1) has no usable background exposure (D1).
- Own X-ray centroids: M3 median offset 37 kpc (84th percentile 85 kpc).

## Grade: G-OUT-M3, Z (f* 0.034: h 0.672 / h 0.686 | f* 0.0615: h 0.672 / h 0.686)

| reading | canonical | alt | word |
|---|---|---|---|
| record (ZN4, +0.005, s 2.777) | +4.41 / +4.07 \| +4.13 / +3.81 | +4.41 / +4.07 \| +4.13 / +3.81 | FAILS |
| **PRIMARY** (raw d per tercile, raw s_M3) | +1.03 / +0.85 \| +0.65 / +0.48 | +1.03 / +0.85 \| +0.65 / +0.48 | **NOT EVALUABLE** (K1 fails on s) |
| **V1** (raw d, record slope 2.777) | **+1.32 / +1.14** \| +0.97 / +0.80 | **+1.32 / +1.14** \| +0.97 / +0.80 | Z <= 2 (informative, D3) |
| V2 (record d, raw s) | +4.26 / +3.93 \| +3.97 / +3.65 | +4.26 / +3.92 \| +3.97 / +3.65 | fails: the slope is not the lever |
| V3 (X-COP-calibrated d, raw s) | +1.35 / +1.16 \| +0.98 / +0.80 | +1.35 / +1.16 \| +0.98 / +0.80 | Z <= 2 |

The footings agree to 0.004 in Z, as in the record.

**X-COP line (symmetry rule).** With X-COP's gas scaled by d_X = +0.010, and by the sweep's extremes (-0.032 /
+0.038), the line keeps PASS on both footings: mean -0.009 / +0.027 / -0.032, rms 0.076-0.081 (line 0.05 / 0.10).
The route that lifts M3 does not break the passing row.

## Does each assumption move Z across 2? (PRIMARY grader, each item alone; canonical, alt within 0.004)

| item | M3 d | Z, f* 0.034, h 0.672 / 0.686 | Z, f* 0.0615 | crosses 2? |
|---|---|---|---|---|
| central | +0.116 | +1.03 / +0.85 | +0.65 / +0.48 | |
| T 2 / 8 keV | +0.168 / +0.104 | -0.81 / -0.90; +1.42 / +1.22 | -1.24 / -1.31; +1.05 / +0.86 | no |
| **lines + free-bound f_nf 0.45** | **+0.074** | **+2.35 / +2.11** | **+2.01 / +1.78** | **yes (only item)** |
| f_nf 0.05 | +0.144 | +0.07 / -0.06 | -0.34 / -0.45 | no |
| hostile f_nf(T), T 4 / 2 keV | +0.106 / +0.136 | +1.35 / +1.16; +0.35 / +0.20 | +0.98 / +0.80; -0.05 / -0.18 | no |
| ARF x 0.9 / x 1.1 | +0.138 / +0.094 | +0.28 / +0.14; +1.72 / +1.51 | -0.12 / -0.25; +1.35 / +1.16 | no |
| N_H 1e20 / 8e20 | +0.106 / +0.140 | +1.35 / +1.16; +0.21 / +0.07 | +0.98 / +0.80; -0.19 / -0.32 | no |
| point-source mask 0 / 0.5 / 1.5 arcmin | +0.128 / +0.118 / +0.114 | +0.50 / +0.34; +0.89 / +0.72; +1.09 / +0.91 | all < 0.8 | no |
| background annulus 3.5-5 / 5-7 Mpc | +0.116 / +0.116 | +0.98 / +0.80; +1.09 / +0.91 | < 0.8 | no |
| fit inner radius 0.10 / 0.40 Mpc | +0.090 / +0.126 | +1.67 / +1.46; +0.78 / +0.62 | +1.29 / +1.09; +0.40 / +0.25 | no |
| clumping 1.2 / 1.5 beyond R500 | +0.114 / +0.114 | +1.27 / +1.09; +1.53 / +1.34 | +0.91 / +0.74; +1.18 / +1.01 | no |
| own centroid | +0.122 | +0.87 / +0.70 | +0.49 / +0.34 | no |
| d -/+ 1 sigma; s -/+ 1 sigma | | +1.21 / +1.03, +0.84 / +0.67; +0.73 / +0.56, +1.28 / +1.10 | all < 0.9 | no |

- One item crosses, at the edge: line emission plus free-bound at 45 % of free-free, taken for every cluster. At
  f* 0.0615 the h 0.686 cell is +1.78 but h 0.672 is +2.005. As frozen, that tags the reading **FRAGILE**.
- The temperature-dependent hostile bracket, built to kill a rescue (more lines in the cooler M3 clusters than in
  X-COP), does not cross.
- The item that matters most is the plasma emissivity. Without an APEC table, its line fraction is the largest
  uncontrolled number in this route.

## Controls

| control | result |
|---|---|
| K0 driver identity | PASS, max |dZ| 0 |
| K1 X-ray plant, d | recovered: +0.008 +- 0.010 (true 0), +0.108 +- 0.007 (true +0.100) |
| K1 X-ray plant, s | **FAIL**: 4.50 and 4.20 against 2.777. As frozen, K1 FAILS (D3) |
| K2 null | PASS (amplitude Z 0.00) |
| K3 shear plant | cited from KLC1 (median |Z| 0.772 / 0.343), D4 |
| MUTATE (no (1+z)^2 in the fit) | BITES: the plant reads d +0.078 against 0 |
| Lean | `RAW13.lean` exits 0; `RAW13_MUTATE.lean` (word flipped) exits 1 |

**Cause of the K1 failure** (D3, diagnosed after the results were seen). The real background departs from
flat-times-vignetted-exposure at the 1 % level beyond R500, where cluster gas is about 1 % of the background. So the
outer slope is background-systematics limited in this route. The gas level d is not: it is set inside about R500,
where the source dominates. The slope is also not G13a's lever: V2, record gas with the raw slope, still reads +4.26.

## The word, per footing

- **canonical: NOT EVALUABLE** (frozen rule: K1 fails). The supported reading, V1: Z <= 2 ON RAW GAS (+1.32 / +1.14),
  FRAGILE to the line-fraction bracket.
- **alt: NOT EVALUABLE.** V1: Z <= 2 ON RAW GAS (+1.32 / +1.14), FRAGILE the same way.

## What this says, and what it does not

- G13a's fail rested on one EXTERNAL number: the catalogue gas scale, confirmed only on pointed X-ray-bright samples.
- Measured from the raw photons of the lensing clusters themselves, with a route that reproduces X-COP's XMM gas to
  0.01 dex, the M3 gas is 0.11 dex above the catalogue. That is close to the +0.111 "X-COP gas scale" under which
  ZN3 / ZN4 already passed.
- It does not say G13a passes. The frozen word is NOT EVALUABLE, and the supported reading is FRAGILE to the emissivity's
  line fraction.
- **Not swept, and able to lift d: X-ray emission from faint AGN and member galaxies below eRASS1's detection limit,
  clustered around the clusters.**
  - The X-COP check, bright and nearby, does not test it.
  - It would raise d more for fainter clusters, which matches M1 +0.19 > M2 +0.13 > M3 +0.12.
  - So would Eddington scatter in the catalogue tercile cut (M3A1: -0.018 for M3).
- **It conflicts with GS4,** where pointed gas agrees with the catalogue at +0.005 +- 0.017. That needs explaining
  before any adoption: different samples (bright, low z, massive) or the unresolved-source term above.
- The shear side is unchanged. KLC1's Legacy cells are not regraded here.

## Files

- Criteria, ledger, departures, result: `FROZEN_CRITERIA.md`, `ASSUMPTIONS_LEDGER.md`, `DEPARTURES.md`, this file.
- Code: `raw13_fetch.py`, `raw13_extract.py`, `raw13_fit.py`, `raw13_grade.py`, `raw13_report.py`, `raw13_k1diag.py`.
- Outputs: `raw13_fit.out` / `.json`, `raw13.out` / `.json`, `raw13_k1diag.out`, `cache_grade/`, the Lean files and
  their `.out`.
- Raw eRASS1 data (4.5 GB) sit under `raw/`, git-ignored, and are never committed. The per-target profiles in `tmp/`
  can be rebuilt with `raw13_extract.py`.
- eROSITA-DE DR1 data (Merloni et al. 2024; clusters Bulbul et al. 2024) must be acknowledged in any write-up.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
