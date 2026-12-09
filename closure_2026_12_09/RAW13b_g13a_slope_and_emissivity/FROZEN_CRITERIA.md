# RAW13b FROZEN CRITERIA: certify or refuse RAW13's G13a reading (outer slope and emissivity)

Committed alone, before any RAW13b code ran on data. Written 2026-12-09.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; G13a stays FAILS until Carl dates a decision.

**Not blind.** I know RAW13's numbers:
- M3 d +0.116 +- 0.006, s 2.33.
- V1 +1.32 / +1.14.
- f_nf 0.45 crosses 2.
- K1 recovered s 4.5 against a true 2.777.
- RAW13's post-result diagnosis: the null stack at the random positions reads 1.38 / 1.09 / 1.02 / 0.98-0.99 across
  the fit annuli.

No RAW13 line is loosened here. The grader, the pass line, the sweep brackets and K0 / K2 are RAW13's.

## 1. What changes from RAW13 (method only; data unchanged, no network for the fit)

The changes target the causes RAW13's diagnosis named. They apply identically to clusters, X-COP and random positions.

1. **Own point-source detection (OURS) from the raw 0.6-2.3 keV counts image of each tile.**
   - Top-hat counts N15 within 15 arcsec, against a local background from the 1-3 arcmin annulus (median over the
     annulus).
   - A detection: Poisson P(>= N15 | background) < 1e-6 and N15 >= 6.
   - Point-like: background-subtracted N(< 15") / N(15"-45") >= 0.8.
   - Masked with radius 1 arcmin, except within 0.1 R500 of the target's centre (the same rule at random positions).
   - This replaces the DR1 Main mask in the primary, so targets and random positions are masked alike. DR1-mask
     variant: RAW13's mask, as a sweep item.
2. **Neighbouring eRASS1 catalogue clusters masked to 3 R500**, not R500.
3. **Random positions:** 300 (seed 11), at least 60 arcmin from any eRASS1 catalogue cluster, in the downloaded tiles,
   each a copy of a random M3 cluster's (z, R500, MGAS500).
4. **PSF.** No eROSITA PSF file is on disk (checked; logged as departure D1 of this lane). The criteria freeze an
   analytic King profile, survey-averaged, the same at every off-axis angle: P(r) propto (1 + (r / r_c)^2)^(-1.5),
   r_c = 8.66 arcsec (half-energy diameter 30 arcsec), truncated at 5 arcmin. The model is forward-convolved: the flux
   of each fine radial bin is redistributed by a Monte Carlo ring-to-ring matrix per target (4000 draws per bin,
   seed 5). The plant generator uses the same PSF.
5. Everything else is RAW13's:
   - emissivity, T, N_H, ARF and f_nf;
   - the gas shape, annuli, background annulus and fit grid;
   - the bootstrap;
   - per-tercile d and s;
   - the grader driver;
   - the jobs (PRIMARY, V1, V2, V3, +-1 sigma), every sweep item and the X-COP symmetry row.

## 2. Controls (stricter K1 as requested; K0 / K2 / MUTATE as RAW13)

- **K1 slope plant.** Two truths, s = 2.777 and s = 2.0, both at f = 1, each in 5 Poisson realisations (seeds 7-11)
  on the 300 random positions. **PASS only if, for each truth, |median fitted s - s_true| <= median bootstrap sigma_s
  (1 sigma)** and |median d| <= max(0.03, 2 median sigma_d). Otherwise the word is **NOT EVALUABLE** again.
- **K1 level plant** at f = 10^0.10, s = 2.777, 1 realisation: d within max(0.03, 2 sigma) of +0.100.
- **K0:** driver identity, |dZ| <= 1e-9 against RTG13 / ZN4.
- **K2:** 300 unplanted random positions; amplitude Z < 3.
- **MUTATE:** the fit's forward model without the (1+z)^2 factor. The level plant must FAIL.
- **Lean:** the certificate exits 0, and the flipped word exits 1.

## 3. Word per footing (never pooled)

- **PASSES (on raw gas):** PRIMARY (raw d, raw s) has, at one or more graded f*, Z <= 2 in both h cells; every control
  passes; and no single RAW13 sweep item, nor d or s +- 1 sigma, flips it.
- **FRAGILE:** the same, but one or more items flip it. They are named.
- **FAILS (on raw gas):** PRIMARY over the line with every control passing.
- **NOT EVALUABLE:** any control fails.

This is the lane's reading on raw gas. It is not the gate word.

## 4. Line + free-bound fraction (the one RAW13 item that crossed)

The frozen bracket (0.05 / 0.20 / 0.45, plus RAW13's hostile f_nf(T)) stays, and is reported. This lane names the
official AtomDB / APEC emissivity files and their sizes, read from the server's listing or headers only. It does not
fetch them. An APEC-based f_nf would be computed only after Carl's typed GO, in a later lane.

## 5. Outputs

`RESULT.md` (verdict first, in plain words), `DEPARTURES.md`, `raw13b_*.out` / `.json`, and the Lean files. No raw data,
home paths or user names in any committed file.
