# MWD1 map: point-by-point error budget of the Gaia DR4 self-built Milky Way curve (SB1)

**Information only.** Nothing here changes any label, any frozen file or the scored measurement file. No data were
fetched. kappa = 1/2 FITTED; footings never pooled; not theory closed; adopts nothing. Self-built only.

Files in this folder: `mwd1_budget.py` (driver), `sb1_curve_a2_mwd1_copy.py` (a parameterised copy of the frozen
script; the frozen `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py`, sha256 4b431be2..., was hashed, never
edited and never run), `mwd1_budget.out` (full printout), `mwd1_budget.json` (every number, every variant, every bin).
Run: `MWD1_OU=<Ou+24 supplement FITS> MWD1_PM=<sb1_pm_dr4.csv> python3 -B mwd1_budget.py` (inputs sha256 02c932028149e5d4
and 171a0fca8a5b30cd). One process, 2 threads; the whole map (2 baselines with bootstrap, 54 variants) takes about 11 s
wall time, so nothing was skipped for time.

## 1. Baselines

- Frozen DR4 curve: reproduced exactly (max |diff| 0 against `sb1_dr4.json` over R, v_c, 16/84 percentiles and the
  three slope numbers; same 41 edges, disc 33,741, h = infinity).
- Post hoc diagnostic (h fit restricted to bins with R < 34.5 kpc): reproduced exactly (max |diff| 0 against
  `diag_h_fit_lt_34p5/sb1_dr4_diag.json`); h = 21.74 kpc.
- The diagnostic's own bootstrap h: 16th / 50th / 84th percentiles 12.83 / 16.79 / 23.41 kpc (finite in 100 of 100;
  9.7 to 50.3). The point estimate sits at the 80th percentile of its own bootstrap.

## 2. Method of the map

- Every variant changes one assumption relative to the diagnostic, keeps its h rule (fit over R < 34.5) and the frozen 41
  bin edges, and reruns the frozen pipeline from the frame transform through the 50-sample Monte Carlo (same seed).
  Estimator-only variants (HNU, h, covariance set to zero) reuse the diagnostic's transform and Monte Carlo, which a
  rerun repeats bit for bit.
- A variant that moves stars in R (R0, distance scale) is reported twice: a **full rerun** (stars re-binned and
  re-selected) and a **star-tagged** rerun (the diagnostic's stars, each kept in its diagnostic bin). The full rerun
  mixes the systematic with membership shot noise in the 5-15-star outer bins (up to 15 % at 26.9 kpc); the star-tagged
  run isolates the systematic and is the one that enters SYS. Every delta is moved back to the baseline bin's R along a
  smooth (weighted cubic) fit of the diagnostic curve.
- Primary terms (each = the larger |dV| of its pair, entering SYS in quadrature): HNU 2.5 / 3.5 kpc; h at its bootstrap
  16th / 84th percentile; R0 8.122 / 8.275 with v_y scaled to keep v_y / R0 (star-tagged); v_y +-3 km/s at R0 8.178;
  v_x +-1 km/s; distance: parallax x 1.02, x 0.98, x (1 -+ 0.03 d / 10 kpc) (star-tagged; the bias capped at +-50 %,
  parallax errors scaled with the parallax).
- Random = bootstrap half-width with h held at 21.74 (sampling only, so h is not counted twice). The diagnostic's own
  bootstrap (h refit per resample) is in the JSON (`rnd_refit`); it is 0.0-0.1 points larger.
- Information terms (not in SYS): HNU 2.0 / 4.0; h fixed 15 / 25 / 40; R0 8.34; parallax x 1.05 / 0.95; wedge +-15 /
  +-45 deg; |z| < 0.5 kpc (strict, and with the tan 6 deg flare allowance kept); the dropped cross term; covariance set to
  zero; the five lowest parallax-S/N stars per bin removed; full-rerun versions; and one test not asked for, parallax
  noise re-injection (10 draws, error x sqrt 2 in the Monte Carlo) as a first-order estimate of the bias the existing
  distance noise already causes. Sample-changing information variants are also run with h held at 21.74 (`_hh`).

## 3. Per bin (percent of V_diag; SYS = quadrature of the six primary terms)

| R kpc | N | V frozen | V diag | random % | HNU | h | R0 | v_y | v_x | dist | SYS % | dominant | cross (sph) | MC-cov (trim5) | reinj | assigned sys % |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--|---:|---:|---:|---:|
| 6.25 | 779 | 229.30 | 230.43 | 0.49 | 0.71 | 0.34 | 1.28 | 1.22 | 0.02 | 0.21 | 1.95 | R0 | 1.32 | 0.03 | 0.18 | 3 |
| 6.75 | 712 | 228.19 | 229.39 | 0.42 | 0.75 | 0.36 | 1.26 | 1.21 | 0.03 | 0.18 | 1.95 | R0 | 1.29 | 0.01 | 0.57 | 3 |
| 7.23 | 832 | 231.01 | 232.17 | 0.40 | 0.72 | 0.34 | 1.23 | 1.19 | 0.02 | 0.04 | 1.89 | R0 | 1.11 | 0.02 | 0.11 | 3 |
| 7.83 | 1675 | 227.19 | 228.57 | 1.04 | 0.86 | 0.41 | 1.30 | 1.24 | 0.03 | 0.13 | 2.04 | R0 | 1.30 | 1.89 | 1.20 | 3 |
| 8.22 | 2324 | 229.40 | 230.74 | 0.41 | 0.84 | 0.40 | 1.26 | 1.20 | 0.01 | 0.22 | 1.98 | R0 | 1.21 | 0.52 | 0.13 | 3 |
| 8.76 | 1464 | 227.70 | 228.62 | 0.78 | 0.58 | 0.28 | 1.27 | 1.23 | 0.01 | 0.20 | 1.90 | R0 | 1.57 | 0.81 | 0.13 | 3 |
| 9.26 | 2197 | 228.32 | 229.45 | 0.19 | 0.71 | 0.34 | 1.28 | 1.23 | 0.01 | 0.13 | 1.94 | R0 | 0.87 | 0.00 | 0.42 | 3 |
| 9.75 | 2523 | 226.80 | 228.02 | 0.18 | 0.78 | 0.37 | 1.29 | 1.23 | 0.01 | 0.11 | 1.98 | R0 | 0.88 | 0.01 | 0.08 | 3 |
| 10.25 | 2573 | 226.88 | 228.11 | 0.19 | 0.78 | 0.37 | 1.29 | 1.22 | 0.01 | 0.12 | 1.98 | R0 | 0.83 | 0.01 | 0.11 | 3 |
| 10.75 | 2557 | 225.57 | 226.76 | 0.19 | 0.76 | 0.36 | 1.30 | 1.24 | 0.03 | 0.10 | 1.98 | R0 | 0.76 | 0.01 | 0.12 | 3 |
| 11.25 | 2720 | 224.90 | 226.07 | 0.20 | 0.75 | 0.36 | 1.30 | 1.24 | 0.04 | 0.10 | 1.99 | R0 | 0.67 | 0.00 | 0.00 | 3 |
| 11.75 | 2442 | 224.92 | 226.04 | 0.19 | 0.71 | 0.34 | 1.31 | 1.25 | 0.05 | 0.10 | 1.98 | R0 | 0.57 | 0.02 | 0.04 | 3 |
| 12.24 | 2305 | 224.89 | 226.01 | 0.20 | 0.72 | 0.34 | 1.32 | 1.26 | 0.06 | 0.11 | 1.99 | R0 | 0.55 | 0.02 | 0.16 | 3 |
| 12.74 | 2007 | 223.39 | 224.55 | 0.23 | 0.75 | 0.36 | 1.32 | 1.26 | 0.07 | 0.12 | 2.01 | R0 | 0.55 | 0.05 | 0.14 | 3 |
| 13.23 | 1676 | 223.17 | 224.46 | 0.29 | 0.83 | 0.40 | 1.33 | 1.26 | 0.09 | 0.15 | 2.06 | R0 | 0.60 | 0.01 | 0.21 | 3 |
| 13.74 | 1312 | 220.82 | 222.01 | 0.26 | 0.77 | 0.37 | 1.34 | 1.27 | 0.10 | 0.13 | 2.04 | R0 | 0.47 | 0.02 | 0.23 | 3 |
| 14.23 | 948 | 219.65 | 220.95 | 0.29 | 0.85 | 0.41 | 1.36 | 1.28 | 0.12 | 0.10 | 2.09 | R0 | 0.50 | 0.02 | 0.17 | 3 |
| 14.73 | 651 | 218.31 | 219.53 | 0.38 | 0.80 | 0.38 | 1.36 | 1.27 | 0.09 | 0.09 | 2.06 | R0 | 0.35 | 0.10 | 0.08 | 3 |
| 15.23 | 454 | 216.13 | 217.53 | 0.46 | 0.92 | 0.44 | 1.37 | 1.26 | 0.10 | 0.06 | 2.13 | R0 | 0.31 | 0.02 | 0.53 | 3 |
| 15.72 | 332 | 218.63 | 220.14 | 0.52 | 0.99 | 0.47 | 1.36 | 1.25 | 0.07 | 0.12 | 2.15 | R0 | 0.46 | 0.10 | 0.28 | 3 |
| 16.24 | 245 | 216.60 | 218.13 | 0.77 | 1.00 | 0.48 | 1.34 | 1.21 | 0.03 | 0.12 | 2.12 | R0 | 0.35 | 0.09 | 0.04 | 3 |
| 16.77 | 157 | 216.02 | 217.50 | 0.69 | 0.97 | 0.47 | 1.35 | 1.22 | 0.05 | 0.14 | 2.12 | R0 | 0.41 | 0.02 | 0.24 | 3 |
| 17.22 | 152 | 217.63 | 219.03 | 0.74 | 0.92 | 0.44 | 1.36 | 1.23 | 0.01 | 0.15 | 2.10 | R0 | 0.06 | 0.34 | 0.85 | 3 |
| 17.77 | 114 | 213.28 | 214.43 | 0.86 | 0.77 | 0.37 | 1.44 | 1.32 | 0.02 | 0.16 | 2.14 | R0 | 0.12 | 0.12 | 0.02 | 3 |
| 18.27 | 102 | 212.36 | 213.80 | 1.10 | 0.97 | 0.46 | 1.40 | 1.26 | 0.07 | 0.21 | 2.18 | R0 | 0.13 | 0.21 | 0.24 | 3 |
| 18.75 | 95 | 209.12 | 210.42 | 0.81 | 0.88 | 0.42 | 1.47 | 1.33 | 0.09 | 0.17 | 2.22 | R0 | 0.13 | 0.18 | 0.67 | 3 |
| 19.23 | 75 | 207.19 | 208.48 | 0.80 | 0.89 | 0.43 | 1.51 | 1.38 | 0.10 | 0.27 | 2.28 | R0 | 0.03 | 0.10 | 0.88 | 3 |
| 19.72 | 69 | 205.24 | 206.47 | 0.65 | 0.86 | 0.41 | 1.54 | 1.41 | 0.07 | 0.41 | 2.34 | R0 | 0.12 | 0.04 | 0.09 | 3 |
| 20.23 | 64 | 201.87 | 202.82 | 1.03 | 0.68 | 0.32 | 1.57 | 1.44 | 0.09 | 0.42 | 2.30 | R0 | 0.21 | 0.17 | 0.48 | 3 |
| 20.75 | 45 | 195.64 | 196.52 | 1.57 | 0.64 | 0.31 | 1.62 | 1.48 | 0.07 | 0.59 | 2.38 | R0 | 0.12 | 0.01 | 1.86 | 3 |
| 21.22 | 34 | 199.21 | 200.08 | 1.00 | 0.63 | 0.30 | 1.62 | 1.47 | 0.07 | 0.58 | 2.37 | R0 | 0.05 | 0.62 | 0.97 | 3 |
| 21.74 | 30 | 198.71 | 200.17 | 1.38 | 1.05 | 0.50 | 1.64 | 1.50 | 0.08 | 0.92 | 2.67 | R0 | 0.02 | 0.07 | 0.14 | 3 |
| 22.23 | 15 | 194.57 | 195.96 | 2.20 | 1.02 | 0.49 | 1.69 | 1.53 | 0.04 | 0.77 | 2.66 | R0 | 0.43 | 1.24 | 1.77 | 15 |
| 22.71 | 12 | 208.26 | 213.05 | 7.97 | 3.17 | 1.53 | 1.41 | 1.18 | 0.26 | 1.22 | 4.17 | HNU | 1.74 | 3.54 | 5.40 | 15 |
| 23.26 | 15 | 194.30 | 196.19 | 2.73 | 1.38 | 0.66 | 1.64 | 1.43 | 0.22 | 0.81 | 2.79 | R0 | 0.01 | 1.49 | 0.21 | 15 |
| 23.60 | 7 | 187.19 | 188.28 | 3.46 | 0.83 | 0.40 | 1.63 | 1.39 | 0.09 | 0.85 | 2.48 | R0 | 0.06 | - | 7.01 | 15 |
| 24.55 | 6 | 196.18 | 198.05 | 6.20 | 1.35 | 0.65 | 1.45 | 1.19 | 0.30 | 1.42 | 2.80 | R0 | 0.36 | - | 2.69 | 15 |
| 25.42 | 6 | 186.45 | 188.79 | 5.18 | 1.77 | 0.85 | 1.95 | 1.76 | 0.17 | 2.15 | 3.93 | dist | 0.44 | - | 2.80 | 15 |
| 26.91 | 5 | 174.39 | 176.12 | 13.44 | 1.41 | 0.68 | 1.53 | 1.22 | 0.35 | 2.82 | 3.79 | dist | 1.47 | - | 5.13 | 15 |
| 30.86 | 5 | 176.29 | 181.30 | 14.60 | 3.87 | 1.87 | 1.56 | 1.09 | 0.07 | 7.57 | 8.91 | dist | 1.11 | - | 1.81 | - |
| 61.98 | 5 | 519.62 | 555.75 | 19.34 | 8.73 | 4.27 | 0.51 | 0.02 | 0.45 | 64.67 | 65.40 | dist | 1.37 | - | 51.19 | - |

"cross (sph)": the dropped cross term at the spherical-alignment value (section 6). "MC-cov (trim5)": five lowest
parallax-S/N stars per bin removed, h held (bins with fewer than 3 stars left: "-"). "reinj": |mean dV| of the parallax
noise re-injection (standard errors 0.05-0.6 % inside 22 kpc, 0.9-2.4 % from 22 to 27.5 kpc; JSON `inj_mean`).

## 4. Radial zones (medians over each zone's bins; percent of V)

| zone kpc | bins | stars | random % | HNU | h | R0 | v_y | v_x | dist | SYS % | dominant | random (+) SYS % | assigned sys % | assigned total % | assigned / mapped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:--|---:|---:|---:|---:|
| 6-10 | 8 | 12506 | 0.42 | 0.74 | 0.35 | 1.28 | 1.22 | 0.01 | 0.15 | 1.95 | R0 | 2.00 | 3 | 3.03 | 1.51 |
| 10-15 | 10 | 19191 | 0.21 | 0.76 | 0.37 | 1.32 | 1.26 | 0.07 | 0.10 | 2.00 | R0 | 2.01 | 3 | 3.01 | 1.49 |
| 15-22 | 14 | 1968 | 0.81 | 0.90 | 0.43 | 1.45 | 1.32 | 0.07 | 0.19 | 2.20 | R0 | 2.39 | 3 | 3.10 | 1.30 |
| 22-27.5 | 7 | 66 | 5.18 | 1.38 | 0.66 | 1.63 | 1.39 | 0.22 | 1.22 | 2.80 | R0 | 6.50 | 15 | 15.62 | 2.40 |
| >27.5 (not scored) | 2 | 10 | 16.97 | 6.30 | 3.07 | 1.03 | 0.56 | 0.26 | 36.12 | 37.16 | dist | 42.65 | - | - | - |

"assigned total" = the scored file's sigma_stat / V (frozen bootstrap half-width in quadrature with 3 % / 15 %); the
scored file's 3 % common normalisation comes on top of every column here. Information terms, median |dV| % per zone
(in brackets, the median noise expected from the subsample alone):

| zone | cross (sph) | MC-cov trim5 (h held) | no-cov (h held) | wedge 15 | wedge 45 | abs z<0.5 | reinj | dist full rerun | HNU 2/4 | R0 8.34 | dist 5 % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6-10 | 1.25 | 0.03 | 0.02 | 0.58 (0.35) | 0.41 (0.20) | 0.49 (0.25) | 0.16 | 0.48 | 1.83 | 2.13 | 0.39 |
| 10-15 | 0.56 | 0.02 | 0.02 | 0.25 (0.15) | 0.17 (0.07) | 0.12 (0.17) | 0.13 | 0.29 | 1.90 | 2.21 | 0.28 |
| 15-22 | 0.12 | 0.10 | 0.03 | 0.43 (0.63) | 0.78 (0.33) | 1.52 (1.12) | 0.38 | 1.17 | 2.24 | 2.43 | 0.37 |
| 22-27.5 | 0.43 | 1.49 | 0.10 | 3.69 (5.64) | 2.92 (1.96) | 2.64 (4.38) | 2.80 | 8.20 | 3.42 | 2.72 | 1.46 |
| >27.5 | 1.24 | - | 0.46 | 42.84 (13.77) | 5.68 (7.85) | - (28.27) | 26.50 | 67.66 | 15.04 | 1.73 | 10.49 |

Dominant term: R0 (with v_y scaled) in every zone to 27.5 kpc, at 1.3-1.6 %, with v_y +-3 km/s a close second at
1.2-1.4 % and HNU third at 0.7-1.4 %. Random dominates SYS only beyond 22 kpc (5.2 % against 2.8 %). Beyond 27.5 kpc
the distance term dominates (the 62 kpc bin is a 5-star halo-like bin; it is not scored).

## 5. Coherent versus bin-to-bin

Each term's signed dV % over the 39 scored bins was fitted as c0 + c1 (R - 15 kpc)/10 kpc (weights 1/random^2).

| term (larger member) | normalisation c0 % | tilt c1 %/10 kpc | residual rms % | slope 15-27.5 shift | slope 15-22 shift |
|---|---:|---:|---:|---:|---:|
| HNU +-0.5 | 0.81 | 0.13 | 0.06 | 0.013 | 0.006 |
| h (bootstrap 16-84) | 0.39 | 0.06 | 0.03 | 0.006 | 0.003 |
| R0 (v_y / R0 fixed) | 1.37 | 0.18 | 0.02 | 0.001 | 0.005 |
| v_y +-3 | 1.29 | 0.11 | 0.02 | 0.004 | 0.008 |
| v_x +-1 | 0.05 | 0.03 | 0.04 | 0.002 | 0.004 |
| distance (star-tagged) | 0.15 | 0.26 | 0.06 | 0.037 | 0.012 |
| **quadrature** | **2.09** | **0.37** | - | **0.040** | **0.018** |

Every primary term is coherent: a normalisation (R0, v_y, HNU, h) or a gentle tilt (distance, c1 up to 0.26 %/10 kpc
from the distance-dependent bias, which carries almost all of the 0.040 slope shift). Bin-to-bin residuals are
0.02-0.06 %. Against these, the SB1 bootstrap slope error is 0.164 (MWB1's own slope error, by its weighting, 0.072).
The genuinely bin-to-bin items are information terms: the Monte Carlo covariance near R0 (section 6) and sample noise.

## 6. Information terms, what they show

- **Dropped cross term.** The tilt slope a = d<v_R v_z>/dz (corrected for C_Rz) is measured in 25 bins with N >= 100:
  a = (0.93 +- 0.09) x the spherical-alignment value; chi2 64.5 against spherical alignment, 182.2 against zero, for 25
  bins. So the tilt is detected and close to spherical alignment. Included at that value (R a = <v_R^2> - <v_z^2>), the
  term lowers v_c by 1.1-1.6 % at 6-9 kpc, 0.5-0.9 % at 9-14, and under 0.5 % beyond 14 kpc: c0 -0.37 %, c1 +0.94 %/10 kpc,
  slope 15-27.5 shift +0.011 (flatter). Its sign and size depend on the vertical density gradient, which this sample does
  not measure: for its <|z|> (0.3-1.4 kpc) the full term lies roughly between -0.7 and +1 times this value. Per-bin
  measured values are noise-dominated beyond about 16 kpc (and at 6.75 and 8.76 kpc a few stars dominate).
- **Monte Carlo covariance.** Removing the five lowest parallax-S/N stars per bin (h held) raises V by 1.89 % (4.3 km/s)
  at 7.83 kpc, 0.52 % at 8.22 and 0.81 % at 8.76, and changes the 10-22 kpc bins by 0.0-0.6 %; setting C_RR = C_phiphi = 0
  gives 1.92 / 0.52 / 0.80 %. Vc(R0) moves by +1.56 km/s either way. This matches the blind re-run's item 8 (+4.4, +1.1,
  +1.5 km/s). It is an estimator defect concentrated near R0, bin-to-bin, and not in the bootstrap's meaning of random.
- **Non-axisymmetry / warp.** Wedge +-15 deg: residual rms 0.38 %, tilt -0.53 %/10 kpc, mostly within the noise expected
  from halving the sample (0.15-0.63 % inside 22 kpc). Wedge +-45 deg: a coherent tilt +0.96 %/10 kpc (V up 0.8 % at
  15-22 kpc against 0.33 % expected noise), slope 15-27.5 shift +0.066, 15-22 +0.036. |z| < 0.5 kpc at all R: 1.5 % at
  15-22 kpc against 1.1 % expected noise; keeping the tan 6 deg flare allowance with |z| < 0.5 changes almost nothing
  (<= 0.2 %). The wedge choice moves the outer slope most of all the assumptions (0.07-0.11), though for +-15 deg much of
  that is the noise of halving the sample (expected 5.6 % per bin at 22-27.5 kpc).
- **Distance noise (not asked; re-injection).** More parallax noise flattens the outer curve: slope 15-27.5 shift
  +0.043 +- 0.010 (10 draws), 15-22 +0.009 +- 0.009 (not significant). Per bin: within +-0.5 % to 20 kpc (+0.53 +- 0.13 %
  at 15.23), +1.9 +- 0.4 % at 20.75, and mixed-sign 0.2-7 % shifts at 22-27 kpc (standard errors 0.9-2.4 %), +5.1 +- 2.4 %
  in the 26.91 kpc bin. To first order the existing noise has already done the same, so the noise-free 15-27.5 slope
  would be about 0.04 steeper; the effect lives in the 5-15-star bins.
- **Wider ranges.** HNU 2.0 / 4.0: 1.8-3.4 % (coherent, c0 +2.0 / -1.0 %). h 15 / 25 / 40: <= 0.3 % inside 22 kpc.
  R0 8.34: +2.3 % normalisation. Parallax x 1.05 / 0.95 (star-tagged): 0.3-1.5 %, slope shift up to 0.044.
- **h fit.** The h fit is fragile: in full reruns that change the outer bins h moves a lot (x 0.98 parallax 16.5 kpc,
  |z| < 0.5 kpc 9.0, five-star trim 14.2), though h itself moves V by only <= 0.4 % per its bootstrap range.

## 7. The assigned 3 % / 15 % against this map

- **6-22 kpc.** Assigned: 3 % per bin, treated as independent, plus a 3 % common normalisation (so 3 % enters twice, as
  AMENDMENT_A2 section A2.8 says). Mapped: SYS 1.9-2.7 % per bin, but about 99 % of its variance is coherent (normalisation
  2.09 %, tilt 0.37 %/10 kpc); the bin-to-bin part of the primary terms is <= 0.06 %. Random is 0.2-1.6 %. So the assigned
  common 3 % is larger than the mapped normalisation (2.09 %, or 1.6 % if v_y +-3 is dropped as already fixed by Sgr A*'s
  proper motion once R0 is set), and the assigned independent 3 % per bin is far larger than any mapped bin-to-bin term
  (largest: the covariance estimator, 1.9 % in the single 7.83 kpc bin; the cross term is smooth). Per bin, the assigned
  total (3.0-3.1 %) is 1.3-1.5x the mapped random (+) SYS (2.0-2.4 %), and the mapped independent part is only the random
  0.2-1.6 %. What the assignment cannot carry is shape: a coherent tilt of about 0.4 %/10 kpc from the primary terms,
  0.9 %/10 kpc from the cross term, and up to 1 %/10 kpc from the wedge choice.
- **22-27.5 kpc.** Assigned 15 % per bin; mapped SYS 2.5-4.2 %, random 2.2-13.4 % (median 5.2 %). Mapped total median
  6.5 % against assigned 15.6 %: the assignment is about 2.4x larger. Only at 22.71 kpc (12 stars, random 8.0 %) and
  26.91 kpc (5 stars, random 13.4 %) does the random part approach it. Membership shot noise when distances shift (8 % median) and the re-injection bias (2.8 % median, noisy)
  are the terms that would justify more than the bootstrap there.
- **Slope.** Mapped systematic slope shift 0.040 (15-27.5) and 0.018 (15-22) in quadrature, against bootstrap errors of
  0.164 (SB1) and 0.072 (MWB1's weighting). Systematics matter for the slope less than random noise unless the wedge
  (0.07-0.11) or the distance-noise bias (0.04) is counted.

## 8. Stars beyond 27.5 kpc (frozen frame; spectrophotometric parallaxes)

- All 120,293 rows with finite astrometry: 10,974 beyond 22 kpc, 9,236 beyond 27.5, 7,456 beyond 34.5;
  sigma_plx / plx median 0.11 (16-84th 0.10-0.14). They are almost all removed by the |z| cut and the wedge (of the
  9,236: 8,812 pass alpha < 0.12, 901 pass |v_z| < 100, 46 the |z| cut, 120 the wedge, 15 the wedge and |z| together;
  the populous low-alpha distant sample is consistent with Magellanic-Cloud and halo fields, which this map did not check).
- Disc cuts (alpha, |v_z|, |z|, wedge): 76 beyond 22 kpc, **10 beyond 27.5 kpc**, 5 beyond 34.5 kpc; sigma_plx / plx
  median 0.080 (0.07-0.10; one star 0.30). The ten: R = 27.70, 29.22, 31.12, 32.24, 34.03, 39.25, 53.32, 57.25, 78.13,
  81.92 kpc, five of them at |z| > 1.5 kpc.

## 9. Not done, and limits

- No new data; nothing about the DR4 astrometry itself (proper-motion systematics, zero points) is mapped: proper motions
  enter only through their stated errors.
- The cross term is a model-dependent bound, not a measurement of the full term (the vertical density gradient is not
  measured here).
- Pair ranges for HNU, h, R0, v_y, v_x and distance are the ones asked for, not posteriors; the SYS quadrature is
  information, not a recommended error model.
- The star-tagged choice for R0 and distance is mine (the full reruns are in the JSON and in the zone table as
  "dist full rerun"). With the full reruns in SYS instead, the zone medians become 1.99 / 2.08 / 2.53 / 8.96 % (random
  (+) SYS 2.02 / 2.09 / 2.70 / 9.37 %; assigned / mapped 1.50 / 1.44 / 1.15 / 1.67): little changes inside 22 kpc, and
  beyond 22 kpc the membership shot noise brings the map closer to the assigned 15 %.
- The noise re-injection was not requested and is first-order only.
