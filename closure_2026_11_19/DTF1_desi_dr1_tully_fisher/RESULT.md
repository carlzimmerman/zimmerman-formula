# DTF1 RESULT: the law at 0.4 R26 against DESI DR1 Tully-Fisher velocities

TEST lane; adopts nothing. Rules: FROZEN_CRITERIA.md (sha256 f364e5fa…2eca5c) + AMENDMENT_A1.md (route only, before
any graded number). Footings never pooled. kappa = 1/2 FITTED; not theory closed.

## Words
| | canonical (9.3603e-11) | alt (1.1312e-10) |
|---|---|---|
| law | **PASSES, FRAGILE** | **PASSES, FRAGILE** |
| Newton twin | **NO VERDICT, FRAGILE** | **NO VERDICT, FRAGILE** |
| power against Newton (frozen rule) | **none** (law-Newton separation 0.30-0.36 dex < 0.40) | **only in 0.4 % of the grid** (0.32-0.40 dex) |

So: the data agree with the law's zero point and slope at the measured radius, but at 0.4 R26 the test **cannot tell
the law from Newton** once the stellar mass-to-light ratio is uncertain by the amount the frozen routes span.
This is not a discriminating pass.

## Data route
The authors' DR1 TF catalogue (arXiv:2512.03227, 10,262 galaxies) is **not public**. The paper says data will go to
Zenodo "upon acceptance". arXiv has v1 only. There is no PV VAC in DR1, and no Zenodo record holds it. (The "2,929"
in the brief does not appear in the paper.) The lane therefore **reconstructed** V(0.4 R26) from public DR1:
- 246,101 PV-bit spectra and 46,738 centre-pixel spectra from Data Lab `desi_dr1.zpix`;
- SGA-2020 geometry and photometry from the official FITS file (A1: Data Lab's SGA join returned 502s).

Fidelity (KA5, not graded): 10,187 galaxies with the paper's cuts vs their 10,262. The calibration-like median
log V is 2.175 vs 2.18. The orthogonal r-band TF slope is -7.74 vs -7.22. Every known answer passes: KA1-KA4, KA5,
KA6 and KA7. In the SPARC positive control (KA6, same functions), the law's median dM is -0.003 canonical and -0.066
alt; Newton's is +0.535.

## Key numbers (as published config: S0 N = 7,012; Bell M/L, xGASS gas, h 0.70; dM = log mass needed / mass estimated)
| | A = median dM (dex) | B (slope) | scatter dM / dlogV |
|---|---|---|---|
| law canonical | -0.065 +- 0.003 | +0.126 | 0.194 / 0.064 |
| law alt | -0.108 +- 0.003 | +0.144 | 0.195 / 0.063 |
| Newton | +0.260 +- 0.003 | -0.133 | 0.205 / 0.102 |

Per-mass-bin medians of dM, from log Mb 9.0-9.5 up to 11.0-11.5:
- law canonical: -0.14, -0.06, -0.05, -0.07, -0.08 (roughly flat).
- Newton: +0.54, +0.43, +0.31, +0.21, +0.16 (the classic rising deficit toward low mass).

Median g_obs/a0 is 0.86 and g_N/a0 is 0.49 (canonical), so this is the transition regime.

Context, not graded: the classic BTFR fitted at 0.4 R26 has a bisector slope of 2.41. That is not 4, as expected
for an inner radius where the curve is still rising. The median offset log Mb - log(V^4/(G a0)) is -0.016 dex
canonical and +0.067 dex alt.

Grid (10,368 configurations per footing):
- Law, canonical: A from -0.28 to +0.22. Words: PASSES 72 %, NO VERDICT 25 %, STILL FAILS 2 %.
- Law, alt: PASSES 68 %.
- Newton: A from +0.05 to +0.54 (canonical grid). Words: PASSES 16 %, NO VERDICT 58 %, STILL FAILS 26 %.

## Power assessment (the M/L question)
- To bring A to 0 needs a uniform stellar M/L shift of -0.07 dex (law, canonical), -0.12 dex (law, alt) or
  +0.28 dex (Newton). Only 0.3-0.4 dex separates the two theories.
- The three frozen M/L routes alone move A by ~0.15-0.2 dex. With the W1 route (Ups 0.6), Newton itself
  **PASSES** (A +0.19, B -0.11). The disc scale-length bracket (x0.8 / x1.25) moves A by ~0.2 dex.
- So a 0.1-0.2 dex M/L uncertainty leaves **no decisive power in the zero point**.
- The residual power is in the mass trend. Newton's deficit falls by 0.38 dex across 2 dex of baryonic mass, while
  the law stays flat to ~0.07 dex. But B is set by the assumed x-error (sigma_x 0.10 / 0.15 / 0.20 move the law's B
  from 0.00 to +0.06 to +0.16), and Newton's B crosses the -0.15 line inside the grid. Under the frozen rule the
  trend does not separate the two either.

## Twins (disclosed)
- **The frozen NULL twin BIT**: A -0.003 (fine), but B +0.115, word PASSES only because |B| < 0.15. The frozen rule
  needed |B| < 0.05.
  - Cause: the twin's x has no error, yet the BCES correction subtracts sigma_x^2. That is a flaw in the twin's
    design.
  - A **post-hoc** diagnostic (NULLX, not frozen; x given the frozen 0.15 dex error) gives A -0.003 and B -0.005:
    the statistic is unbiased when its error model holds.
  - Consequence: B on the real data is only as good as the assumed sigma_x. The real-data law B of +0.13 is
    comparable to the B bias the NULL twin showed, so read B as "consistent with 0 to +0.15".
- MUT (V = V_Newton) bites: law A -0.50, word STILL FAILS (also with x errors, MUTX). The pipeline can see a
  0.5 dex miss; the real-data Newton gap is smaller than that because of M/L.

## Limits
- This is a reconstruction, not the authors' catalogue: no visual inspection or ML morphology, no kcorrect.
- Photometric inclinations; thin exponential discs with no bulge.
- Gas comes from a statistical prior (xGASS) rather than per-galaxy HI.
- Hubble-flow distances.
- The law is applied algebraically to the disc's Newtonian field at a point (the record's convention).

## Files
- `FROZEN_CRITERIA.md`, `AMENDMENT_A1.md`
- `dtf1_fetch.py`, `fetch.out`
- `dtf1.py` (modes KA, NULL, MUT, canonical, alt; post-hoc NULLX, MUTX)
- `dtf1_{KA,NULL,MUT,NULLX,MUTX,canonical,alt}.{out,json}` (the full grid is in the footing JSONs)
- Raw downloads, untracked: `_external_data/dtf1_desi_tf/` (870 MB; sha256 in the .out files and `fetch_log.json`)

Run: `python3 -I -B dtf1.py <lane_dir> <data_dir> <mode>`. No git operation was made by this lane.
