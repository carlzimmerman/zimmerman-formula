# RAW13b RESULT: G13a on raw eRASS1 gas, with a PSF forward model and own source detection

**Verdict, in plain words.** The frozen word is again **NOT EVALUABLE on both footings**.

- **The gas reading is under the line.** On raw gas, PRIMARY reads Z +1.79 / +1.59 (f* 0.034) and +1.45 / +1.27
  (f* 0.0615) on canonical, and the same to 0.002 on alt. That is under the line Z <= 2.
- **It would be FRAGILE even with every control passing.** Two items take it over 2 on both footings: line +
  free-bound fraction 0.45 (+2.94 / +2.68 | +2.63 / +2.38) and effective area x1.1 (+2.37 / +2.14 | +2.04 / +1.83).
- **The slope control still fails.** A planted outer slope of s 2.777 comes back at a median s of 4.43, with a sigma of
  0.65, so it misses by 2.5 sigma. That failure is a depth limit of eRASS1, not a PSF or masking error. Beyond 2 Mpc the
  planted gas is 0.26 % of the counts, while the background wanders by about 1 %.

The X-COP symmetry row passes. G13a stays FAILS until Carl dates a decision; this lane adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings are never pooled.

## What RAW13b changed (frozen in FROZEN_CRITERIA.md, commit 42a1c93c42, before any code ran)

1. **Own point-source detection** on each tile's raw 0.6-2.3 keV counts image: N15 >= 6, P < 1e-6 and
   concentration >= 0.8, masked at 1 arcmin, except within 0.1 R500 of the centre. The same rule applies at clusters
   and at random positions. The DR1 Main mask becomes a sweep item.
2. **Neighbouring clusters masked to 3 R500.**
3. **300 random positions**, seed 11, at least 60 arcmin from any eRASS1 cluster. 243 of them have exposure in the
   background annulus and enter the fit.
4. **PSF.** No eROSITA PSF file is on disk (checked; DEPARTURES D1). The frozen King profile (r_c 8.66 arcsec,
   HEW 30 arcsec, truncated at 5 arcmin) is forward-convolved into every model through a ring-to-ring Monte Carlo
   matrix. It is used for clusters, X-COP and the plant generator alike.
5. Everything else is RAW13's: emissivity, ARF, T, N_H, f_nf bracket, gas shape, annuli, fit grid, bootstrap, grader
   driver, jobs and sweep.

## Raw gas (OURS, from RAW eRASS1 events)

| tercile | n | d = lg(raw / catalogue gas), +- boot | outer slope s, +- boot | d at s 2.777 | model-light d_cyl |
|---|---|---|---|---|---|
| M1 | 108 | +0.156 +- 0.026 | 3.68 +- 0.80 | +0.152 | +0.158 |
| M2 | 107 | +0.122 +- 0.010 | 2.68 +- 0.48 | +0.122 | +0.102 |
| M3 | 108 | +0.104 +- 0.006 | 2.85 +- 0.65 | +0.104 | +0.097 |

The table counts the clusters that entered the fit: 323 of the 326 profiles. Three have no background-annulus exposure
or no counts, and are skipped as in RAW13.

- **Against RAW13.** M3 d moves from +0.116 to +0.104, and s from 2.33 +- 0.31 to 2.85 +- 0.65.
- **X-COP.** d_X +0.014 (A3158 +0.022, A3266 +0.054, A644 -0.038, ZW1215 +0.014). A1644 has no counts in its fit
  annuli (D6).
- **Without the PSF** (diagnostic, not graded): M3 d +0.124, s 2.60.

## Grade (ZN4's G-OUT-M3 through RAW13's driver; Z at f* 0.034: h 0.672 / h 0.686 | f* 0.0615: h 0.672 / h 0.686)

| job | canonical | alt |
|---|---|---|
| K0 identity (record gas) | +4.408 / +4.074 \| +4.130 / +3.809 (= ZN4, max dZ 0) | +4.407 / +4.070 \| +4.129 / +3.805 |
| **PRIMARY** (raw d, raw s) | **+1.791 / +1.589 \| +1.449 / +1.265** | **+1.791 / +1.588 \| +1.449 / +1.263** |
| V1 (raw d, s 2.777) | +1.743 / +1.543 \| +1.399 / +1.214 | +1.743 / +1.542 \| +1.398 / +1.213 |
| V2 (record gas, raw s) | +4.430 / +4.096 \| +4.154 / +3.833 | +4.429 / +4.091 \| +4.154 / +3.829 |
| V3 (X-COP-calibrated) | +2.200 / +1.977 \| +1.868 / +1.662 | +2.199 / +1.975 \| +1.868 / +1.661 |
| d - 1 sigma | +1.960 / +1.749 \| +1.622 / +1.429 | same to 0.002 |
| s + 1 sigma | +2.158 / +1.950 \| +1.845 / +1.653 | same to 0.002 |
| s - 1 sigma | +1.319 / +1.121 \| +0.939 / +0.758 | same to 0.002 |

**Line + free-bound bracket** (frozen; both reported as asked):

| f_nf | Z, canonical (alt within 0.003) | reading |
|---|---|---|
| 0.05 | +0.897 / +0.737 \| +0.538 / +0.395 | under |
| 0.20 (PRIMARY) | +1.791 / +1.589 \| +1.449 / +1.265 | under |
| 0.45 | +2.938 / +2.677 \| +2.625 / +2.381 | **over** |
| hostile f_nf(T), T 4 keV | +2.041 / +1.827 \| +1.706 / +1.510 | under |
| hostile f_nf(T), T 2 keV | +1.187 / +1.014 \| +0.834 / +0.676 | under |

**Other sweep items over the line: ARF x1.1** (+2.371 / +2.140 \| +2.044 / +1.828). Under the line:
- T 2 keV and T 8 keV;
- ARF x0.9;
- N_H 1e20 and 8e20;
- masks 0, 0.5 and 1.5 arcmin, and the DR1 mask (+2.008 / +1.792 | +1.666 / +1.469);
- background annuli 3.5-5 and 5-7 Mpc;
- inner radius 0.10 and 0.40;
- clumping 1.2 and 1.5;
- own centroid;
- d +1 sigma.

All are in `raw13b.out`.

**X-COP symmetry row.** The X-COP line passes at the central, minimum and maximum d_X factors: means +0.004, +0.035 and
-0.020, with rms 0.074-0.082.

## Controls

| control | result |
|---|---|
| K0 driver identity | PASS, max \|dZ\| 0 |
| **K1 slope plant, s 2.777** (5 seeds) | **FAIL.** Fits 4.500, 4.425, 4.500, 3.575, 3.975; median 4.425, median sigma 0.652 |
| K1 slope plant, s 2.000 (5 seeds) | PASS. Median s 2.500 (sigma 0.582), median d +0.002 |
| K1 level plant, f 10^0.10 | PASS, d +0.096 (true +0.100) |
| K2 null, 243 random positions | PASS, amplitude Z 0.00 |
| MUTATE (the (1+z)^2 factor removed) | bites: d +0.174 against +0.100 |
| Lean | `RAW13b.lean` exits 0; `RAW13b_MUTATE.lean` exits 1 |

## Why the slope cannot be certified on this route (post-result diagnostic, DEPARTURES D5)

- **What RAW13b fixed.** Own detection and the 60-arcmin rule removed RAW13's inner excess at the random positions: the
  first annulus went from 1.377 to 0.957.
- **What remains.** From R500 outward the null stack still wanders at about 1 %. A planted s 2.777 cluster is only
  1.5 % of the counts at 1.42-2.06 Mpc and 0.26 % at 2.06-3 Mpc.
- **The test.** On a flat background the same plant comes back at s 2.825. On the real background it comes back at 4.0.
  An s 2.0 plant, with more gas outside, is recovered.
- **What it means.** The outer slope of a steep profile is below the eRASS1 background systematics in this stack. A
  better PSF cannot fix this. Deeper data could: eRASS:4/5 stacks, or pointed XMM or Chandra outskirts.
- **The direction of the bias.** The bias in the plants runs high: +0.5 at s 2.0 and +1.6 at 2.777. Lower s lowers Z
  here (s - 1 sigma: +1.32). So the uncertified slope does not hide a crossing in the plants' direction. This is not
  frozen and does not change the word.

## AtomDB / APEC emissivity: named, not fetched (Carl's typed GO needed)

- **Official file:** `https://hea-www.cfa.harvard.edu/AtomDB/releases/atomdb_v3.1.3.tar.bz2`.
  - Version 3.1.3 is the current release (the server's `LATEST` file reads 3.1.3).
  - Size 184,889,556 bytes (176 MiB). Last-Modified 2025-09-25.
  - md5 `c6f13b893358cc17e35f22cb81a8490b`, from the server's `.md5` file.
  - It holds the APEC continuum and line emissivity tables (`apec_v3.1.3_coco.fits`, `apec_v3.1.3_line.fits` by the
    release's naming convention; not opened).
- **How this was checked.** Only the directory listing, a HEAD request and the 56-byte `.md5` file were read.
- **Use after a GO.** Integrate line + pseudo-continuum against the RAW13 bremsstrahlung over 0.6-2.3 keV, for T 1-10 keV
  at Z 0.3 solar, folded through the same ARF. That replaces the frozen f_nf bracket with a T-dependent f_nf(T), in a
  later lane.
- **What it would decide.** f_nf is the one item that decides the word: 0.20 is under the line, 0.45 is over.

## Files

- Code: `raw13b_extract.py`, `raw13b_fit.py`, `raw13b_grade.py`, `raw13b_report.py`, `raw13b_k1diag.py`.
- Outputs: `raw13b_fit.out` / `.json`, `raw13b.out` / `.json`, `raw13b_k1diag.out`, `cache_grade/`.
- Lean: `RAW13b.lean`, `RAW13b_MUTATE.lean` and their `_lean.out` files.
- `DEPARTURES.md` (D1-D6).
- Raw data stay in RAW13's git-ignored `raw/`; no raw data are committed.
