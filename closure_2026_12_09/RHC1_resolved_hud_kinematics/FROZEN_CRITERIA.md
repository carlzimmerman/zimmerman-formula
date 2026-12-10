# RHC1 frozen criteria (2026-12-09): is G10c's HUD deficit an artefact of single-dish widths plus optical tilts?

TEST lane on Carl's typed GO "GO on downloads" (2026-12-09), for the published resolved HI data of HI-bearing
ultra-diffuse galaxies (HUDs). Adopts nothing; changes no gate word (that is Carl's decision). kappa = 1/2 and 5.41
FITTED. Footings canonical / alt, never pooled. Law nu(y) = 1/2 + sqrt(1/4 + 1/y). Cold dark energy is a gravitating
field component, never a particle. Committed alone, before any download, cube read or FM number. Any later change is a
numbered entry in `DEPARTURES.md`.

Not blind. Known to the author: RAW10 (-0.507 / -0.545 on 91 raw rows), ORI1 (~0.1-0.3 dex of the 0.5 is orientation),
LAW2 (LCDM fails the same rows), HRC1 (the published resolved values of 15 UDGs read -0.55 / -0.58 on average),
RAW_CUBE / CUBE_CD (AGC 114905: i 25 +- 4, V(9.9 kpc) 23.7, Delta -0.837 / -0.876), and the published MP2019 / MP2020 /
MP2022 / Shi+2021 / Siljeg+2024 values. The sibling lane RAW_CUBE2 (frozen bf5ae3defe) re-images 10 HUDs from raw VLA
17A-210 visibilities; RHC1 uses no raw visibilities and does not use RAW_CUBE2 output.

## 0. Question and data rule

Re-measure every HUD that has a public resolved HI data product with ONE 3-D forward model (FM, `fm.py`), apply the
same FM to SPARC-like controls and to mocks, and see whether the G10c deficit survives.

Downloads: official archives, journal / CDS / Zenodo / author data pages only; published reduced cubes, moment maps or
rotation-curve tables; no raw visibilities; nothing behind a browser challenge. **Cap 3 GB total** (Carl's brief said
8 GB on ~17 GB free; free disk measured 11 GB at the start, so the cap is cut to keep 8 GB free: D-pre.1). Files in
git-ignored `raw/` with a sha256 manifest (`raw/MANIFEST.sha256`, copied to `MANIFEST.sha256`); never committed. A galaxy
whose only data are raw visibilities is named with its size and left for Carl (no imaging in this lane).

## 1. Targets

The target list is the availability table in `AVAILABILITY.md`, written from a look-up (web pages, READMEs, HEAD sizes;
no data file opened) before this file was committed, and committed with it. Per galaxy it gives the product, URL, size
and access. Classes:

- **C (cube):** a public reduced 3-D cube -> full FM fit (section 3). These rows make the word.
- **T (table only):** a public machine-readable rotation-curve table but no cube -> information row only (the paper's
  rings put through section 4's baryons and Delta), not in the word.
- **N (none):** no public reduced product -> NOT EVALUABLE, named, no surrogate number.

AGC 114905 uses the reduced C+D cube already on disk (`deepseek_push/AGENTS_2026_12_10/CUBE_CD/work/agc114905_CD12.cube.fits`,
the like-for-like 1.2 mJy cube); it is not re-fetched.

**As found by the look-up (AVAILABILITY.md):** no HUD other than AGC 114905 has a reduced cube that can be fetched
under the rules. The reduced HI cubes of Gault+2021 (HIimages.tar.gz, 166,944 kB, Valparaiso University ScholarWorks)
sit behind a Cloudflare browser challenge: it is NOT bypassed. That file is named for Carl, who can fetch it in his own
browser into `raw/gault2021/`; if he does, every HUD cube in it is class C under this file unchanged (same FM, same
quality rules, same words), and its sha256 goes in the manifest. MP2019 / MP2020 / MP2022 / MP2024, Siljeg+2024,
Kong+2022, Sengupta+2019 and the MALS UDG give no public cube or ring table (class N). Shi+2021 AGC 242019 has a public
per-ring table (class T, information row). WALLABY J125956-192430 needs a CASDA login (class N here).

Until Carl's download, n_C = 1 and the frozen word is NOT EVALUABLE by section 6; the lane then reports K0, K1, K2,
MUTATE and the information rows, so the pipeline is validated before any new HUD cube is read.

## 2. Baryons (one recipe for every HUD; no point mass)

- Distance D: RAW10's `D` (raw10_table.csv) for galaxies in RAW10; else the source paper's distance.
- Stellar mass: RAW10's recipe from `raw10_meas.json` (DR10 g, r fluxes, E(B-V), M* = 0.77 L_r) at that D; exponential
  disc with R_d = a_h / 1.678 (a_h = RAW10's DR10 half-light semi-major axis). Galaxies outside RAW10: the paper's M* and
  R_d (or R_e / 1.678).
- Gas: 1.33 x the HI surface density from FM's own fitted face-on ring amplitudes (the cube's own flux), a thin disc out
  to the last node, zero beyond. Total HI flux check: FM's model flux vs the masked cube flux vs ALFALFA (reported).
- g_N(R): in-plane radial force of the two thin discs (Hankel transform, `fm.disc_gN`; stars by the Freeman formula,
  `fm.expdisc_gN`). Unit test before any read: `disc_gN` of an exponential disc reproduces `expdisc_gN` to 1 % at
  0.5-4 R_d.

## 3. Forward model (FM, `fm.py`, the same call for every cube)

- Mask: cube smoothed by one beam spatially (and 1 channel), 3 sigma of the smoothed cube's rms, the largest connected
  3-D component, dilated by one pixel. Fit region: mask dilated by half a beam major axis (3-D).
- Geometry: centre = flux-weighted moment-0 centroid (fixed); v_sys, PA, i free (PA within +-45 deg of the moment-1
  gradient direction). **i prior from HI morphology**: beam-deconvolved second moments of moment 0 in the mask
  footprint, q -> i with intrinsic q0 = 0.15; Gaussian prior on i with sd 10 deg, i bounded 10-85 deg.
- Rings: nodes every half beam major axis out to the 98th percentile of the deprojected mask radius minus a quarter
  beam; V(R) and face-on flux density A(R) linear between nodes (tent basis); A solved by non-negative least squares at
  each step; one velocity dispersion sigma per galaxy (2-40 km/s).
- Thickness: sech^2(z / z0), z0 = 0.3 kpc fixed (brackets 0.1 and 0.6 kpc reported, not in the word).
- Instrument: Gaussian line integrated over each channel; each channel convolved with the header's elliptical beam.
- Fit: least squares on (model - data) / rms over the fit region, residuals divided by sqrt(beam area in pixels)
  (correlated noise), plus the i prior; errors from the Jacobian scaled by max(reduced chi2, 1); the i error enters V
  through the fit covariance.
- Pressure support: V_c^2 = V_rot^2 + V_A^2, V_A^2 = sigma^2 R / b, b from an exponential fit to FM's Sigma_HI(R) over
  the nodes (Iorio+2017 form with sigma constant).
- Quality (per galaxy, before its Delta is read): fit converged; R_last >= 1.5 beam major axes (in kpc); >= 3 nodes;
  sigma not at a bound; model flux within 0.6-1.4 x the masked cube flux. A galaxy failing quality is listed with the
  reason and kept out of the word.

## 4. Delta (per galaxy, both footings)

g_obs(R) = V_c(R)^2 / R at each node; g_N(R) from section 2; Delta(R) = log10(g_obs / (g_N nu(g_N / a0))), a0 = 9.3603e-11
(canonical) and 1.1312e-10 (alt). **Per-galaxy Delta = the mean of Delta(R) over the nodes with R >= R_last / 2 and
R >= one beam major axis** (the measured outer radii). Bare Newton Delta_N = log10(g_obs / g_N) beside it. Uncertainty:
V and i errors from the fit plus D +- 10 % and M* x/ 1.5 corners (reported, not in the word).

Record comparison, paired: Delta_rec = the galaxy's RAW10 row (raw10_table.csv `Delta_can`, `Delta_alt`) where one exists.
shift = median over the paired HUDs of (Delta_FM - Delta_rec).

LCDM like for like (information; no gate word): LCU1's `run_lcdm` executed read-only exactly as LAW2's `law2_rival.py`
does (8 combinations R1-R4 x NFW / DC14, seed 11), on objects built from FM's outer-node radii, FM's g_N and g_obs,
log M* and log M_HI from section 2, r_h = 1.678 R_d, s = 0.20.

## 5. Controls (all must pass for a word)

- **K0** AGC 114905 (CUBE_CD 1.2 mJy cube): FM's i within [17, 33] deg (RAW_CUBE 25 +- 4 at 2 sigma) and FM's
  V_rot(9.9 kpc) (no drift term, interpolated or the last node if R_last < 9.9) put into RAW_CUBE's own row formula
  (its R 9.9 kpc, its M_b, point mass) gives Delta within 0.20 dex of -0.837 (canonical). Fail -> NOT EVALUABLE.
- **K1** 30 law-obeying mock cubes from `mock.py` (independent Monte Carlo cloud generator, not FM's basis code). Mock j
  borrows the beam, pixel, channel grid and rms of the HUD cubes in turn (cyclic over the class-C HUDs that pass quality;
  AGC 114905's cube if there are none), and the baryons of that HUD's RAW10 row (M*, R_d; M_HI from the RAW10 gas mass /
  1.33, gas scale R_g = 2 R_d); D = that HUD's D; i uniform in [25, 65] deg, PA uniform, sigma 8 km/s, z0_true uniform in
  [0.1, 0.5] kpc; seed 20261209 + j. FM runs on each exactly as on data. Statistic: the mean over the 30 mocks of the
  per-mock Delta (canonical; truth 0). **PASS if |mean| <= 0.05 dex** (the averaged bias, not a single plant: ORI1's
  lesson). The mean's standard error and the per-mock sd are reported. Fail -> NOT EVALUABLE.
- **K2** SPARC controls with public LITTLE THINGS natural-weighted cubes (Hunter+2012, NRAO bulk server): DDO 154,
  DDO 168, DDO 87 (= UGC 5918), the three LITTLE THINGS galaxies in SPARC with Q <= 2 and i >= 30 (1.33 GB). Each cube
  is first brought to HUD-like resolution, because FM is meant for discs a few beams across: spatially convolved to a
  circular beam of FWHM = R_last(SPARC rotmod, in arcsec at SPARC's D) / 4, block-averaged to pixels of about FWHM / 5
  (integer factor), channels block-averaged by the smallest integer factor giving >= 3 km/s. No noise is added (stated
  in the result). FM's V_c at the SPARC rotmod radii inside FM's last node vs SPARC `Vobs`: **PASS if the median over
  all compared points of |log10(V_FM / V_SPARC)| <= 0.05 and no galaxy's median exceeds 0.10.** FM runs at SPARC's
  distance; baryons M* = 0.5 L[3.6], R_d = SPARC Rdisk. Fewer than 3 galaxies -> K2 NOT EVALUABLE -> the lane's word is
  NOT EVALUABLE.
- **MUTATE** a0 x 10 (both footings): the resolved-HUD median must move by more than 0.10 dex, else the run is VOID.
- **K-unit**: the disc unit test of section 2 passes before any read.

## 6. Words (per footing, frozen)

n_C = number of class-C HUDs (AGC 114905 included) passing quality. If n_C < 5: **NOT EVALUABLE** (information table
only). Otherwise, with every control passing, M = median per-galaxy Delta of those HUDs:

- **G10c DEFICIT DISSOLVES**: M >= -0.10.
- **SHRINKS**: M < -0.10 and the paired shift >= +0.15 dex (or, with fewer than 3 paired galaxies, M >= -0.35).
- **STANDS**: M < -0.10 and the paired shift < +0.15 (or M < -0.35 with fewer than 3 paired).

The lane's own reading only. It adopts nothing and changes no gate word.

## 7. Correlates (information, no word)

In the resolved HUD set (and the HUDs + SPARC controls together): Spearman rho and a 10 000-permutation p of the
per-galaxy Delta against stellar surface density at fixed mass (residual of log Sigma_* (M* / 2 pi R_d^2) after a
linear fit on log M_b), gas fraction M_gas / M_b, colour g - r (RAW10's DR10 fluxes), and FM's sigma. With n < 8 the
numbers are reported as descriptive only.

## 8. Outputs

`AVAILABILITY.md`, `FETCH_LOG.md`, `MANIFEST.sha256`, `rhc1_run.py` -> `rhc1.json` / `rhc1.out` (+ `_MUTATE`),
`rhc1_table.csv`, `RESULT.md` (verdict first, plain words), `DEPARTURES.md`, `RHC1.lean` (the tally and word as
decidable integer comparisons, x 1000 dex) with its compile output. No home paths, usernames or emails in any file.
