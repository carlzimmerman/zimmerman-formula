# RAW13 FROZEN CRITERIA: G13a's gas side from raw eRASS1 photons, graded through ZN4's own grader

Committed alone, with `ASSUMPTIONS_LEDGER.md`, before any eRASS1 event was read around a cluster. Written 2026-12-09.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B's cold component is cold dark energy, never a particle.
Rule 6 and P9 stay ADOPTED. Adopts nothing; changes no gate word (that is Carl's decision). Not blind: I know ZN4,
GS4, OG1, M3A1, RTG13 and KLC1, including that +0.094 dex of gas is roughly where G-OUT-M3 reaches 2.

## 0. Question

G13a's miss is carried by the gas normalisation of the M3 clusters (ledger). The record took it from eRASS1's
catalogue MGAS500 x 10^0.005 (GS4, pointed X-ray-bright samples, 4 clusters in M3). **Does the gas that the raw eRASS1
photons show around the 326 lensing clusters, measured with our own steps and no hydrostatic equilibrium, move
G-OUT-M3 across Z = 2?** And does the same route, run on X-COP, keep X-COP's passing line?

## 1. Data (Carl's GO, 2026-12-09: "Yes, GO on downloads")

- **eRASS1 DR1 (eROSITA-DE)**, official archive `erosita.mpe.mpg.de/erodat/data/download/`: for every sky tile the
  archive's skytile API lists within 0.7 deg of each of the 326 clusters and of each X-COP cluster with de_sky true:
  the band 022 (0.6-2.3 keV) file `em01_<tile>_022_Image_c010.fits.gz` (image and its EVENTS extension) and the band
  022 exposure map `em01_<tile>_022_ExposureMap_c010.fits.gz` (vignetting-corrected).
- **DR1 Main catalogue** through the archive's JSON cone search (point-source mask only), and the eRASS1 cluster
  catalogue already on disk (`real_research/data/erass1cl_primary_v3.2.fits`, positions, z, R500, MGAS500).
- **One DR1 source-products tar** (the first point source with products in the first tile listed), for its TM0 ARF:
  its energy shape only (normalisation swept, section 3).
- Saved under `raw/` (git-ignored), one folder per source. Data files only; read with `python3 -I` from scripts kept
  in this folder. Budget 20 GB; stop and report before any file over 5 GB. No personal details in any query.

The 326 clusters, their tercile edges (7.37e12, 1.73e13 Msun, catalogue MGAS500) and the KiDS-1000 shear stack are
ZN4's, read from X7's committed `x7_measure_percluster.npz`. Nothing about the shear is re-measured.

## 2. Our route (OURS throughout; constants below)

Geometry for apertures: flat, h 0.70, Omega_m 0.30 (the catalogue's convention; the ratio does not depend on it to
first order). Physical radii from the catalogue's z.

1. **Events.** 0.6-2.3 keV events from each tile's EVENTS extension, de-duplicated across overlapping tiles by
   keeping, for each cluster, the single tile whose centre is nearest the cluster (exposure from the same tile).
2. **Profile.** Annuli in projected physical radius, edges 0, 0.10, 0.25, 0.40, 0.60, 0.85, 1.15, 1.42, 2.06, 3.0,
   4.0 Mpc; background annulus 4.0-6.0 Mpc, or 30-40 arcmin when 6 Mpc exceeds 40 arcmin. Counts and summed exposure
   (exposure-map value x pixel solid angle) per annulus, after masking.
3. **Mask.** DR1 Main sources with EXT = 0 (point-like) within the region, radius 1 arcmin; any other eRASS1
   catalogue cluster within the region, radius its R500. The target's own catalogue entry is not masked.
4. **Emissivity (counts per unit n_e n_H V).** Photon emissivity of free-free emission with the Born-approximation
   Gaunt factor g(u) = (sqrt 3 / pi) e^(u/2) K0(u/2), u = E/kT; sum Z^2 n_i = 1.34 n_H, n_e = 1.172 n_H,
   rho_gas = 1.345 m_p n_H (He/H 0.0851 by number, metals 0.3 solar); lines + free-bound as one factor (1 + f_nf),
   f_nf = 0.20 central. Redshifted into the band, photon flux factor (1 + z)^2 / (4 pi D_L^2), absorbed by
   exp(-N_H sigma(E)), sigma(E) = 2.0e-22 (E / keV)^(-8/3) cm^2, N_H = 3e20 central, times the ARF shape normalised
   to an on-axis 0.6-2.3 keV power-law (index 1.7) mean area of 1237 cm^2 (central; swept).
   T: 4 keV central for eRASS1 clusters; X-COP's own spectroscopic mean T (from its temperature file, 0.2-1 R500).
5. **Model.** The grader's own gas shape: beta-model r_c = 0.15 R500, beta 2/3 inside R500; rho propto r^(-s)
   beyond, extended to 6 Mpc for projection; normalised to f x MGAS500 (catalogue) at R500 (catalogue).
   Counts per cluster and annulus: f^2 K_ib(s) + B_i X_ib, with K the projected emission of the catalogue gas through
   our emissivity and the exposure, B_i the cluster's own flat background (free), X the summed exposure-area.
6. **Fit.** Poisson likelihood, per tercile, common f and s, every B_i profiled. Fit annuli: 0.25-4.0 Mpc plus the
   background annulus. Grid s 1.0-4.5 step 0.025; lg f on a 0.002-dex grid. Error: 1000 bootstrap draws over clusters
   (seed 13). **d_t = lg f_t** for tercile t; **s_t** its slope.
7. **Model-light check.** d_cyl = 0.5 lg( sum C_obs(<R500 cylinder, background subtracted) / sum C_pred ) per
   tercile, with s fixed at 2.777. Reported beside d_t.
8. **Centres.** Own centroid from the raw photons: iterative mean position within 0.5 Mpc, 10 iterations, from the
   catalogue position. Offsets reported (median, 84th percentile, kpc); not graded (M3A1: x 0 / x 2 move Z by < 0.05).
9. **Reduced shear.** kappa in the outer band from ZN4's measured Delta Sigma level and the stack's mean Sigma_crit;
   the factor 1 / (1 - kappa) reported, not applied.

## 3. Sweep (each item alone, others central; the same sweep on X-COP)

| item | values |
|---|---|
| T (eRASS1 clusters) | 2, 8 keV |
| f_nf | 0.05, 0.45; hostile: f_nf(T) = 0.10 + 0.30 clip((6 keV - T)/4 keV, 0, 1) with X-COP at its own T |
| ARF normalisation | x 0.9, x 1.1 |
| N_H | 1e20, 8e20 |
| point-source mask radius | 0, 0.5, 1.5 arcmin |
| background annulus | 3.5-5.0 Mpc; 5.0-7.0 Mpc (same 40 arcmin cap rule, 30-40 arcmin fallback) |
| fit inner radius | 0.10 Mpc; 0.40 Mpc |
| clumping beyond R500 | C = 1.2, 1.5 (rho divided by sqrt C in the fit's model counts beyond R500) |
| own centroid | annuli about our centroid instead of the catalogue position |

## 4. Grade (per footing, read side by side from one grader run; never pooled)

Driver: RTG13's `rtg13_grade.py` construction (ZN4's grader text, ZN1's `zn1_grade.py` with ZN4's substitutions and
`zn4_shapes.json`), with the gas line replaced per cluster:
`Mg500 = cl["Mgas500"]*qd**2.5 * F[tercile of cl]` and `X73_SLOPE` set to s. The tercile is the catalogue tercile
(membership unchanged).

- **PRIMARY**: F_t = 10^(d_t), s = s_M3 (the M3 slope for every cluster, since G-OUT-M3 depends only on M3).
- **V1**: our d_t with the record's slope 2.777. **V2**: the record's +0.005 with our s_M3. **V3 (X-COP-calibrated)**:
  F_t = 10^(d_t - d_X) with s_M3, where d_X is the median over X-COP clusters (section 5).
- PRIMARY at d_M3 +- 1 sigma (bootstrap). Every sweep item through the grader.
- Cells: f* 0.034 and 0.0615; h 0.672 and 0.686.

**Word per footing (ZN's line, unchanged).** G-OUT-M3 reads **Z <= 2 ON RAW GAS** if, in PRIMARY, at least one graded
f* has Z <= 2 in both h cells; otherwise **FAILS ON RAW GAS**. Tagged **FRAGILE** if PRIMARY at d_M3 +- 1 sigma or any
single sweep item at its bracket flips the word. If V3 gives the other word from PRIMARY, the reading is
**CALIBRATION-DEPENDENT** and the X-COP-calibrated word is stated beside it. A control failure (section 6) makes the
word **NOT EVALUABLE**.

## 5. Symmetry rule (Carl 11-13): the passing X-COP line

X-COP clusters with de_sky true. For each, the same route predicts eRASS1 counts from X-COP's own published gas
profile (MGAS column, differentiated to rho, extended beyond its last point with s = 2.777) at its own T, in annuli
0.2-1.0 x its R500, background as section 2. d_X,c = 0.5 lg(C_obs / C_pred), per cluster; d_X = their median. Same
sweep. Reported: d_X central and under every sweep item. Then X-COP's line in the grader re-run with X-COP's gas x
10^(d_X) (through an `open()` redirect of the X-COP gas read, no edit of ZN's text); if that cannot be done without
editing ZN's text, it is reported NOT GRADED and only d_X is given. **A rescue is credible only if V3 (calibrated on
X-COP) agrees with PRIMARY and X-COP's line still passes under the same sweep.**

## 6. Controls

- **K0**: driver at F = 10^0.005 for every cluster and s = 2.7774425603108597 reproduces ZN4's G-OUT-M3 in all
  4 cells on both footings, |dZ| <= 1e-9.
- **K1 plant (X-ray)**: 150 synthetic clusters, each a copy of a random M3 cluster (MGAS500, R500, z), at random sky
  positions in the downloaded tiles at least 30 arcmin from any eRASS1 catalogue cluster, photons drawn (Poisson,
  seed 7) from the section 2 forward model through the real exposure map with f = 1 and s = 2.777, added to the real
  events. The fit must return |d| <= max(0.03, 2 sigma) and |s - 2.777| <= 2 sigma. Second plant at f = 10^0.10:
  d within max(0.03, 2 sigma) of 0.10.
- **K2 null**: the same positions without the plant: f^2 consistent with 0 (amplitude Z < 3).
- **K3 shear plant**: form B's predicted shear under PRIMARY's gas, planted into the real KiDS-1000 sources with
  KLC1's machinery (5 rotated realisations), read back through ZN4's grader: median |Z| <= 2. If that machinery cannot
  run the planted amplitude without edits to KLC1's files, K3 is cited from KLC1 (its corrected plant, median |Z|
  0.772 / 0.343), stated as a departure.
- **MUTATE**: the fit's forward model with the (1 + z)^2 photon-flux factor removed (the generator untouched): K1 must
  FAIL. A Lean certificate of the word arithmetic exits 0; the same certificate with the word flipped exits 1.

## 7. Outputs

`RESULT.md` (what each assumption does to Z, whether it crosses 2, a word per footing), `raw13.out`, `raw13.json`.
Raw data never committed. No home paths or usernames in committed files or logs.
