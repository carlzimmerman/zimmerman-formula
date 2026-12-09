# RAW13 assumptions ledger: G13a (outer cluster shear, row 20) from raw shear and raw X-ray data

Written 2026-12-09, before any eRASS1 photon was read and before `FROZEN_CRITERIA.md`. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Adopts nothing; changes no gate word.

Marks: **RAW** = data as the instrument team releases it, with no physics model applied (event lists, per-galaxy
shapes). **OURS** = a step this project wrote and can rerun. **EXTERNAL** = a number or product made by a data team
with its own model or calibration inside.

## What G13a's number is made of

G13a is ZN4's G-OUT-M3: Z = (A - pred) / s on the outer band (1.42-2.06 and 2.06-3 Mpc) of the heaviest
catalogue-MGAS500 tercile (109 clusters). A is the measured shear amplitude; pred is form B's predicted amplitude;
s is the statistical error. Record: ZN4 +4.41 / +4.07 (h 0.672 / 0.686, f* 0.034); RTG13 generous red team +2.69 /
+2.65; KLC1 on KiDS-Legacy +3.66 / +3.38.

**The record already shows which input carries the verdict.** ZN4's own table: with X-COP's gas scale (+0.111 dex on
eRASS1's MGAS500) G-OUT-M3 is +1.53 (passes); hydrostatic-free +0.092 gives +2.10; GS4's measured +0.005 gives
+4.41. About 27 in Z per dex of gas. The outer gas slope moves Z only 0.36 per unit slope (OG1). So the gas normalisation
of the M3 clusters is the lever, and the record measured it only on pointed, X-ray-bright samples: GS4 has 5 of its 45
clusters in the lensing sample, 4 in M3 (M3A1 limit 2).

## Shear side (measured amplitude A)

| # | ingredient | where it enters | mark | record / this lane |
|---|---|---|---|---|
| S1 | per-galaxy ellipticities e1, e2 and lensfit weights | KiDS-1000 DR4.1 SOM-gold catalogue (16 GB on disk); Legacy (22 GB) | RAW (shapes are measured by the team's lensfit; no physics model) | used as is |
| S2 | stacking estimator, Sigma_crit per source, random subtraction, binning | F1's estimator, replayed by X7 | OURS | K0-exact in KLC1; unchanged here |
| S3 | shear multiplicative bias m | one constant m = -0.01 | EXTERNAL (image simulations) | swept: record bracket -0.03 / +0.01 (KLC1), 2 % (RTG13 row 4) |
| S4 | source photometric redshifts Z_B and the SOM n(z) | Sigma_crit, source cut | EXTERNAL | swept: Z_B > z_l + 0.3 (KLC1 PZ03), SOM n(z) (M3A1 C4c, +11 % data, raises the miss) |
| S5 | boost / member contamination | B ~ 0.95 applied | OURS (from source counts) | swept: B = 1 (M3A1, raises the miss) |
| S6 | cluster centre and miscentring | eRASS1 catalogue RA, Dec | EXTERNAL (team's detection) | record: x0 / x2 offsets +4.40 / +4.44 (M3A1). This lane computes its own X-ray centroids from the raw photons and reports the offsets |
| S7 | reduced-shear correction g = gamma / (1 - kappa) | not applied | OURS (analytic) | this lane computes kappa in the outer band from the measured Delta Sigma and Sigma_crit and reports the size |
| S8 | PSF leakage | per-tile regression (X7) | OURS | record bracket (M3A1 C4e, the largest lowering item) |
| S9 | two-halo / correlated structure | in the data, not in the prediction | n/a (physics) | record: 3-11 % (DR6) |

The shear side is already RAW catalogue + OURS steps + three EXTERNAL calibrations (m, photo-z, centres), each swept
in the record. KLC1 re-read it on the deeper Legacy release. This lane does not rebuild the shear stack; it carries
A and s from ZN4's grader (KiDS-1000, the graded row) and reports KLC1's Legacy cells beside them.

## Prediction side (pred)

| # | ingredient | where it enters | mark | this lane |
|---|---|---|---|---|
| P1 | **gas mass MGAS500 per cluster** | `Mg500 = cl["Mgas500"]*qd**2.5 * 10**0.005` | **EXTERNAL**: eRASS1 catalogue (Bulbul et al. 2024), forward-modelled surface brightness (MBProj2D) with the team's priors; R500 from the team's scaling relation | **rebuilt from raw eRASS1 photons (OURS)** |
| P2 | R500 per cluster (the aperture MGAS500 refers to) | gas normalisation radius | EXTERNAL (team scaling relation, LCDM-calibrated) | kept as an **aperture only**; our gas is measured inside the same physical radius, so the ratio is like for like |
| P3 | the +0.005 dex pointed-gas offset (GS4) | gas scale | EXTERNAL x 10 catalogues (pointed XMM/Chandra; some hydrostatic radii) | replaced by our raw factor |
| P4 | hydrostatic equilibrium | nowhere in the gas mass itself; in pointed papers' R500 | EXTERNAL | **not used**: gas from surface brightness only |
| P5 | temperature T (emissivity) | count-to-emission-measure | EXTERNAL if taken from the catalogue | **not taken**: swept 2 / 4 / 8 keV for eRASS1 clusters; X-COP's own spectroscopic T for X-COP |
| P6 | plasma emissivity (bremsstrahlung + lines + free-bound) | count-to-emission-measure | EXTERNAL if taken from APEC | **OURS**: Born-approximation free-free Gaunt factor, analytic; lines and free-bound as one swept fraction, including a hostile temperature-dependent bracket |
| P7 | instrument effective area (ARF), vignetting | count rate to flux | EXTERNAL (instrument calibration) | ARF shape from an eRASS1 DR1 source-product file; vignetting from the DR1 exposure maps; normalisation swept +-10 % and removed altogether in the X-COP-calibrated variant |
| P8 | Galactic absorption N_H | count rate to flux | EXTERNAL map if used | swept 1 / 3 / 8 x 10^20 cm^-2 (KiDS fields are high latitude) |
| P9 | point-source contamination (AGN) | surface brightness | EXTERNAL detection (DR1 Main) used only as a mask | mask radius swept 0 / 0.5 / 1 / 1.5 arcmin |
| P10 | X-ray background | surface brightness | OURS (local annulus) | annulus swept |
| P11 | gas shape inside R500 (beta-model, r_c 0.15 R500, beta 2/3) | grader | OURS (F1's recipe) | kept as the grader's shape, so the factor we measure is the factor the grader needs; inner radius cut swept |
| P12 | **outer gas slope s beyond R500** (2.777, from GS1's massive pointed clusters) | grader | EXTERNAL-derived (GS1) | **measured from the raw stacked eRASS1 surface brightness**, per tercile |
| P13 | gas clumping in the outskirts | outer slope | physics | swept: clumping factor 1 / 1.2 / 1.5 beyond R500 |
| P14 | BCG / ICL stars, IMF | f* 0.034 and 0.0615 cells | EXTERNAL fraction | kept as the grader's two cells (graded side by side) |
| P15 | cold dark energy share and shapes | ZN4 ng 80 zoom shapes, fair share inside R200 | OURS (form B) | unchanged; this lane does not touch form B |
| P16 | NFW template | **nowhere in the verdict.** ZN4's c200 diagnostic fits an NFW to a zoom shape; it is not in G-OUT-M3. X-COP's files carry NFW columns; this lane reads only their MGAS column | n/a | stated |
| P17 | distances | h 0.70, Omega_m 0.30 geometry for the aperture ratio only (the catalogue's convention) | OURS | the ratio raw / catalogue does not depend on it to first order (both scale as D^2.5); the grader converts to each h cell as before |

## Passing row for the symmetry rule (Carl 11-13)

The X-COP line in the same grader passes (ZN4: mean +0.013, rms 0.075 with X-COP's gas). The X-COP clusters that lie
in the eROSITA-DE half of the sky are measured with **the same raw-photon route and the same sweep**, against
X-COP's own published gas-mass profiles (`real_research/data/xcop/*/*_fgas_profile.fits`, MGAS column only).
If the route reads X-COP's gas high by the same amount it reads the M3 clusters above the catalogue, that is a
calibration offset, not a rescue.
