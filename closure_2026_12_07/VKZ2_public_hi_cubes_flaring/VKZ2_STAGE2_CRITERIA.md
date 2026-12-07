# VKZ2 stage 2 frozen criteria: fit h_HI(R) and sigma_HI(R) in the 5 public edge-on cubes, gate on mock recovery, then K_z of the exact AQUAL field vs GR halos (committed alone, before any cube is fitted)

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. The GR halos are comparison models only (the
no-particle rule; LFL1-type like-for-like rival), never adopted. Footings: canonical a0 = 9.3603e-11 and alt
1.1312e-10 m/s^2, graded separately and never pooled.

The owner's go, relayed by the coordinating session, was "Yes, start it" (2026-12-07), for stage 2 as proposed in
`RESULT.md`. Stage 1 (criteria 9182b5405d, result 26f14c2162) found 5 AVAILABLE galaxies:
- NGC 891 and IC 2233 (UGC 4278) from HALOGAS DR1 HR;
- NGC 5023 (UGC 8286) and NGC 5229 (UGC 8550) from HALOGAS DR1 HR;
- UGC 1281 from Apertif DR1 cube3, obs 191010042, beam 39, which is uncleaned.

State at freezing: the four HALOGAS HR cubes are downloading to a cache outside git. UGC 1281 channels 340-520 have
been range-read (316 MB, sha256 bda40011...). No cube has been fitted, moment-analysed for thickness, or looked at for
thickness. The stage-1 moment-0 maps gave the PAs only.

## F. Fit set-up

- **F0 tool.** A custom simultaneous all-ring forward model, `vkz2s2_model.py` (TiRiFiC-type), not 3DBarolo. Three
  reasons:
  1. 3DBarolo convolves with a Gaussian beam only, and UGC 1281's dirty beam has to be modelled in both the fit and
     the mocks.
  2. In an edge-on disc every line of sight crosses all rings, so the rings must be fitted together; 3DBarolo fits
     ring by ring.
  3. Running the downloaded 3DBarolo 1.8 binary was refused by this session's permission system.

  The binary stays unused, and no workaround is attempted.
- **F1 geometry.**
  - Each cube is rotated about the galaxy centre by (PA - 90 deg), so the major axis lies along +x. The PA is the stage-1
    moment-0 PA: 891 22.9, IC 2233 171.1, NGC 5023 28.1, NGC 5229 165.5 deg.
  - For UGC 1281 the PA is measured the same way on its own data: the flux-weighted second moment of the channel sum
    over the line channels, pixels above 20 % of peak. That is a moment-0 map, not a thickness read. It is fixed before
    any fit.
  - The beam is rotated identically: the Gaussian for HALOGAS (BMAJ / BMIN / BPA from the header), and for UGC 1281 the
    dirty PSF, rebuilt full from the half-plane by point symmetry at channel 427.
  - Linear interpolation, order 1.
- **F2 free parameters.**
  - Global, 4: centre x_c and y_c (within +-2 beams), v_sys, and inclination i in [80, 90] deg.
  - Per ring k, 5 each, giving 54 in all:
    - Sigma_k >= 0;
    - V_k in [0, 400] km/s;
    - sigma_k in [2, 30] km/s;
    - h_k in [0.02, 3.0] kpc;
    - a vertical offset y_k in +-1 beam FWHM, for a sky-plane warp.
  - h_k is the Gaussian vertical dispersion: rho proportional to exp(-z^2 / 2 h^2).
  - The disc is axisymmetric. A line-of-sight warp is not modelled; it is listed as a systematic.
  - **NGC 891 only** (its known extraplanar layer) adds a second Gaussian layer with global fraction f in [0, 0.6],
    h_thick in [0.5, 5] kpc and rotation lag dV in [0, 100] km/s, with sigma_k shared. No other galaxy gets it.
- **F3 rings.**
  - N = 10 equal rings from 0 to R_out = 1.25 x SPARC RHI. That gives 891 22.7 kpc, IC 2233 11.1, NGC 5023 10.1,
    NGC 5229 7.0 and UGC 1281 6.6 kpc.
  - Sigma, sigma, h and y offset are constant within a ring. V is linearly interpolated between ring centres.
  - The line profile is a Gaussian sigma_k convolved with a channel boxcar.
- **F4 fit region and noise.**
  - Box: |x| <= 1.15 R_out, |y| <= 3 kpc + 3 beam FWHM. Channels: v_sys +- (max SPARC Vobs + 60 km/s).
  - The noise per channel is the rms of the same channel outside the box, with 5-sigma sources clipped.
  - chi^2 is unweighted by correlation. Errors come only from the mocks (M4).
- **F5 optimiser.** Two passes:
  - **Pass 1:** h = 0.3 kpc and sigma = 8 km/s held fixed everywhere. It fits Sigma_k, V_k, centre, v_sys and i.
    No thickness or dispersion number is read from pass 1. The start V is SPARC Vobs interpolated, and the start Sigma
    is NNLS on the pass-1 basis.
  - **Pass 2:** all parameters free, starting from pass 1. It uses scipy `least_squares` (trf, bounds) with a ring-local
    finite-difference Jacobian and max_nfev = 80 x n_par.
  - The same procedure, with the same starts rule, is used for the data and every mock.

## M. Mock-injection recovery (the power gate), per galaxy, run before the real pass 2

- **M1 planted models.** Both use the real pass-1 Sigma_k, V_k, centre, v_sys and i, and a planted
  sigma(R) = 9 - 2 R / R_out km/s.
  - **P_A:** h(R) is the AQUAL (canonical) hydrostatic prediction (K, below) at the planted sigma.
  - **P_H:** h(R) is the hydrostatic prediction of the spherical NFW halo fitted to the rotation curve (K2), at the
    planted sigma.

  Each is a single Gaussian per ring with that h. NGC 891 adds a thick layer with f = 0.25, h_thick = 1.5 kpc and
  dV = 30 km/s. The gas self-gravity in the prediction uses the planted h itself, solved to self-consistency by
  3 iterations.
- **M2 noise.** Noise is the cube's own: 6 boxes of the fit-box size at the same channels, displaced spatially to
  emission-free sky. A box is rejected if any pixel exceeds 5 sigma after the model region is masked.
  - The mock cube is the beam-convolved planted model plus one noise box. HALOGAS mocks use the Gaussian beam; UGC 1281
    mocks use the dirty PSF, applied exactly as in the fit.
  - That gives 6 realisations x 2 planted models = 12 mock fits per galaxy, with the same F5 procedure.
- **M3 ring recovery line.** Over a galaxy's 12 mock fits, with r_h = h_rec / h_true and r_s = sigma_rec / sigma_true,
  a ring is RESOLVED if all of these hold:
  - |median(r_h) - 1| <= 0.20;
  - 1.4826 x MAD(r_h) <= 0.35;
  - |median(r_s) - 1| <= 0.15;
  - 1.4826 x MAD(r_s) <= 0.25.
- **M4 the galaxy passes recovery** if >= 4 of its 10 rings are RESOLVED. Only RESOLVED rings are graded. The per-ring
  errors used in grading are e_h = h_obs x 1.4826 MAD(r_h) and e_s = sigma_obs x 1.4826 MAD(r_s).
- **M5 the gate.**
  - >= 5 galaxies pass recovery -> grade (K).
  - < 5 -> **NOT EVALUABLE** (thin layers not resolved). Each failing galaxy is reported with its per-ring medians and
    scatters, and no AQUAL vs halo word is given.
  - With exactly 5 candidates, any single failure stops the lane.
  - **UGC 1281** is counted as stage 1 did (the data set is a channel range of the image cube plus one dirty-beam plane).
    Under the strict stage-1 reading, which counts the whole 8.5 GB beam cube, the gate is missed by construction
    (4 < 5). That reading is printed beside the word, and Lean certifies both.

## K. K_z models and grading

- **K0 baryons.** These are the same for AQUAL and the halos, from SPARC at Upsilon_disk = 0.5 and Upsilon_bul = 0.7
  (QX8 convention).
  - Stars: SBdisk profile, exponential vertical with z_d = 0.196 Rd^0.633 (QX8).
  - Bulge: shell-averaged from Vbul (QX8). Only NGC 891 has one.
  - Gas: NNLS annuli matched to SPARC Vgas, as in QX8, but with a Gaussian vertical profile of dispersion h_gas(R) = the
    fitted h_k (for mocks, the planted h), interpolated between ring centres and held flat outside.
- **K1 AQUAL** (form B static limit inside R_3).
  - Solver: QX4 `aqual.solve`, read-only, mu = x / (1 + x), i.e. the law, with the footing's a0.
  - Grid: (ln r, theta) 240 x 96, p = 2, from 0.02 x R_1 to 300 x R_last.
  - K_z(R, z) = g_r cos(theta) - g_t sin(theta) from the cell gradients, interpolated in (ln r, theta).
- **K2 GR halos.**
  - Families: NFW and pseudo-isothermal (ISO), each with density axis ratio q in {1.0, 0.7, 0.6, 0.5} (homoeoidal,
    oblate). That makes 8 variants.
  - Each variant's 2 parameters are fitted to SPARC Vobs +- eV on top of the Newtonian baryons from the same grid
    (aqual.solve with mu = 1). Bounds: r_s or r_c in [0.1, 500] kpc.
  - In-plane V^2 and K_z(R, z) come from the BT (2.140) homoeoid integrals by quadrature. The total is baryon K_z
    (grid, Newton) plus halo K_z.
- **K3 hydrostatics.** At each RESOLVED ring centre R_k:
  - rho(z) is proportional to exp(-Psi(z) / s^2), with Psi = int_0^z K_z dz' on z in [0, 6] kpc and
    s^2 = sigma_k^2 + sigma_nt^2;
  - h_pred = sqrt(<z^2>).
- **K4 chi^2 per model.** chi^2 = sum over RESOLVED rings of (h_obs - h_pred)^2 / (e_h^2 + (dh_pred / dsigma e_s)^2).
  It is evaluated in two readings:
  - **Reading A:** sigma_nt = 0.
  - **Reading B:** sigma_nt free in [0, 8] km/s per galaxy per model, minimising chi^2. This is the non-thermal
    (magnetic + cosmic-ray) nuisance, bounded at P_nt <= P_kin for sigma ~ 8 km/s.
- **K5 words** (per galaxy, per footing, per reading). Delta_v = chi^2_v - chi^2_AQUAL, and D_min = the minimum over
  the 8 halo variants.
  - **AQUAL PREFERRED** if D_min >= +9.
  - **HALO PREFERRED** if D_min <= -9.
  - **DEGENERATE** otherwise. If the minimum over the q = 1 variants is >= +9 while D_min < 9, the word is printed as
    **DEGENERATE (WITH OBLATE HALOS)**.
  - The final word is reading A's if A and B agree. Otherwise it is **DEGENERATE (NON-THERMAL PRESSURE)**.
- **K6 sample** (per footing, per reading). S_v = sum over gate galaxies of Delta_v,g. The same rule applies on
  min_v S_v, with lines +-9, and the same A/B rule.

## C. Controls, mutation, Lean

- **C1 model accuracy.** On a test disc, the forward model (histogram construction) is compared with a brute-force
  Monte Carlo particle cube with the same parameters. Line: max |difference| <= 3 % of peak.
- **C2 field solver.**
  - Newton mode reproduces the analytic Kuzmin-disc K_z within 3 % at z <= 1 kpc, 0.5 < R < 10 a.
  - AQUAL ladder: 240 x 96 vs 360 x 144 gives h_pred within 3 % on one galaxy.
- **C3 halo.** The q = 1 homoeoid K_z matches the spherical z G M(<r) / r^3 within 1 %.
- **C4 known answer** (gating power, not the recovery gate). Over the 6 realisations, the sample-level reading-A word,
  canonical footing, built from the gate galaxies' mock fits, must be:
  - AQUAL PREFERRED for P_A in >= 4 of 6;
  - HALO PREFERRED for P_H in >= 4 of 6.

  If C4 fails, the word is **NOT EVALUABLE (NO POWER)** whatever the gate count.
- **MUTATE.** The real grade is re-run with h_obs x 1.5. The sample min_v S_v on the canonical footing must move by
  >= 9 (the pipeline bites). A Lean twin claiming the opposite sample word must fail (exit 1).
- **Lean.** `decide` on the gate count against 5, on the per-galaxy and sample words from Delta x 100 integers, and on
  C4.

## By-hand expectation (from SPARC alone, before any fit)

NGC 5023 at R = 6 kpc, Upsilon 0.5: g_N ~ 5.4e-12 m/s^2 (y ~ 0.06-0.07, nu ~ 4.2-4.7) and Sigma_b ~ 5 Msun/pc^2.
- AQUAL: K_z ~ nu x 2 pi G Sigma_b ~ 570 (km/s)^2/kpc above the layer, so h ~ 0.15 kpc at sigma = 8 km/s.
- Spherical halo: V_h^2 / R^2 ~ 163 (km/s)^2/kpc^2 plus the Newtonian slab of 135, so h ~ 0.35-0.45 kpc.
- AQUAL therefore predicts layers about 2.5x thinner, below the beam (b_z 0.45 kpc FWHM, sigma_b 0.19 kpc).

My guesses, written down before any fit:
- Recovery is the real risk. Planted-AQUAL layers of 0.1-0.2 kpc may not be RESOLVED in the dwarfs, so NOT EVALUABLE
  (power) is a live outcome.
- If the gate passes, observed dwarf HI layers of a few hundred pc would read HALO PREFERRED in reading A. A bounded
  non-thermal sigma_nt <= 8 km/s may rescue AQUAL, giving DEGENERATE (NON-THERMAL PRESSURE).
- Oblate q = 0.5 halos sit between, and may make AQUAL-vs-halo DEGENERATE.

## P. Data and compute

- Cubes live only in a scratch cache outside git. Only manifests are committed: URL, size, md5 or sha256.
- Runs are niced (15) with at most 4 workers. Before each heavy step `ps` is checked for RGR1, CAN1 or FPP2 jobs; while
  any runs, the lane uses at most 2 workers. Each fit checkpoints to its own file on completion and on SIGTERM, and
  reruns skip finished fits. Free disk is checked (>= 20 GB) before each step.

## Not covered (systematics stated now)

- Line-of-sight warps and non-axisymmetry.
- Non-Gaussian vertical profile shape: the hydrostatic rms is compared with a Gaussian fit.
- Upsilon fixed at 0.5 (no M/L scan).
- Rule 6 / R_3 is not applied: these discs lie inside R_3.
- No relativistic or lensing content.
