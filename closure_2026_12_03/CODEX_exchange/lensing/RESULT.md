# Lensing of the evolved spherical peaks

**One tapered peak produces roughly the right size and radial decline of the shear in a narrow KiDS mass and redshift selection. The comparison does not select elastic exchange or the coefficient ½.** The match deteriorates under a different assignment of observable galaxy mass. The wider survey stacks and narrower matched stacks also disagree about the missing signal at some radii. Full population agreement remains open.

## Direct measurement to 3 Mpc

For the rotating, tapered peak at initial amplitude 1.8, capture fraction 0.25 and exchange setting −100, I projected the **actual evolved** material excess plus induced field at \(z=0.30\), in the 12 Figure 3 annuli above 80 kpc in midpoint radius. The peak, taper and comparison were chosen after examining results. The observations come from a new restack of the local KiDS shape catalog, selecting individual lenses within 0.05 in photometric redshift and 0.05 dex in mass. The common simulation provides the rotation and lensing predictions. The observed samples for rotation and lensing contain different galaxies.

The score \(Q=(d-p)^T C^{-1}(d-p)\) uses all 12 cells and their correlations. The local covariance is a 50-region delete-one jackknife estimate. These scores are descriptive quadratic distances with no calibrated decision threshold.

| Selection or control | Canonical Q | Alternative Q |
|---|---:|---:|
| Compact mass, central calibration, 500 kpc initial taper | 20.27 | 20.02 |
| Same evolved snapshot, project material alone | 50.86 | 56.92 |
| Cross shear against zero on the same lenses | 12.60 | 11.10 |
| Compact mass, blue lenses alone | 23.95 | 20.83 |
| Compact mass, unshifted catalog masses | 35.70 | 35.41 |
| Match all baryons inside 30 kpc | 45.54 | 28.70 |
| Match all baryons inside 30 kpc, blue lenses alone | 30.33 | 18.68 |
| Untapered peak at its own compact mass | 23.94 | 26.24 |
| Tapered peak compared to published Figure 3 mass bin 2 | 28.09 | 30.94 |

The central selection contains 5,621 / 5,796 lenses matched to 4.58 / 4.59 × 10¹⁰ solar masses of captured baryons. Including all 7.50 / 7.72 × 10¹⁰ solar masses of baryons within 30 kpc selects a different population. Neither definition measures the stellar and cold gas content of the simulation. The first four physical annuli in the central selection give Q of 3.01 / 3.91. In the outer three, Q is 8.83 / 8.78. [Direct data, predictions and covariance](physical_main/result.json)

## Where the earlier apparent fit came from

The first comparison used per-lens acceleration bins averaged into four bands. The untapered 1.8 case had Q of only 1.65 / 2.74. Its outer weighted radius was 1.64 Mpc. At fixed catalog mass the acceleration cutoff limits the farthest measured radius, often below 2.6 Mpc. Remeasuring shear in physical annuli removed this limitation. The lower amplitude 1.65 untapered peak had Q of 2.73 / 3.24 in four broad bands and 58.83 / 53.62 in the twelve physical annuli. Radial coverage materially changes the conclusion.

The untapered 1.8 canonical peak gives 1.758 solar masses per square parsec at 2.60 Mpc, against 0.257 ± 0.151 in published mass bin 2. Tapering the initial conditions reduces that prediction to 0.367 and the published-bin Q from 174.07 to 28.09. The tapered values at three radii reveal how the local mass-matched measurements differ from the broad published bin.

| Radius (Mpc) | Tapered model | Matched local shear | Published bin 2 |
|---|---:|---:|---:|
| 1.409 | 1.76 | 0.68 ± 0.89 | 1.11 ± 0.27 |
| 1.915 | 1.11 | 2.21 ± 0.52 | 0.64 ± 0.20 |
| 2.604 | 0.37 | 0.92 ± 0.44 | 0.26 ± 0.15 |

The published bin averages over a broad mass and redshift distribution. The local mass correction changes which red and blue galaxies enter the matched stack. Local photometric isolation is approximate. For the full local redshift slice split by stellar mass, the fitted amplitudes relative to the published Figure 3 profiles are 1.084, 0.919, 1.110, 1.280. With the earlier acceleration bins on the full reconstructed redshift sample the ratios to Figure 9 are 1.066, 0.916, 1.153, 1.205. These compare related measurements using the same survey and provide a scale for sensitivity to the sample and estimator. Companions and large-scale structure can affect the isolated sample beyond 0.3 Mpc. [Brouwer et al., §§2.1, 3.3 and Figures 3 and 9](https://arxiv.org/pdf/2106.11677)

## Coefficient and exchange

Hold observation membership, weights and covariance fixed at those of the 1.8 tapered peak. Re-evolve each variant and use its own shear prediction.

| Dynamics | Canonical Q | Alternative Q |
|---|---:|---:|
| Exchange, κ = 0.4 | 22.27 | 22.02 |
| Exchange, κ = 0.5 | 20.27 | 20.02 |
| Exchange, κ = 0.6 | 18.71 | 18.60 |
| Zero exchange, κ = 0.5 | 19.80 | 20.01 |
| Finer grid with exchange, κ = 0.5 | 19.94 | 19.52 |

The two neighboring coefficients change the prediction by at most 0.48 in the norm \(\|\delta p\|_{C^{-1}}\). Zero exchange changes it by at most 0.27. The material-only projection in the first table differs from a new evolution with the field disabled. Changing the initial environment has much greater leverage on the outer profile. [Fixed-sample test](physical_fixed/result.json) · [Rematched numerical checks](physical_env/result.json)

## Earlier controls

For the strict impulse operator at capture fraction 0.9 and exchange setting 1, raising the initial amplitude from 1.2 to 1.36 to 1.5 gives four-band Q of 1.85 → 7.97 → 47.68 and 1.80 → 8.08 → 49.09. The high-mass canonical case predicts 6.58 at 195 kpc against 16.24 ± 2.69, and 1.77 at 1.77 Mpc against 1.11 ± 0.37. With material fixed, multiplying the induced signal by a constant would require a factor of at least 9.59 in the former band and at most 1.05 in the latter to reach both two-error intervals. The interval follows from \((d-p_{\rm material}\pm2\sigma)/(p_{\rm full}-p_{\rm material})\). This conflict is specific to that earlier snapshot. [Strict comparison](strict/result.json) · [Numerical repeats](strict_check/result.json) · [Capture fraction](capture/result.json)

At \(z=0.15\) the same tapered 1.8 trajectories have 1,498 / 1,450 matching lenses and four-band Q of 8.90 / 11.10. The survey lens selection omits the modeled \(z=0,0.05,1.10\) epochs. [Trajectory check](track/stdout.txt)

## Computation and scope

- The primary data extraction uses all 74,679 locally selected lenses at \(0.25\le z\le0.35\). It uses the June estimator, the KiDS SOM-gold source weights and shapes, \(z_B>z_l+0.2\), inverse-critical-density weights and the same flat distance relation. The search corrects the angular aperture at nonzero declination and the right-ascension wrap. Staging replays the former angular and acceleration cuts on 372 lenses and recovers the old outputs within \(7.95\times10^{-8}\) relative to the largest absolute sum per lens. Coincident angular coordinates issue divide-by-zero warnings before binning. They lie below every retained annulus and all saved sums are finite. Raw weights accumulate in double precision and the cache stores single-precision sums. This estimator does not replicate the collaboration’s full multiplicative shear calibration, source redshift distributions, random-point treatment or survey covariance.
- A piecewise constant spherical density obtained by differencing the cumulative excess is a signed sum of uniform balls. For a unit ball of radius \(a\), set \(x=R/a\), \(u=\sqrt{\max(1-x^2,0)}\). A primitive of \(2\pi R\Delta\Sigma\) is \(u^3/3-2u+2\ln(1+u)+2\ln(\max(x,1))\). Differencing it yields the area mean, in solar masses per square parsec. Point and uniform-ball tests pass. A Plummer control reproduces the analytic answer to \(3.51\times10^{-5}\) relative. Shortening the constant-excess continuation radius from 7 to 4.5 Mpc changes the selected tapered profile by less than 0.001 of any local marginal error.
- The projection assumes equal dynamical and photon potentials, uniform source weighting within each annulus and the catalog’s \(h_{70}=1\) geometry. Material excess already includes the displaced cold matter and baryons around the peak. No externally prescribed halo or independent neighbor term enters. Adding such a term without tracking its mass in the evolving volume risks double counting. The spherical source cannot model unrelated structures along the line of sight.
- The sample comparisons share shear measurements, and the same data informed the choice of taper. The local jackknife covariance has sampling uncertainty. Changing lens populations, baryonic-mass definitions or the assumed environment can move Q much more than varying κ or exchange. These results leave the survey-wide lensing prediction and a dynamical derivation of the source open.

## Reproduction

The [design](DESIGN.md) describes the initial four-band check. The physical-radius remeasurement and color controls followed the large discrepancy with the published profiles. Each run directory has its exact command, interpreter, inputs and hashes in its manifest. [Stage](stage/manifest.json) · [Direct comparison](physical_main/manifest.json) · [Numerical repeats](physical_env/manifest.json) · [Frozen membership](physical_fixed/manifest.json) · [Aperture and color](colors/manifest.json)

With the staged cache and archived trajectories present, run these commands from the lensing directory, choosing fresh output paths.

```sh
python3 -B physical.py direct.json infall repeat isolation
python3 -B physical.py robustness.json env_check
python3 -B compare.py --snapshots ../strict/snapshots.npz --output broad.json
```

The earlier coefficient comparison, production, resolution, infall, repeat and isolation outputs are retained under [fixed](fixed/result.json), [run](run/stdout.txt), [resolution](resolution/stdout.txt), [infall](infall/stdout.txt), [repeat](repeat/stdout.txt) and [isolation](isolation/stdout.txt).
