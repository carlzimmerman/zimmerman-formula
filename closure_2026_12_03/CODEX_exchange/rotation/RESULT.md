# Rotation of the evolved hosts against measured SPARC curves

**Following the same hosts to the local SPARC epoch exposes a tradeoff.** Scattering flattens the rotation curves but raises their speeds. At \(z=0\) the scattering examples rotate 18% / 17% faster than disks matched to their captured baryonic mass. Counting only captured baryons as visible gives a 28% / 34% excess at matched baryonic acceleration. Counting all model baryons changes the comparison substantially.

## Local disks and the descendants of the lensing hosts

The calculation follows the identical trajectories used at \(z=0.30\) through \(z=0.15,0.05,0\). The delayed field, 25% capture, amplitude 1.8, initial transverse dispersion 2 and 500 kpc taper are held fixed. The observed comparison sample changes as the modeled mass grows. Paired entries are canonical / alternative. A positive logarithmic bias means the prediction exceeds the observation. Slopes measure the change in log speed per unit change in log radius over each disk's own measured interval.

| At \(z=0\), matching observed mass to captured mass | Speed bias at measured radii, dex | Median paired slope error | Acceleration bias at matched baryonic force if only captured mass is visible, dex |
|---|---|---|---|
| Scattering, base grid | +0.071 / +0.067 | −0.059 / −0.060 | +0.107 / +0.127 |
| Scattering, fine grid | +0.081 / +0.067 | −0.012 / −0.069 | +0.127 / +0.130 |
| Collisionless, base grid | +0.039 / +0.016 | −0.149 / −0.149 | +0.040 / +0.026 |
| Collisionless, fine grid | +0.042 / +0.019 | −0.119 / −0.121 | +0.047 / +0.032 |

The base scattering hosts reach captured masses of \(8.10/8.17\times10^{10}\,M_\odot\). They match five / four disks with 44 / 37 points. Four / three disks have sufficient radial span for the slope calculation. All disks in this comparison have positive mean speed residual. The centered speed spreads are 0.044 / 0.011 dex. Widening the mass window from ±0.05 to ±0.10 dex gives +0.066 / +0.071 dex bias on nine / eight disks. Shifting both stellar weights by 20% in either direction gives biases between +0.082 and +0.099 dex. The small samples share disks across variations.

At 10→30 kpc the scattering hosts give 263→229 / 270→235 km/s. At fixed launch and grid, scattering raises the host's intrinsic 10-to-30 kpc log slope by +0.088 / +0.073 on the base grid and +0.097 / +0.066 on the fine grid. On the base grid it adds 28 / 35 km/s at 30 kpc. The effect on slope is larger by the local epoch than at the lens redshift. The local trajectories all share transverse dispersion 2. An independent local comparison with a radial launch is still missing.

Assuming only captured matter is visible matches both measured radius and baryonic force for 26 of 44 / 24 of 37 points at the 0.05 dex tolerance. The total-acceleration bias there is +0.095 / +0.129 dex. If all baryons contribute to the visible force, the acceleration biases at matched baryonic force become −0.002 / +0.045 dex. **Zero points then match both physical radius and baryonic force.** Moving the comparison outwards by +0.116 / +0.075 dex in model radius achieves the equal-force match. Matching galaxies by total enclosed baryons at 30 kpc instead, 1.62 / 1.54 times the captured mass, changes the speed biases to −0.044 / −0.013 dex and the slope errors to −0.095 / −0.087. A prediction for the disk distribution and observable baryon phases is essential to resolve these alternatives. [Trajectory calculation](../track.py) · [All 32 snapshots](track/manifest.json) · [Visibility](track-v/manifest.json)

## Direct comparison at the lens redshift

The comparison uses the same saved spherical inventories as the [lensing analysis](../lensing/DESIGN.md). The reference models below are at \(z=0.30\). SPARC supplies local late-type disks. Matching observed and simulated masses makes them population analogues. It gives no identification of a particular SPARC disk with an evolved object or a KiDS lens. All model alternatives here are exploratory. The low-capture examples were selected after inspecting earlier results.

Read paired entries as canonical / alternative. The speed residual is \(\log_{10}(V_{\rm model}/V_{\rm obs})\) at each measured radius. The bias averages with equal weight per galaxy and then equal weight per point within each galaxy. The spread is the centered, galaxy-balanced standard deviation of the point residuals. For disks with at least a factor 1.5 in retained radius, take the endpoint slope \(\gamma=\Delta\log V/\Delta\log r\). Report the **median paired** model-minus-observed slope. A negative value means the model falls faster.

| Host | Disks (slope subset) | Bias in speed, dex | Spread, dex | Median slope residual | Median slope residual substituting disk gravity |
|---|---|---|---|---|---|
| 90% capture, amplitude 1.36 | 6 / 6 (5 / 5) | −0.0025 / +0.0031 | 0.0718 / 0.0710 | −0.259 / −0.262 | −0.233 / −0.245 |
| 25% capture, amplitude 1.65 | 4 / 4 (4 / 4) | +0.0143 / +0.0216 | 0.0319 / 0.0309 | −0.015 / −0.052 | +0.064 / +0.025 |
| 25% capture, amplitude 1.8 | 10 / 10 (9 / 9) | +0.0455 / +0.0472 | 0.0589 / 0.0583 | −0.052 / −0.036 | −0.028 / −0.017 |

The 90% case uses the central-impulse prescription at cross section 1, delayed response, seed 51 and the base grid. Its median measured slopes are −0.038 / −0.041. Predicted speeds fall from 204 / 207 km/s at 10 kpc to 152 / 153 km/s at 30 kpc. All five slope residuals are negative on each calibration. The median factor required in the outer-to-inner **effective dynamical mass ratio**, \((r_{\rm out}/r_{\rm in})^{-2\Delta\gamma}\), is 1.49 / 1.39. Substitution of SPARC's disk gravity in the last column holds the simulated cold and added forces fixed. This is a sensitivity check. A self-consistent host would need a new evolution if its baryons were changed.

The two 25% cases use initial tangential dispersion parameter 2 and density-suppressed transport with input −100, on the same grid and seed. Their 10-to-30 kpc speeds are 177→169 / 185→170 and 215→191 / 210→191 km/s, respectively. The 1.8 host has a smaller RMS slope error (0.086 / 0.079) than the 1.65 host (0.157 / 0.150). An all-point log-linear fit for the 1.8 host gives median residuals −0.050 / −0.029. [Launch prescriptions](../infall.py) · [Impulse and rate convention](../impulse.md)

In the 54-run infall set the smallest absolute median slope error occurs at amplitude 1.65 with dispersion 1 and suppressed transport (+0.005 / +0.002, four disks). The smallest RMS errors occur in different cases, canonical 1.8 with dispersion 1 and suppressed transport (0.051, four disks) and alternate 1.65 without initial spin and with ordinary cross section 1 (0.050, three disks). Their speed biases are +0.068 and +0.090 dex, respectively. Rankings change with the comparison sample and choice of statistic.

## The baryon visibility test

At 30 kpc the enclosed baryonic masses are 1.076 / 1.074 times the captured mass for the 90% case, 1.838 / 1.780 for the 25% case at 1.65, and 1.721 / 1.786 at 1.8. SPARC estimates the force of stars and neutral gas including helium. The calculation does not determine how much of the infalling ordinary material is in those phases. Three proxy choices below keep all simulated matter and the added field in the **total** force.

| Amplitude 1.8, 25% capture | Disks | Speed bias at measured radius, dex | Points matching radius and baryonic acceleration | Total acceleration bias at matched baryonic acceleration, dex |
|---|---|---|---|---|
| Match captured mass, use all enclosed baryons in baryonic acceleration | 10 / 10 | +0.046 / +0.047 | 1 of 124 / 0 of 124 | −0.002 / −0.006 |
| Match captured mass, only captured baryons visible | 10 / 10 | +0.046 / +0.047 | 107 of 124 / 109 of 124 | +0.100 / +0.103 |
| Match baryonic mass within 30 kpc, use all enclosed baryons | 5 / 4 | −0.015 / −0.024 | 20 of 44 / 10 of 28 | −0.009 / +0.010 |

For the simultaneous comparison, require the baryonic acceleration at the observed radius to agree within 0.05 dex. For the last column find the unique modeled radius in 10–30 kpc with the same baryonic acceleration as the disk point. Drop out-of-range and ambiguous solutions. In the first row the model's baryonic acceleration at the true disk radii is high by +0.145 / +0.158 dex on average. Matching it moves the model evaluation outwards by +0.078 / +0.086 dex on average and retains 102 / 101 points. The total-acceleration scatter in that comparison is 0.111 dex on each calibration.

The second row uses \(g_{\rm bar}=G M_{\rm captured}/r^2\). The baryonic-force bias at the actual disk radii falls to −0.016 / −0.015 dex. On the simultaneously matched points, the total acceleration exceeds the observed acceleration by +0.093 / +0.095 dex. The last column retains 123 points on each calibration, with 0.109 / 0.109 dex spread. In the third row the slope residual changes to −0.034 / +0.044, based on four / three disks. That row assumes an observational mass proxy including the extended component out to a chosen aperture.

At amplitude 1.65, the last-column biases in the three definitions are −0.068 / −0.058, +0.040 / +0.052 and +0.064 / +0.088 dex. The first definition leaves zero simultaneous matches in 40 points on either calibration. The 90% reference host has a smaller ambiguity. With the first definition the acceleration bias is −0.033 / −0.013 dex, with scatter 0.114 / 0.117 dex.

## Tapering the outer overdensity

The isolation runs suppress the initial density and velocity perturbations beyond 2 Mpc in the initial radial coordinate. For taper width 500 kpc at amplitude 1.8, the model gives 206→187 / 214→193 km/s from 10 to 30 kpc. The same 10 disks have speed bias +0.034 / +0.051 dex and scatter 0.058 / 0.059 dex. The nine paired slopes give −0.040 / −0.042 median errors. [Taper prescription](../isolation.py)

With **only captured mass visible**, the acceleration excess at matched baryonic force is +0.078 / +0.111 dex (20% / 29%), with scatter 0.108 / 0.109 dex. At the actual disk radii, 107 of 124 points on each calibration also match baryonic force, giving +0.069 / +0.103 dex total-acceleration bias. Using all baryons instead gives −0.013 / +0.015 dex at matched baryonic force, with only 2 / 1 points simultaneously matching actual radius and baryonic force. Matching total mass within 30 kpc changes the reference sample to five disks and gives −0.027 / −0.010 dex speed bias and −0.022 / +0.005 dex acceleration bias. At amplitude 1.65 and the 500 kpc taper, the compact-only visible comparison yields +0.008 / +0.108 dex at equal baryonic force on four disks.

### What changes the slope?

Use \(\gamma_{10,30}=\log[V(30)/V(10)]/\log3\) on each evolved host to avoid changes in the comparison galaxies. A positive change flattens a declining curve. At the 500 kpc taper, paired runs share the launch, including transverse dispersion 2. At amplitude 1.8, turning on suppressed scattering changes the slope by +0.031 / +0.019 on the base grid and +0.034 / +0.016 on the fine grid. The corresponding increases in 30 kpc speed are 6.8 / 14.3 km/s and 21.8 / 5.0 km/s. At amplitude 1.65 the slope shifts are +0.044 / +0.068 and +0.004 / +0.021. These are finite comparisons. The spread between grids limits precision.

The untapered 25% series has both transverse and radial launches. Holding transport off, switching from radial launch to transverse parameter 2 raises the amplitude 1.8 slope by +0.046 / +0.041. With suppressed scattering active, the same switch changes it by −0.007 / +0.024. The transport and launch effects interact. Separately, at fixed amplitude 1.5, zero initial spin and suppressed scattering, lowering capture from 90% to 45% raises the slope by +0.127 / +0.115. At amplitude 1.65 lowering capture from 45% to 25% under the same controls gives +0.061 / +0.075. These tests change the final mass as part of the evolution. They do not support a universal fraction of the improvement attributable to collisions.

Across the 500 kpc amplitude 1.8 reference plus four scattering repeats with different seeds, grid or softening, median SPARC slope residuals lie between −0.056 and −0.010 / −0.050 and −0.027. At matched compact-only baryonic acceleration the excess ranges from +0.070 to +0.142 / +0.076 to +0.125 dex. For amplitude 1.65 the corresponding ranges are −0.077 to −0.032 / −0.068 to −0.024 and +0.008 to +0.044 / +0.010 to +0.108 dex. The tapered amplitude 1.8 trials at \(\kappa=0.4,0.6\) yield median slope residuals between −0.051 and −0.029. [All 32 tapered checks](env_check/manifest.json) · [Visibility](env_check-v/manifest.json)

## Stability of the comparison

For the amplitude 1.8 example, the original and five seed, cell, resolution and softening variants retain nine slope comparisons. Their median slope residuals range from −0.065 to −0.044 on canonical and −0.053 to −0.032 on alternative. The fine collisionless control gives −0.047 on both. Trials with \(\kappa=0.4\) and \(0.6\) produce median residuals between −0.049 and −0.028. These curves give little discrimination between the alternative transport and coefficient choices.

At 1.8 the wider mass window of ±0.10 dex gives +0.050 / +0.051 dex speed bias. Decreasing or increasing the stellar weights by 20% at the nominal mass window changes which disks are selected, leaving three or five and giving +0.062 to +0.080 dex speed bias. The physical interpretation is limited by redshift evolution, capture and visibility assumptions, imperfect mass estimates, sizes, disk geometry, distances and inclinations. Simulations and observational points are reused. Spreads describe these conditional comparisons. They include object differences and systematics. We assign no statistical exclusion or calibrated likelihood.

## Data and method

The 175 objects and 3,391 rows of the public mass-model table match the galaxy catalogue by name and distance. Quality 1 or 2, inclination at least \(30^\circ\), positive speed with quoted fractional error at most 10%, and radii of 10–30 kpc leave 748 points in 90 disks before mass and positive-force cuts. The adopted stellar mass-to-light ratios at 3.6 microns are 0.5 for disks and 0.7 for bulges. Total mass for matching is \(0.5(L-L_{\rm bul})+0.7L_{\rm bul}+1.33M_{\rm HI}\) in solar units. The authors caution that the extrapolated bulge luminosities are uncertain. Nominal matching uses ±0.05 dex, as in the lens comparison. [Lelli, McGaugh and Schombert (2016)](https://doi.org/10.3847/0004-6256/152/6/157) · [SPARC data and rotation-curve references](https://astroweb.case.edu/SPARC/) · [Bulge luminosities](https://astroweb.case.edu/SPARC/Bulges.mrt)

The observed dynamical acceleration is \(V_{\rm obs}^2/r\). For disk baryonic acceleration use the published signed component squares \(V|V|\) weighted by 1, 0.5 and 0.7 for gas, disk and bulge, then divide by \(r\). Gas velocities already include helium. For a spherical host use \(G(M_b+M_d+M_{\rm field})/r^2\) for the full gravity and \(GM_b/r^2\) for the baseline baryonic force, with \(G=4.30091\,10^{-6}\ {\rm kpc}\,({\rm km/s})^2/M_\odot\). The lens calculation uses the material excess over the homogeneous background. That subtraction would change the inner total acceleration by at most 0.012% in the initial eight suites.

## Reproduction and scope

Exchange-2 began at revision `7c64062cba3fd30ef0886e9604d2b01b4149268e`.
The first run covers 70 examples from production, resolution and coefficient scans. The shape run exactly reproduces those summaries and adds 70 examples from the impulse, capture and impulse sensitivity scans. The infall, repeat and isolation runs add 54, 42 and 18 respectively, for 254 snapshots. The tapered sensitivity and trajectory runs each add 32, giving 318 entries including high-redshift controls and repeated epochs. All eight tracks reproduce their starting comparison exactly. Visibility checks cover 208 of those snapshots and preserve the fixed-radius speed outputs identically.

The scripts use deterministic piecewise power-law interpolation of acceleration in radius. Controls check a known enhanced point mass, equal weighting, a curve with multiple roots, inverse consistency and counts. Independent interpolation of enclosed mass in the shape diagnostic reproduces the first method's paired slope to within \(10^{-11}\). Across 318 snapshots the speeds at 10, 20 and 30 kpc agree with the solver's own output to a relative \(9\times10^{-16}\). Thinning every other snapshot radius changes the main mean speed or acceleration bias by at most 0.00066 dex and any individual nominal slope error by at most 0.0118. These are numerical checks on the supplied profiles.

The linked computation manifests have completed status and passed input and output hash validation. Each contains the exact command, environment, revision and hash records. Each output directory contains a compressed summary with per-galaxy means and slopes. [First run](run/manifest.json) · [Shape diagnostic](shape/manifest.json) · [Infall](infall/manifest.json) · [Repeats](repeat/manifest.json) · [Visibility](visibility/manifest.json) · [Isolation](isolation/manifest.json) · [Visibility with isolation](isolation-v/manifest.json)

From this directory, the scientific commands below also accept one or more alternate snapshot files using the same schema.

```sh
python3 -B shape.py ../isolation/snapshots.npz /tmp/sparc-isolation.json.gz
python3 -B visibility.py ../isolation/snapshots.npz /tmp/sparc-visibility.json.gz
```

The mass models and sample tables are local copies pinned in the [SPARC source manifest](../../../reviews/ugc08286_profile_2026_10_20/data/MANIFEST.json). The downloaded bulge table has SHA-256 `5af4fb0706df8cd097eded2ca7749fe3fb3240314afed333f84ab8c00b662a84`.
