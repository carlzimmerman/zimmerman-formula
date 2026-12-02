# Primordial helium and deuterium from the orientation-even wave

The previously studied wave at $10^{-20}$ eV produces a primordial helium mass fraction of **0.33107** on the canonical calibration. The measured fraction is **0.2458 ± 0.0013**. At $3\times10^{-19}$ and $10^{-18}$ eV, a trajectory in the same family is consistent with measured helium and deuterium together on each calibration. The test used the fitted mean charge and fixed baryon density throughout. These are conditional outcomes for specified homogeneous initial states. [Helium sample](https://arxiv.org/abs/2601.22238) · [Deuterium and cosmology](https://arxiv.org/abs/2601.22239) · [Both calibrations and residuals](results.json)

| Fixed scalar mass, eV | Canonical helium mass fraction | Canonical D/H × $10^5$ | Joint $\chi^2$, canonical | Joint $\chi^2$, alternate |
|---|---:|---:|---:|---:|
| No scalar | 0.24682 | 2.4340 | 1.88 | 1.77 |
| $10^{-20}$ | 0.33107 | 2.9692 | 4,127 | 4,123 |
| $3\times10^{-20}$ | 0.27321 | 2.5705 | — | — |
| $10^{-19}$ | 0.25203 | 2.4687 | — | — |
| $3\times10^{-19}$ | 0.24786 | 2.4413 | 3.41 | 3.23 |
| $10^{-18}$ | 0.24700 | 2.4271 | 3.45 | 3.27 |

The reference deuterium abundance is $(2.513\pm0.028)\times10^{-5}$. For the rows with rate variations, the covariance is the sum of the native AlterBBN nuclear-rate covariance and the diagonal observational covariance. The 95% two-coordinate Gaussian contour has $\chi^2=5.99$ for a specified model. The mass scan was performed after identifying the first trajectory's helium excess. These numbers give a compatibility check at each mass, without a confidence interval over mass or initial phase. [Abundance comparison and baryon-density conversion](https://arxiv.org/abs/2601.22239) · [Network adapter](network.c)

## What the one-temperature check missed

When the scalar kinetic energy dominates its own density, $w$ approaches one and that energy redshifts approximately as $a^{-6}$. The scalar-to-radiation ratio can therefore be small at 0.1 MeV and large at neutron–proton freeze-out. For $10^{-20}$ eV the thermal-plasma calculation gives ratios 0.03199 at 0.1 MeV, 4.027 at 0.8 MeV and 646.4 at 10 MeV. At 0.8 MeV the Hubble rate relative to the radiation-only value is 2.24. Earlier freeze-out leaves more neutrons available to form helium. For $3\times10^{-19}$ eV the ratio at 0.8 MeV is 0.02450. The older repository B1b criterion sampled one epoch using a fixed radiation normalization. Its original pass and the newer light-element failure address different observables. [Earlier trajectory and B1b gate](../even/RESULT.md) · [Stiff energy and nucleosynthesis](https://doi.org/10.1103/PhysRevD.82.083501)

On the canonical $3\times10^{-19}$ eV trajectory, the earlier late-time estimates give $|p/\rho|\le9.80\times10^{-5}$ for redshifts 100–3400 and recombination energy per unit charge between 0.999867 and 1.000484 (rounded). The isolated single-frequency galactic calculation, by contrast, gives a maximum permitted mass of about $4.08\times10^{-24}$ eV even in its most permissive present-day model cell under its shallow-exterior assumptions. No tested homogeneous trajectory and stationary galaxy here supplies a common solution. Time-dependent formation and cosmological exterior conditions are distinct cases. [Standing-wave comparison](../../even_frame/standing_wave/RESULT.md)

## Calculation and replay

The wave evolves in its own Friedmann background with the original action, two fixed F1A baryon densities, a photon and electron–positron thermal plasma, neutrinos with $T_\nu\propto1/a$, and the same finite near-circular radial launch at $A=100$. Electron entropy determines the scale factor at each photon temperature. The table supplies the scalar's absolute positive energy density to the authors' **AlterBBN v2.2** C source. The adapter sets the neutron lifetime to 878.3 ± 0.4 s and removes the network's reference cold matter. The redshifted cold continuation of the wave begins below 0.000633 MeV in every primary run. All tabulated checkpoints from 0.03 to 10 MeV use the integrated wave solution. [Plasma and wave integrator](plasma.py) · [Official source archive](https://data.mendeley.com/datasets/k7j3b9zyvf/1)

The controls varied the start of the reaction network from 4 to 12 MeV, its integration algorithm, its density-table sampling, the scalar launch, the plasma sampling and the radial ODE tolerance. Across the six mass–calibration rows with network controls, helium changed by less than 0.000048 and D/H by less than 0.73%. The comparison uses one published reaction network. Neutrino transport in the modified expansion history, finite-temperature plasma corrections to the scalar trajectory, uncertainty in the baryon calibration, and covariances with CMB measurements are outside this calculation. A modern independent rate and neutrino-transport calculation would be relevant for the two heavy masses.

From this directory, run `python3 -B calculate.py /path/to/alterbbn_v2.2.tar.xz --out replay.json` and compare with `results.json`. The script checks the official archive SHA-256, compiles the required C files, records the source hashes, and runs both calibrations. It requires a C99 compiler, NumPy, SciPy and the repository's adjoining wave inputs. [Calculation](calculate.py) · [Recorded inputs, versions and checks](results.json)
