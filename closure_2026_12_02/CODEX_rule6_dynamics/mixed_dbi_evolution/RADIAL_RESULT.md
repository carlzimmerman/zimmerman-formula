# How much charge reaches 10 and 30 kpc?

In the two-megaparsec seed before the central baryons focus, **11.33% of the cold mass required by the simple galaxy law lies within 10 kpc and 8.64% lies within 30 kpc**. These counts include all cold excess, even if the clock is unpolarized. The larger initial patch contains more than a trillion solar masses of cold charge. Its allocation inside a galaxy radius is the limiting quantity in this experiment.

The table uses the finest grid, the canonical calibration and physical radii. Both species start in Hubble flow at redshift ten. Only the baryon density is perturbed. The comparison holds at the last pre-focus guard near redshift 0.64 and uses the actual enclosed baryon excess in each experiment. The required cold mass is the dynamical mass implied by that field after subtracting those same baryons. It is a different test from counting polarization as a fraction of the cold material already present. [Experiment and initial conditions](RESULT.md)

| Initial seed | Radius | Baryon excess, solar masses | Cold excess, solar masses | Required cold mass, solar masses | Cold share of requirement | Total force / galaxy law |
|---|---:|---:|---:|---:|---:|---:|
| 0.2 Mpc | 10 kpc | 1.71 × 10⁷ | 1.74 × 10⁷ | 1.06 × 10⁹ | 1.64% | 3.19% |
| 0.2 Mpc | 30 kpc | 6.49 × 10⁷ | 8.00 × 10⁷ | 6.23 × 10⁹ | 1.28% | 2.30% |
| 2 Mpc | 10 kpc | 6.53 × 10⁸ | 7.14 × 10⁸ | 6.31 × 10⁹ | 11.33% | 19.65% |
| 2 Mpc | 30 kpc | 3.36 × 10⁹ | 3.75 × 10⁹ | 4.34 × 10¹⁰ | 8.64% | 15.20% |

In the large patch, the integrated polarization contributes about 576 solar masses at 10 kpc and 58,500 solar masses at 30 kpc. In the small patch it contributes 16.5 million and 73.1 million solar masses at those radii. A large polarization fraction can coexist with a small absolute charge supply. The alternate acceleration calibration gives 17.95% and 13.87% of the target force at 10 and 30 kpc in the large patch.

The 192-to-384-cell refinement shifts the 10- and 30-kpc force ratios by at most 0.10% relative on either calibration. The small 10-kpc polarization term in the large canonical patch changes from 605 to 583 to 576 solar masses at 96, 192 and 384 cells per seed radius. The experiment enclosed eight or more faces from both fluids at every tabulated radius on the two finest grids. The output records 1, 3, 10, 30, 100 and 300 kpc wherever they lie inside the dynamically identified overdensity, together with their resolution flags. Independent summation of original conserved shell masses and a separate scalar root solve for the outer radius reproduce the archived diagnostics. These are physical radii within a diffuse perturbation before a settled galaxy has formed. [Contract](RADIAL_CONTRACT.md) · [Numerical output](radial_run/profiles.json) · [Evidence record](radial_run/manifest.json) · [Source](radial_profiles.py)
