# Replaying the July force prescriptions in the seven DR4 separation bins

This comparison was designed after seeing the release. The July calculation supplied explicit angular averages for modified gravity and for modified inertia; the release-day estimator supplied a different interpolation with a fitted asymptote. To check what the original prescriptions predict as a function of separation, apply their original canonical constants and functions to the true accelerations of the frozen Newtonian model population. Multiply its orbital proper motions by the predicted velocity factor before adding the archived Gaia noise. Use the release's separation bins, independent velocity cuts, Newtonian denominator and published bootstrap errors. Regenerate the observed medians from the actual release catalogue. Reuse the prerelease 50% dilution of the modified-inertia excess as a sensitivity check. Calculate the same summaries for Newtonian orbits and for the declared 1.137 estimator template. Keep every bin, with no fitted scale offset or revised decision threshold. The registered decision remains the one in the release ledger.

## The advance prediction

On July 2 the archived modified-gravity calculation gave a **1.137 velocity ratio at 10 kAU** and **1.13895 in the deep limit**. Its companion modified-inertia calculation gave **1.10152** in the deep limit. The author also specified a lower edge, **1.05076**, by halving the excess over Newtonian motion. The July 16 registration carried 1.137 as the modified-gravity target. The canonical December fit was **1.1375 ± 0.0475 statistical ± 0.04125 systematic**, or **± 0.0629 total**. The historical number was available in advance. A population's physical velocity ratio and an amplitude fitted with an assumed curve can differ even on ideal synthetic data. [Original dated text](https://github.com/carlzimmerman/zimmerman-formula/blob/214276ba5be719108053a6caf704b57eee81967d/real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md#L28) · [Original formula](../../real_research/reviews/wb_dr4_prereg_framework_curve.py) · [Registered results](FINAL_LEDGER_CHECK.md)

## Seven separation bins

The primary calculation reproduces all seven published pair counts, observed excesses and bootstrap uncertainties from the 7,416 catalogue pairs, with maximum round-off discrepancy below $3\times10^{-16}$. The independent Newtonian reference population contains 716,117 simulated pairs after the frozen cuts. The same pipeline handles model and data selection. The table gives the summed squared residual divided by each bin's statistical variance. No parameters were fitted. All seven bins use one release catalogue. [Release bin definition](../../dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py) · [Reproducible injection](july_curve.py) · [Numerical results including every bin](july_curve.json)

| Velocity prescription | Seven-bin χ² | Second reference population |
|---|---:|---:|
| Newtonian | 27.66 | 27.03 |
| Release estimator template with amplitude fixed at 1.137 | 3.68 | 4.06 |
| Original July modified gravity | 16.45 | 17.49 |
| Original July modified inertia | 15.59 | 16.76 |
| Original July modified inertia with half the excess | 3.09 | 3.59 |

The July gravity prescription already reaches a **13.22%** median excess in the 7–10 kAU bin. DR4 gives **6.27% ± 2.80 percentage points** there. At 3–5 kAU the prediction is **6.25%**, against **2.91% ± 1.55 points**. The half-strength modified-inertia curve stays within 1.25 statistical standard errors of every measured bin. Its factor of one half was a heuristic for how orbital and projection effects might dilute the observable. Applying it in a population that already models geometry is an interpretation of that bracket; the calculation does not derive additional attenuation. A separate analysis found that adjusting one common Newtonian velocity scale by 4.4% also fits the profile. Systematic errors and their correlations across separation bins would be needed for a gravity verdict. [July forecast and assumptions](../../real_research/reviews/wb_dr4_prereg_framework_curve.py) · [Alternate explanations in the seven-bin shape check](../../closure_2026_12_03/ARA5_dr4_shape_test/RESULT.md)

![Gaia DR4 median velocity excess by separation compared with the July prescriptions and estimator template](july_curve.png)

## Which amplitude would the frozen estimator read?

The separate forward test generates 32 independent mock catalogues of 7,416 pairs. It applies each original curve to the true orbital velocities before adding the pipeline's astrometric noise. For a given draw, all prescriptions share the same stars, noise and bootstrap seeds. It then fits the canonical release estimator with its nuisance normalization and 200 bootstrap samples. A second, independent mock catalogue has ten times as many pairs. The ± values below are the standard deviations **between individual catalogue fits**, conditional on the common model grid. [Estimator code](../../prep_2026/gaia_dr4_prep/wide_binary_pipeline.py) · [Mock experiment](july_recovery.py) · [All fitted values and controls](july_recovery.json)

| Injected prescription | Physical deep limit | Mean fitted amplitude ± catalogue scatter | Tenfold-size mock fit |
|---|---:|---:|---:|
| Newtonian control | 1.0000 | 1.0077 ± 0.0332 | 1.0050 |
| Estimator template control | 1.1370 | 1.1456 ± 0.0381 | 1.1450 |
| Original July modified gravity | 1.1389 | 1.1632 ± 0.0382 | 1.1650 |
| Original July modified inertia | 1.1015 | 1.0677 ± 0.0344 | 1.0650 |
| July modified inertia with half the excess | 1.0508 | 1.0380 ± 0.0340 | 1.0400 |

Changing only the injected shape from the 1.137 template to the original July modified gravity raised the fitted amplitude by **0.0176 ± 0.0015** across matched draws, where the error is the Monte Carlo standard error of their mean difference conditional on the model grid. In the primary run, the observed 1.1375 lies **0.0257** below the mean fitted gravity value, or **0.41 of the registered total measurement error**. This ratio of a difference to the measurement error is descriptive. The finite-grid controls averaged about 0.008 high and both missed their individual recovery tolerance in the same 2 of 32 catalogues. Both passed on the tenfold-size catalogue. An independent three-million-draw model grid gave a mean of 1.1627 for July modified gravity and a paired difference of 0.0174 from the control template. No model mean moved by more than 0.00125. The mocks use the pipeline's Keplerian population, approximate errors and instantaneous velocity scaling. They do not self-consistently solve modified two-body orbits or reproduce each real binary.

The numbers therefore support two distinct statements. The July headline was very close to the December fit. Across separations, the July half-strength modified-inertia bracket describes the measurements more closely than the original July gravity curve on this comparison. Both findings use the same stars. The preregistered decision for the adopted screened Form B remains **UNDECIDED** on both calibrations. Reproduce the calculations with `python3 -B july_curve.py` and `python3 -B july_recovery.py` in this directory. The source and release product digests are recorded in the JSON outputs. [Full release-day ledger](FINAL_LEDGER_CHECK.md)
