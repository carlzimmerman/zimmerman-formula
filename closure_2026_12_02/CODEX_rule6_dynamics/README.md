# Form B and the Gaia DR4 predictions

Research closeout, December 2, 2026. Adopted Form B passes 9 of 16 frozen gates on each calibration. Six fail and the registered Gaia wide-binary test is undecided. The action does not yet derive Rule 6. [Gate table, assumptions and Lean verification](wave_clock/RELATIVISTIC_GATES.md)

## Which prediction came closest?

July's prerelease prediction placed the wide-binary velocity ratio between **1.05 and 1.10** above 7 kAU. The pooled measurement on 1,863 pairs at 7–30 kAU was **1.06484 ± 0.02235** (statistical error). The pooling procedure was chosen after release. A separate July calculation gave 1.137 at 10 kAU. The canonical release fit gave 1.1375 ± 0.0629, but it fit a different quantity over 2–30 kAU. Counting these as independent hits would count overlapping data twice. **Zero independent prerelease comparisons selected adopted Form B over its rival.** [Prediction ranking, dated sources and numerical replays](../CODEX_DR4_review/LATEST_PREDICTION_RANK.md)

## Does the action deliver the cold charge by the third caustic?

A conditioned radial collapse assembled enough charge from the cosmological mean without an initial dark halo. In the early host, at the first third caustic resolved beyond two force lengths, the enclosed stock was **2.87–3.73 times** the compact-law target at the measured radius across three grids. The force was **1.99–2.48 times** the target using the actual enclosed baryons. This run assumes that 90% of the baryons can radiate their inward kinetic energy at 2 kpc. The supply is sufficient in that example. The capture prescription and the selection of the third caustic still require a dynamical derivation. [Simulation, controls and first-crossing measurements](wave_clock/cosmic_fold/baryon_capture/partial/RESULT.md)

There is a concrete obstacle to a local derivation of Rule 6. A second and a third fold can have identical local energy, momentum, pressure and baryon current. An instantaneous rule reading only those quantities cannot distinguish the two examples. The result leaves open rules using velocity-resolved information or the history of the collapse. [Matched fold counterexample](wave_clock/cosmic_fold/fold_selection/RESULT.md) · [Initial action analysis](RESULT.md)

## Last saved calculations

| Calculation | What was verified |
| --- | --- |
| [Reduced cosmology and saved spectra](wave_clock/even_frame/vacuum_modes/gradient/strict_modes/cosmology/) | Replaying the saved spectra through the 613-band Planck likelihood gives profiled χ² of 585.59692 and 585.29733. The differences from the respective dust controls are −0.187 and −0.100. The heavy-polarization reduction and adiabatic branch were assumed. Independent transfer and convergence checks remain open. |
| [Wide-binary force scan](wave_clock/binary_screen/) | The saved exploratory calculation scans mediator lengths of 500–5,000 AU and records forward fits and Solar System diagnostics. The force family was chosen after DR4. |
| [Cold-wave pressure at the fold](wave_clock/cosmic_fold/wave_pressure/) | The C++ source builds against the archived capture solver. The run stopped before a comparison of fold radii or forces was recorded. |

The [likelihood input fetcher](wave_clock/even_frame/einstein/spectra/likelihood/fetch.py) retrieves the two external Planck replay files and checks their hashes.
