# DR4SC1 departures (append-only)

## D-SC1-01 (written while the mocks ran, before any data, share or table number of this lane was seen)

The criteria's sigma_fit honesty table (section 4) lists "samples" (the 250 pc and shell samples) among the subsets. The mock
script's mask list holds U, the 7 D slices, the 3 G terciles and the random subsets of 1,000 / 2,000 / 3,000 pairs only, so the
table has no rows for the two samples. Sizes 1,510-20,527 are still covered. No word depends on that table.

## D-SC1-02 (after sc1_analyse.py had run; information only, no word depends on it)

Because the estimator word came through the fit's normalisation, `sc1_kfit_info.py` was added after the analysis: it compares the
data's fitted normalisation in each D and G subset with the mean and SD of the same quantity in the Newton (H0), central-companion
(C) and HI-corner mocks (chi2 about the mock means and about the family mean). Output `sc1_kfit_info.out` / `.json`. It was
not in the criteria and is POST HOC information.

## D-SC1-03 (bookkeeping)

The data script with `--cli` writes its log to `sc1_data_cli.out` (the plain run's `sc1_data.out` was not produced); it holds the
weights, K0, every data fit and the second path.
