# DR4UG1 departures (append-only)

## D-UG1-01 (after the first run of ug1_data.py): identity check partly fails by one to three grid steps

The criteria (section 1) asked the harness, with a fresh fit rng seeded 20261203, to reproduce the registered gamma-hat of
the full samples to 1e-4. It reproduces 250 pc canonical (1.1375) and shell alt (1.0450) exactly. It gives shell
canonical 1.0500 against the registered 1.0525 (one GRID step, 0.0025) and 250 pc alt 1.1500 against 1.1575 (three GRID
steps). The difference comes from the bootstrap rng stream of `bin_medians` (boot 200): the registered runs drew their
bootstrap in a different order from this lane's one-fit-per-fresh-rng call. The frozen CLI second path gives the union
1.0775 / 1.0825 against the harness 1.0750 / 1.0800, the same size of difference. As the criteria require, the lane
continued unchanged. Combinations (i) and (ii) use the registered values, as frozen. Every subset, (iii) and the headline
use this lane's harness fits. A 0.0025-0.0075 bootstrap jitter is small beside every error quoted here (>= 0.024).
