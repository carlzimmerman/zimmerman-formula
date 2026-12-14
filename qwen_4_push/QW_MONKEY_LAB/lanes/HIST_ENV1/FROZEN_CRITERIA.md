# HIST_ENV1: does the missing mass track history or environment inside a family? (frozen before any number)

**Data.**
- The monkeys' MMR1 rows (f97f4708a3): log10 R, where R is the needed mass over the form-B mass. Both footings, never pooled.
- X-COP (12 clusters): central entropy K0 and cool-core class (CC if K0 < 30 keV cm^2), from Ghirardini et al. 2019 (arXiv 1805.00042), Table 1. K0 comes from the entropy profile and is independent of the hydrostatic mass.
- SLACS: environment delta = log10(Sigma10 / Sigma10_twins), from Treu et al. 2009 (SLACS VIII, arXiv 0806.1056), Table 1. Only lenses with both numbers are used.

The raw tables stay local under real_research/data/history_env_2026_12_14 and are not committed.

**Tests (per family, per footing).**
1. Spearman rank correlation of log R with log10 K0 (X-COP), and with delta (SLACS).
2. X-COP only: the difference in mean log R, CC minus NCC.
3. Two-sided permutation p from 20,000 shuffles of the history/environment values within the family, seed 20261214.

**Words, per family.**
- TRACKS: p < 0.01 on BOTH footings, with the same sign on both.
- HINT: p < 0.05 on both footings, same sign, not TRACKS.
- NO SIGNAL: otherwise.

There are 3 tests x 2 footings, and the word needs both footings, so p < 0.01 is the trigger. A TRACKS word makes that variable the next monkey ingredient. It does not prove a law.

**Twins, which must bite.**
- (a) Replace log R with log R plus 0.3 x the standardized variable. The test must say TRACKS.
- (b) Replace the variable with a shuffled copy. It must say NO SIGNAL in at least 95 of 100 shuffles.

If either twin fails, the word is VOID.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
