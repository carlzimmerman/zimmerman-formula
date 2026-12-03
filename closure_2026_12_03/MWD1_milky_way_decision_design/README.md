# MWD1: can Gaia DR4 make the like-for-like Milky Way test decide?

2026-12-03. Lane commissioned from the lead session on the owner's words "lets make it decided dude.. or differentiate
statistically the changes it is form b and chances it is acdm". No new data was read. Nothing is frozen, scored or
adopted. kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Nothing here says the data
favour the framework. Self-built only.

**Result in one line: Gaia DR4 cannot make LFL1 decide between form B and the halo predicted in advance; the post hoc
odds on the existing curve run from level (profile likelihood 0.79 : 1 canonical, 1.12 : 1 alt) to about 2-3.4 : 1 for
form B (Bayes factor over the baryon band), "not worth more than a bare mention".**

- `MAP.md`: the chain, LFL1's exact rule, the two predictions with every fitted parameter, the point-by-point error
  budget, the post hoc odds and the scorer's ceiling on today's curve.
- `PREREG_DRAFT.md`: designs, power tables, the one design with new stars (B), its mock test, twins and draft GO
  line. NOT IN FORCE; recommendation: do not fetch for a decision.
- `odds/`: `mwd1_odds.py` (imports LFL1 / MWB1 unchanged) and its outputs (`mwd1_odds`, `mwd1_power`,
  `mwd1_ppower` `.out` / `.json`).
- `map/`: the error budget from the existing DR4 stars (`BUDGET.md`, `mwd1_budget.py`, the parameterised copy of
  the frozen curve script, outputs).
- `products/PRODUCTS_SCAN.md`: DR4 products, sizes, Ou+24 / Eilers+19 systematics, distance catalogues, third-party
  DR4 curves (none found). PROVISIONAL web reading.

Reproduce: `python3 -B odds/mwd1_odds.py`, `--power`, `--ppower` from the repo root (seconds); the map needs the two
input files named by the environment variables in `map/mwd1_budget.py` (outside the repo).
