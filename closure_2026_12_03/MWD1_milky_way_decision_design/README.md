# MWD1: can Gaia DR4 make the like-for-like Milky Way test decide?

2026-12-03. Lane commissioned from the lead session on the owner's words "lets make it decided dude.. or differentiate
statistically the changes it is form b and chances it is acdm". No new data was read. Nothing is frozen, scored or
adopted. kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Nothing here says the data
favour the framework. Self-built only.

**Result in one line: Gaia DR4 cannot make LFL1 decide between form B and the halo predicted in advance; the post hoc
odds on the existing curve run from level (profile likelihood 0.79 : 1 canonical, 1.12 : 1 alt) to about 2-3.4 : 1 for
form B (Bayes factor over the baryon band), "not worth more than a bare mention".**

**2026-12-04, design B run (`RESULT.md`): canonical NO VERDICT (DISTANCE SCALE); as computed: LEVEL (Delta -0.43),
FRAGILE (the DR4 GSP-Phot distance bracket reads PREDICTED HALO PREFERRED, -11.24). Alt NO VERDICT (DISTANCE SCALE); as
computed: LEVEL (Delta +1.62), not FRAGILE. Self-built only. G1 as frozen: FAIL; G1' (A2): FAIL; G2 as frozen: FAIL;
G2' (A1): PASS. Zhang's distances run 4-23 % longer than DR4's parallaxes imply at R 13-22 kpc.**
- `FROZEN_CRITERIA.md`, `AMENDMENT_A1.md` (G2), `AMENDMENT_A2.md` (G1), `DEPARTURES.md` (C1-C9, D1-D7), `RESULT.md`;
  `run/` holds the run code (`mwd1_run.py`), every step's `.out` / `.json`, the measurement files and the
  information scripts (`mwd1_g1_info.py`, `mwd1_g1a_info.py`, `mwd1_t3_info.py`, `mwd1_vc_r0_info.py`).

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
