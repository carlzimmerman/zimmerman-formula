# FRAMEWORK + LCDM DATA — RNG-SEQUENCE AUDIT (2026-12-14), part 2: the framework side

Information only; no gate word moves; footings never pooled; kappa = 1/2, 5.41 and L* FITTED.
Part 1 (LambdaCDM / w0waCDM pipeline) is `LCDM_RNG_SEQUENCES_AUDIT_2026_12_14.md`.

## What was scanned

Every `.py` in the repo (excluding .git, vendored site-packages, CASA and node_modules):
3,191 scripts contain an RNG call; **5,650 scripts have a literal-seed call; 7,095 literal-seed
calls; 844 distinct seeds** (default_rng / np.random.seed / RandomState).

## Seed census (top 15)

| seed | files | | seed | files |
|---|---|---|---|---|
| **20261031** | **2,035** | | 11 | 205 |
| 7 | 372 | | 3 | 182 |
| 1 | 287 | | 5 | 174 |
| 0 | 235 | | 20261216 | 144 |
| 42 | 215 | | 20260903 | 126 |
| | | | 20260926 | 122 |
| | | | 20260927 | 87 |
| | | | 23 | 73 |
| | | | 4 | 63 |

## The 2026-10-31 lineage — the one big shared sequence

`RNG = np.random.default_rng(20261031)` is X1's dSph Monte-Carlo build (2,000 draws, Wolf
estimator at r_1/2 = 4/3 a) copied **verbatim** into every lane that reproduces or extends the
X1 / RB2 dwarf rows: RB2, RB36, DG1, DSB1, EFR1R, KSD1, RGD1, ... (2,035 files; each
FROZEN_CRITERIA says "seed 20261031, same call order"). That is deliberate: the same draws
reproduce X1's Delta and sdMC to the last digit (their KA-a controls check it) — one sequence,
many lanes.

## Smaller reuses (per-script double calls)

- 825 scripts have >1 literal-seed call; **245 scripts call the same literal seed more than
  once** (the second `default_rng(k)` restarts the same stream): e.g. `a0z_prediction_band_2026.py`
  and `desi_posterior_a0z_fullband.py` (seed 0 twice), QW19 / QW21 / QW22 (19, 21, 22 twice),
  why_4_puzzle lanes (64 three times), QW6/QW8 (4242 twice).
- Small seeds 7, 1, 0, 42, 11, 3, 5 recur across hundreds of unrelated lanes — the usual
  practice in the record (bootstrap, permutation, MC error propagation, mock twins); each lane
  freezes and declares its own.

## What the RNG is used for on the framework side

- Monte-Carlo error propagation (e.g. sdMC of the dSph rows, 2,000 draws; bootstrap 4,000-5,000);
- null tests by permutation (K1: 200 shuffles) and injected twins (K2);
- forecast simulations (IFU / Rubin forecasts, N ~ 10^5-2x10^5 draws);
- the Bayesian/nuisance fits' mocks (e.g. QW19's 50 Gaussian mocks per group, seed 19).
- No dataset is RNG-generated: the measurement inputs are fetched catalogues with sha256
  checks (e.g. DESI DR1 BGS groups `fa209a94...`, eRASS1, KiDS-Legacy `954aaad3...`) or
  deterministic computed tables. The a0-line, v*(z) and every gate formula are closed-form.

## Bottom line

RNG sequences in both sides are confined to uncertainty propagation, nulls and declared mocks.
The only structural finding is re-used streams: **seed 0** (23 uses, ΛCDM side; same DESI
posterior stream per dataset; max shift 3e-4 at N=2e5), **seed 20261031** (2,035 files, X1's
dSph MC lineage, same call order by design), and the small seeds 7/1/42/11 shared by unrelated
lanes. Measurements are not RNG; a correlated-noise caveat applies only where two stream-sharing
analyses have their errors combined as independent. No gate word touches any of this.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
