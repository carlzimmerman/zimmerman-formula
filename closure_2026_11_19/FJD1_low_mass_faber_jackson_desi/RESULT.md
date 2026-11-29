# FJD1 RESULT: low-mass Faber-Jackson from DESI FastSpecFit fibre dispersions

2026-11-19. Rules: `FROZEN_CRITERIA.md` (sections 2-3 before any data; notes 5-6 and the expansion rule added before
any downloaded value was read). Not committed (owner's commit freeze). kappa = 1/2 FITTED. Adopts nothing; no outcome
favours the framework.

## Word

**NO VERDICT on both footings (FRAGILE), absolute and slope. Newton twin: NO VERDICT (FRAGILE).**
Mutation twin (a0 -> 1e-30): every law residual moves up, PASS (`out/fjd1_MUTATE_newton.out`).

| | absolute (headline) | absolute final | slope (headline) | slope final |
|---|---|---|---|---|
| canonical 9.3603e-11 | STILL FAILS | NO VERDICT (FRAGILE: scale 1.108, 1.06) | NO VERDICT | NO VERDICT (FRAGILE: n = 1.5 sizes) |
| alt 1.132e-10 | STILL FAILS | NO VERDICT (FRAGILE: scale 1.108, 1.06) | NO VERDICT | NO VERDICT (FRAGILE: n = 1.5 sizes) |
| Newton (stars only) | STILL FAILS | NO VERDICT (FRAGILE: scale 1.108) | STILL FAILS | NO VERDICT (FRAGILE: additive -15.9 km/s) |

## Power check (no data; `out/fjd1_power.out`)

The law separates from Newton by more than 0.1 dex in fibre sigma only where sigma_N is 15-45 km/s (log M* <= 9.5, or
R_e 3 kpc), below DESI's 50-60 km/s floor. Where sigma_N >= 60 km/s, dlog <= 0.089 (canonical) / 0.100 (alt), under
the 0.125 dex that the 0.25 dex mass offset alone moves Newton: **no absolute power** in any cell. Slope power
(self-calibrated at log M* 11 against the record's +15.9 km/s additive offset) passed in 3 of 30 cells, all at
R_e = 3 kpc, n = 1.5, by +0.010 / +0.016 dex: the gate said YES on a hair, so the data were graded as frozen.

## Data

FastSpecFit Iron v4.0, main/bright, the first 400 healpix files from group 100 (the first 100 left the low bins
at 0 / 1 / 5 galaxies, triggering the frozen expansion), 147,355 rows; extracted tables in `_external_data/fjd1_fastspec/`
(untracked; 69 MB; raw files deleted). sha256: bright400 `dbf482f9...6f2708`, bright100 `54bec4a8...dd4c1`.

## Key numbers (headline, law S canonical; residual = median log10(sigma_obs / sigma_pred) [95 %])

| log M* | N | median sigma_obs | pred law / Newton | law resid | Newton resid |
|---|---|---|---|---|---|
| 9.5-10.0 | 24 | 115 | 83 / 79 | +0.103 [+0.064, +0.194] | +0.125 |
| 10.0-10.3 | 91 | 120 | 107 / 102 | +0.060 [+0.047, +0.088] | +0.080 |
| 10.3-10.6 (ctrl) | 216 | 136 | 129 / 124 | +0.031 | +0.046 |
| 10.8-11.2 (anchor) | 426 | 178 | 169 / 165 | +0.024 | +0.037 |

The 9.0-9.5 bin holds one galaxy. Fibre-fraction sizes (n = 4): median R_e 0.8, 1.1, 1.4, 3.1 kpc from low to high
mass. These galaxies are compact, so the fibre sees 3-10 a0 and law and Newton differ by only ~0.02 dex in the
graded bins: the lane's real separation is below every bracket.

## Why the low bins are not what they seem (diagnostic, no word; `out/fjd1_direct_fit_fraction.out`)

FastSpecFit gives a direct fit (VDISP_IVAR > 0) for 96 % of quiescent galaxies at log M* 11 but 58 % at 10.0-10.3,
24 % at 9.5-10.0 and 4 % at 9.0-9.5; the rest carry a guessed value. The survivors have median sigma 115-120 km/s at
log M* 9.5-10.3: the cut selects on the dependent variable, so the rising residual toward low mass is what the
selection alone would produce. The frozen floor rule (share below 70 km/s) did not catch it, because the low values
are removed by VDISP_IVAR = 0, not pinned. The low-mass Faber-Jackson test is not reachable from this catalogue.

## Not checked

No blind twin; the author knew EUC5-A3's traps and the power table before the gate's thresholds were written.
IMF trends with mass are not bracketed. Tractor SHAPE_R is not in the catalogue; sizes come from FIBERFLUX/FLUX.

## Files

`FROZEN_CRITERIA.md`, `fjd1_power.py`, `fjd1_fetch.py` (from EUC5-A3), `fjd1_grade.py`, `file_list*.csv`, `out/`.
