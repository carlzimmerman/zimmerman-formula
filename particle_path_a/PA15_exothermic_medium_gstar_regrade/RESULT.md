PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA15 result: PA13's exothermic two-state dark medium, re-graded with a converged grid and PA12's joint gate G*

Criteria: `FROZEN_CRITERIA.md` (79a559306e, committed alone before any PA15 number). The synthetic diagnosis
`pa15_diag.out` was committed before it (17dd5c049a). Not blind; see the criteria. No departure was needed: every number
below is read under the frozen rules. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## Word

**SPARC half A, canonical footing: NO REGISTERED ROW PASSES ON HALF A.**
**SPARC half A, alt footing: NO REGISTERED ROW PASSES ON HALF A.**

All 8 rows (4 combos x Z / MC) FAIL G*. Every trust check passes, so this is a readable FAIL word, the first one this
medium has had. Half B stays blinded.

- **Not a fail shared with the law.** Every row fails the free-Upsilon part (T2.SPARC): free rms 0.172 to 0.183, with U
  pinned at the grid top 1.20. Form B passes that part (0.0507 / U 0.57 canonical, 0.0517 / U 0.52 alt).
- **The fixed-Upsilon part is shared.** The rows also fail it, at 0.277 to 0.324. Form B fails it too (0.1195 / 0.1056).
  G*'s line 0.0660 was not set for this lane. The rows read 2.3 to 2.7 x form B's fixed rms on canonical and 2.6 to
  3.1 x on alt.
- **Direction (criteria section 2 of PA13).** The fail is one of cores too EMPTY: 55 of 89 discs are fully evacuated at
  1 kpc, and Upsilon is driven to the grid top to replace the missing inner mass. PA13's approximations all leave more
  inner medium than full dynamics would, so this fail is strengthened, not weakened, by them.

## Trust table

| check | result | tolerance | verdict |
|---|---|---|---|
| K0 PA12 grader reproduces form B G* rows / PA7 D | diff 0.0 / 0.0 | 1e-9 / 1e-6 | pass |
| K1 sigma x 0 = PA7 D (4 combos) | diff 0.0 | 1e-6 | pass |
| K2 closed form vs RK4 | as PA13 | 1e-6 | pass |
| K3 f_esc vs Monte Carlo | as PA13 | 2e-3 | pass |
| K4 Hernquist / SIS integrators at n* | as PA13 | 1e-3 | pass |
| **K5 grid ladder, rung 6400 vs 12800** | **0.001126 dex** | **0.002 (unchanged)** | **pass, n* = 6400** |
| K6 planted pass under G* | free 0.0332 / U 0.50 / fixed 0.0340 | PASS G* | pass |
| K7 planted fail (+0.5 dex) under G* | free 0.0567 / U 0.62 / fixed 0.1675 | FAIL G* | pass (caught) |
| MUTATE: G* without its fixed part | K7 passes T2 alone (0.0567, U 0.62), run exits 1 | must miss | bites |
| Lean PA15.lean / PA15_MUTATE.lean | exit 0 / exit 1 | | pass |

**K5 fix.**
- PA13's miss (0.00214 at 3200 vs 6400) was a first-order grid error. The jump in rho_f sits at the v_th edge of the
  evacuated core, and the trapezoid integrates a jump to first order.
- One doubling of the grid brings it to 0.001126. The other combos read 0.001086 to 0.001124.
- The pooled rms moves by 1e-8 between 6400 and 12800 points (free 0.18108147 vs 0.18108148, fixed 0.29225585 vs
  0.29225586).

## Rows (n* = 6400; halo rows contain no a0, so they are the same on both footings)

| row | Z free / U / fixed | G* (T2 alone) | MC median free [16, 84] / U / fixed | frac pass | G* MC |
|---|---|---|---|---|---|
| B0 M-DM | 0.1811 / 1.20 / 0.2923 | FAILS (FAILS) | 0.1809 [0.1758, 0.1875] / 1.20 / 0.3001 | 0.00 | FAILS |
| B0 M-Du | 0.1725 / 1.20 / 0.2773 | FAILS (FAILS) | 0.1734 [0.1671, 0.1780] / 1.20 / 0.2836 | 0.00 | FAILS |
| B0 B-DM | 0.1833 / 1.20 / 0.3235 | FAILS (FAILS) | 0.1820 [0.1755, 0.1910] / 1.20 / 0.3309 | 0.00 | FAILS |
| B0 B-Du | 0.1752 / 1.20 / 0.3014 | FAILS (FAILS) | 0.1749 [0.1692, 0.1793] / 1.20 / 0.3083 | 0.00 | FAILS |
| form B canonical | 0.0507 / 0.57 / 0.1195 | FAILS (PASSES) | | | |
| form B alt | 0.0517 / 0.52 / 0.1056 | FAILS (PASSES) | | | |

**Low-acceleration subset** g_B(0.5) < 0.1 a0, Z rows, free / fixed:
- canonical: 0.359 to 0.372 / 0.543 to 0.599; form B 0.0769 / 0.1153.
- alt: 0.343 to 0.356 / 0.529 to 0.589; form B 0.0788 / 0.1178.

**Twins (M-DM, Z, G\*).**
- W (w -> infinity): +0.7 % free, +0.6 % fixed; does not bite.
- V (v_kick 50): -38.4 % / -31.3 %; bites. It lands on D, because the products are retained.
- S (sigma x 0 = D): -38.4 % / -31.3 %; bites. D itself still FAILS G* (0.1115 / U 0.41 / fixed 0.2009).

The kick makes the medium read worse than the collisionless halo it starts from.

**Outside claims (information).**
- Evacuation of M(<1 kpc) at Upsilon 0.5: median 0.999 (range 0.000 to 1.000), against the claimed 0.94 to 0.98.
- Graded residual: 0.172 to 0.183 dex, against the claimed 0.005 to 0.048.

## Early-types and clusters: INFORMATION (no gate in PA13's criteria; none added)

**Ellipticals.** QX5 `EL`: 7 systems at 2 / 4 / 8 Re, 21 points. The prediction is forward:
- Kroupa M*, then the PA7 SHMR, then c(M), then `halo_g` on the n* grid with Hernquist baryons.
- Read as mean log g_obs - log g_pred.

| combo | medium | D (sigma x 0) | plain law (QX18) |
|---|---|---|---|
| M-DM | -0.014 | -0.015 | +0.210 canonical / +0.189 alt |
| M-Du | +0.044 | +0.043 | |
| B-DM | -0.135 (2 of 7 M* past the SHMR table, clamped) | -0.136 | |
| B-Du | -0.077 (2 of 7 clamped) | -0.080 | |

In ellipticals the medium is the collisionless halo to <= 0.003 dex: the kick does not escape their deep potentials.
Its residual straddles zero (-0.135 to +0.044), where the law is short by +0.210 / +0.189. These rows are information:
- the M* are Kroupa against Chabrier-like SHMRs (about 0.05 dex);
- the B rows clamp;
- the observed masses are Humphrey's NFW fits.

**X-COP.** QX5 `XC`: 35 radii.
- The record has no stellar mass for a forward SHMR there, so there is no forward number.
- From PA13's depletion on the observed dark mass, the medium differs from a collisionless halo by Delta log g = -0.00001
  on average (most negative -0.00027 dex).
- So in clusters the medium is the collisionless halo. Whether that halo supplies the +0.467 / +0.435 the law lacks is
  the record's open PA6 question; this lane does not answer it.

**Together.** Only discs are graded, and there no row passes. Discs, early-types and clusters are not combined into one
word.

## Files

- `pa15.py`: imports `pa12.py` read-only (grader) and loads PA13's physics read-only (prefix of `pa13.py`).
- Outputs: `pa15.out` / `pa15.json`; `pa15_MUTATE.out` / `.json` (exit 1).
- Diagnosis: `pa15_diag.*`.
- Lean: `PA15.lean` and `PA15_MUTATE.lean`, with compiler output in `compile*.txt`.
- Commands: `run_commands.txt`.

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. Adopts nothing.
