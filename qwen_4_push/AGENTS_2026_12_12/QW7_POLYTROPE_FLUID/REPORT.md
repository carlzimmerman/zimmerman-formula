# QW7_POLYTROPE_FLUID: REPORT

Criteria: `FROZEN_CRITERIA.md`, committed alone first (pushed a69f95b2a8). Departures D1-D2 are in `DEPARTURES.md`.
qwen_4_push wave 2026-12-12. kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled. This lane adopts
nothing and changes no gate word.

## Word: **NEW ASSUMPTION; FAIL** (both footings, not fragile)

**The mechanism.** A minority polytropic fluid with rho = rho_inf (1 + dPhi/(n c^2))^n: central mass that grows as
a POWER of the well depth. eps is fixed at the Ly-alpha cap (0.002976), and (n, c) are fitted on X-COP over
n in {1, 1.5, 2, 3, 5, 10, 30}.

**Slower growth makes it worse, not better.** X-COP's best fit improves steadily toward the isothermal limit and
fails at every index:

| n | 1 | 1.5 | 2 | 3 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|---|
| X-COP mean, canonical | +0.467 | +0.457 | +0.445 | +0.433 | +0.383 | +0.303 | +0.224 |
| X-COP mean, alt | +0.434 | +0.425 | +0.411 | +0.400 | +0.351 | +0.270 | +0.191 |

Best fit: n = 30, with c = 453 km/s (canonical) and 471 km/s (alt).

**Free eps (information only).** With eps free, n = 2 and n = 5 also run to eps = 1 and still fail
(+0.39 / +0.26 canonical).

| id | regime | canonical | alt |
|---|---|---|---|
| H1 | X-COP | **FAIL** +0.224 / 0.236 | **FAIL** +0.191 / 0.205 |
| H2 | G13a | **FAIL** 12/15 in all four cells. G-OUT-M3 is +2.27 / +1.98 / +2.07 / +1.74 (base +4.41 / +4.07); MID-T3 and MID-b stay over | **FAIL** 12/15. M3 is +1.29 to +0.77, but G-OUT-all overshoots, -2.35 to -2.56 |
| H3 | SLACS Chabrier | **FAIL** z -4.32 (dB about 3e-6) | **FAIL** z -3.96 |
| H4 | SPARC | PASS (unchanged) | PASS |
| H5 | KiDS (finite profiles) | PASS (d chi2 -0.04) | PASS |
| H6 | Ly-alpha | PASS (by construction) | PASS |
| H7 | BBN | PASS (w 1.7e-5 at z 4e8) | PASS |
| H8 | MW | PASS (1.6e-6 Msun/pc^2) | PASS |
| H9 | supply | **FAIL**: X-COP needs 50-117x its share (median 96) | **FAIL**: 55-128x (median 104) |

**Why it fails.**
- **Supply.** A component that is smooth on forest scales holds at most eps/Ob = 6.3 % of the baryons' collapsed
  region. The hydrostatic profile asks for about 100 times that. Mass conservation forbids it, at any index.
- **Shape.** Lower n spreads the response more gently over depth, but it then delivers even less at X-COP's radii.
  The isothermal limit came closest, and it overfilled (QW7_HYDROSTATIC_FLUID).
- **SLACS.** Lens centres are below c in every fit, so nothing reaches them.

**Fragility.** The neighbouring index, n = 10, also fails H1 and H3, so the word is not fragile.

## Checks

| check | result |
|---|---|
| KP1 n = 30 vs exp at 5 % (frozen) | **FAIL**, 0.71: the line was mis-set, see D1. Replacement: n = 1000 vs exp gives 0.043, PASS |
| KP2 n = 1 deep-MOND closed form | PASS, 1.65e-5 |
| KA1, KA2, K0 (CCC1 loaders, X-COP law, G10a, KiDS, G13a base, law = MMR1, K-zero) | all PASS |
| T1 eps -> 1e-12 | BITES (X-COP law alone) |
| T2 c/3 | **NO POWER**: at the Ly-alpha cap the fluid is too thin to move SPARC, KiDS or MW even at c/3 |

## Consequence

Together with QW7_HYDROSTATIC_FLUID, this closes the minority-fluid family numerically: isothermal, n = 1 to 30,
free or capped eps. Item 1 of `instructions_from_claude/06_25_IDEAS_TO_CLOSURE_2026_12_13.md` (QW8_SUPPLY_NOGO)
proposes making the supply bound a Lean theorem.

## Files

- `pf_solver.py`
- `pf_main.py`, `pf_main.out` / `.json`
- `pf_clusters.py`, `pf_clusters.out` / `.json`
- `run_*.txt`
