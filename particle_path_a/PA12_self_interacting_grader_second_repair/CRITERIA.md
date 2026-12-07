PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA12 criteria: second repair of the self-interacting dark medium (DS) grader, then DS on SPARC half A

Frozen, and committed alone with `DIAGNOSIS.md` and `pa12.py` before any DS residual on real galaxies is computed by
the repaired grader. Never edited after; departures go in separate files, labelled pre- or post-result. Not blind
(PA7, PA8 and PA10 numbers known). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing.

## 1. Physics inputs: exactly PA7 / PA8 / PA10

- Sets: DS1 = 1 cm^2/g; DS2 = 3 / (1 + v^2/w^2)^2 cm^2/g with w = 200 km/s.
- Age 10 Gyr. Moster / Behroozi SHMR; Dutton-Maccio / Duffy c(M) (PROVISIONAL).
- Responses none / AC. Scatters 0.20 / 0.11 dex; Monte Carlo seeds 7000 + k, 20 draws.
- All 91 Upsilon values, 0.30 to 1.20.
- Grader: PA5 `fit_mean` / `pool`.
- Fallback where no valid matching exists: the D halo, counted.

## 2. Repairs (see `DIAGNOSIS.md`)

- (1) Solver `solve12`: two-dimensional cell bracketing on a 32 x 105 table, Newton from the 6 lowest-rho0 candidate
  cells, and acceptance rules (max residual < 1e-6, r1 <= r200, 0.04 <= sigma0 / V_peak <= 4, central mass inside
  0.01 kpc < 1 % of M(r1)). The lowest-rho0 accepted root is adopted.
- (2) Radial grid 1e-3 to 1000 kpc, 145 points.
- (3) Joint gate G*: T2.SPARC (free Upsilon: rms <= 0.0660 and 0.50 <= U_median <= 0.80) AND rms at fixed Upsilon 0.5
  (bulge 0.7) <= 0.0660. Form B is graded by G* beside every row.

## 3. Solver controls (must pass, else NOT EVALUABLE)

- S1, fast vs exhaustive. On 160 random (galaxy, row, Upsilon) cases (seed 12), compare `solve12` with the exhaustive
  search (sigma0 / V_peak 0.04-4, 96 columns; offsets -6 to 26 in steps of 0.05; Newton from every candidate cell; same
  acceptance). The two must agree (same root within 1e-4 in ln rho0, or both unsolved) in >= 159 of 160 cases.
- S2, independent integration. At the first 40 cases of S1 that `solve12` solved, re-integrate the isothermal equations
  with an independent ODE solver (DOP853, rtol 1e-10). The worst matching residual must be <= 0.01. Disclosed: 0.0065
  was seen before freezing.
- S1 MUTATE twin: the offset window narrowed to -4..0 must FAIL S1 (`pa12.py MUTATE`).

## 4. Trust checks: PA10's T1-T6, definitions, mocks, seeds and thresholds unchanged

- T1: the zero cross section returns D within 1e-6 (none and AC).
- T2: per row, >= 99 % of (galaxy, Upsilon, draw) matchings solved. A row failing T2 is NOT EVALUABLE, on the zero
  scatter and on the Monte Carlo (each counted).
- T3: mock recovery of injected 0.10, 0.20 and 0.30 dex (DS2 M-Du none, Upsilon 0.5, seeds 9100 / 9200 / 9300),
  deconvolved within +- 0.03.
- T4: the planted pass (seed 9400) must PASS the grader, G*.
- T5: the planted fail (halo masses +0.5 dex) must FAIL the grader, G*.
- T6: on real half A, DS2 M-Du none at zero scatter, the twins cross section x 10, c +0.3 dex and abundance +0.3 dex
  must each move the free-Upsilon pooled rms by >= 5 %.

The grader is trusted if S1, S2, T1, T3, T4, T5 and T6 pass and at least one row passes T2. Only then is any DS word
read; the Monte Carlo is run for T2-passing rows only.

## 5. Words (halo rows use no a0, so each word holds for both footings; form B beside, per footing)

- Per row: PASSES / FAILS G* (zero scatter; Monte Carlo median rms, U_median and fixed-Upsilon rms, with the pass
  fraction) / NOT EVALUABLE (T2). The free-only T2.SPARC word is printed beside it.
- Class:
  - DS PASSES ON HALF A: some row passes on both the zero scatter and the Monte Carlo median.
  - NO REGISTERED DS ROW PASSES ON HALF A.
  - NOT EVALUABLE: grader not trusted, or no evaluable row.
- Half B stays unread whatever happens. A pass stops the lane and goes to the coordinating session; it is not an
  adoption.

## 6. Information (no word)

- Form B's G* on half A and on the g_b < 0.1 a0 subset; the g_b < 0.1 a0 subset for every DS row.
- The D halo on the same row.
- The unsolved count by reason.
- An outside model's UNVERIFIED claim (isothermal Jeans SIDM at 3 cm^2/g with full M200 / c200 scatter gives 0.167 dex
  scatter) is set beside the DS2 Monte Carlo rms as a comparison only. It is not a record number and is not adopted.

Never confirms, supports, rules out, proves, favours, closes, derives. One process tree (Pool 8, nice 15), preemptible
by stage. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
