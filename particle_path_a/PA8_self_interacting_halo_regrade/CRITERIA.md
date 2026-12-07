PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA8 criteria: re-grade of the self-interacting dark medium (DS) on SPARC half A with a trusted numerical path

Committed alone before any DS row is graded by the new path. Lane id PA8 checked free (`ls particle_path_a/`; last
commit a8fb111597). Owner, coordinating chat, 2026-12-06, asked "Run the self-interacting re-grade now anyway, or after
the RV score?": "Run it now". kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing.

## 0. What was seen first (POST HOC in that sense)

PA7's DS rows (RESULT.md, ff1929bba1) were NOT TRUSTED, but their information-only numbers were seen before this file:
zero-scatter rms 0.0911 to 0.1198 on half A, none under the 0.0660 line. This design is therefore POST HOC in that sense.
The word is still registered here, and the trust checks below decide whether it can be given.

## 1. Physics inputs: unchanged from PA7 CRITERIA.md (52f831e5d2)

DS1 = 1 cm^2/g constant; DS2 = 3 / (1 + v^2/w^2)^2 cm^2/g, w = 200 km/s; rate, t_age 10 Gyr, Jeans core with the
galaxy's spherical baryon potential, matching at r1 (density and enclosed mass). SHMRs Moster 2013 / Behroozi 2013,
c(M) Dutton & Maccio 2014 / Duffy 2008 (PROVISIONAL), responses none / AC (Blumenthal), scatters 0.20 / 0.11 dex, seeds
7000 + k, 20 Monte Carlo draws. Grader: PA5's `fit_mean` / `pool` imported read-only (through PA7's `pa7.py`, also
imported read-only; nothing in PA7's folder is written). Gate T2.SPARC: rms <= 0.0660 and 0.50 <= U_median <= 0.80.

## 2. Numerical path (the only change)

- One radial path shared by D and DS, computed directly at every one of the grader's 91 Upsilon values (no
  interpolation across Upsilon). At the data radii, R >= r1 uses the outer profile evaluated exactly as D (analytic NFW;
  AC by the same bisection at R); R < r1 uses the Jeans solution. With no core (cross-section 0, or r1 below 1e-3 kpc)
  the prediction is D's by construction; checked to 1e-6 anyway.
- Jeans integration: Heun in ln r on 250 points from 1e-3 to 100 kpc; r1 updated inside the Newton loop from the
  current sigma0 (at most 40 iterations); converged if both matching residuals (ln M, ln rho at r1) are below 1e-4.

## 3. Branch rule and convergence rule (fixed before grading)

- Newton is started twice per case: low start rho0 = e x rho_out(r1), high start rho0 = e^5 x rho_out(r1). The adopted
  solution is the converged one with the LOWER central density (the cored branch). Reason: in the Kaplinghat-Tulin-Yu
  isothermal matching this is the branch continuously connected to the no-baryon / small-cross-section limit and the one
  used in their SPARC fits; the high-density branch is the core-collapse-like one. The high branch (where distinct, ln rho0
  differing by > 0.1) is reported as information: count and a graded row.
- A galaxy-by-draw case is unconverged if at any of its 91 Upsilon values neither start converges. Unconverged cases are
  never dropped silently: the row is graded with them on the NFW (D) fallback, and also with those galaxies removed; both
  numbers printed. A row is evaluable only if at most 2 % of its galaxy-by-draw cases are unconverged.
- Diagnostic: max jump of log g between neighbouring Upsilon values at any point, reported per row (branch-flip check).

## 4. Known answers and twins (before any word; a miss makes the DS grader NOT TRUSTED)

- KA1: form B law-only 0.056047 / 0.055826 (full) and 0.050746 / 0.051658 (half A), within 1e-6.
- KA2: the new D path reproduces PA7's four trusted zero-scatter D cells 0.1115, 0.0956, 0.1180, 0.1012 within 1e-6
  of PA7's stored values.
- KA3: DS at cross-section 0 returns D within 1e-6 (none and AC).
- KA4 mock: synthetic curves from the DS model itself (DS2, M-Du, none) at Upsilon 0.50 with one draw of the scatters
  plus Gaussian velocity noise eV, real half-A baryons. (i) No noise, no scatter: rms < 1e-6, U 0.50. (ii) A 1-D fit of
  d log M200 (step 0.05 over [-1, 1], c and Upsilon at truth) recovers the injected spread within [0.15, 0.25].
- Twins on DS2 M-Du none, zero scatter: halos shuffled (seed 11), cross-section x 100, G off by 1e3. A twin bites if its
  rms moves by >= 10 % relative or its word flips; one that does not bite is reported.

## 5. Words

Per row (set x combo x response) and footing: PASSES / FAILS T2.SPARC / NOT EVALUABLE, for zero-scatter and Monte Carlo
(median). Halo rows use no a0 and read the same on both footings; form B and the subset differ by footing. DS class word:
A ROW PASSES ON A AND B / NO REGISTERED ROW PASSES ON HALF A / NOT EVALUABLE (grader not trusted). Half B is read once,
only for rows that pass on half A, with that list committed first; otherwise it stays unread. A pass is not an adoption:
it would move PA6's T2.SPARC cell for DS from NOT EVALUABLE to PASSES (half A) and nothing else in PA6's table.

## 6. Information rows (POST HOC)

Form B beside every row; g_b(Upsilon 0.5) < 0.1 a0 subset per footing; oracle (M200 from the galaxy's own Vflat through
NFW V_max, then the DS core), zero scatter, none, both sets and both c(M); the per-galaxy fitted row is not recomputed
for DS (cost); PA7's fitted D (0.0249) is quoted.

## 7. House rules

One script `pa8.py`, stages cached and committed after each stage; at most 6 processes under 2 GB; `python3 -I -B`;
disk > 158 GB. Lean `PA8.lean` exit 0, `PA8_MUTATE.lean` must fail. Never confirms, supports, rules out, proves,
favours, closes, derived. kappa = 1/2 FITTED. Adopts nothing.
