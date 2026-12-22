# HSX1 RESULT: SHO30's four failures come from two mechanisms with one root, the constant lambda of the cure

**Answer to Q1.** SHO30's healthy version of model A fails G10a, G11a, G13a and G14 on both footings. Three of these rows
(G10a, G11a, G13a) fail by one mechanism, the double count: the cold dark energy sits inside galaxies and clusters as
metric-coupled dust while the law reads the total mass. G14 fails by a second mechanism, relaxation: the -lambda K^2 term
lets the clock come to rest on the cosmic web, so the law switches on there. Both trace to the constant lambda. The
relaxation comes from lambda directly. The double count comes from it at one remove: any constant lambda large enough to
cure the short-wave growth makes a clock-borne cold component grow billions of times faster than the universe expands, so
the cold dark energy has to leave the clock and becomes dust. Health itself (SFR1's line: growth bounded at k ell >= 1) is
not shown anywhere on the record to require a term that acts at long wavelengths. **So the failure is forced by the cure
and the carrier that the cure requires, not shown to be forced by health.** Whether another cure exists is HSX2's question.

Information only. No gate word moves, nothing is adopted. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled
(canonical / alt). Criteria `../FROZEN_CRITERIA.md` (local b15be96468); this lane's `CANDIDATES.md` (local ebd67626f2),
both committed alone before any number.

## 1. The four rows (pinned to the record's output files by `hsx1.py`)

| row | line | SHO30, canonical | alt | times the line | form B's word | mechanism |
|---|---|---|---|---|---|---|
| G10a, SPARC scatter | 0.0660 dex | 0.1051 | 0.1199 | 1.59 / 1.82 | card row G10c FAILS; G10a met by the law alone (0.0541 / 0.0537) | D |
| G11a, KiDS lensing | chi2 73.68 | 1831.8 | 2514.4 | 24.9 / 34.1 | FAILS (199.1 / 195.8); on DCS1's grader without dust 127.0 / 95.1 | D |
| G13a, cluster shear | \|Z\| <= 2 | Z -19.90 | -22.37 | 9.9 / 11.2 | PASS (FRAGILE), worst cell +1.5456 / +1.5450 | D |
| (G13a beside) X-COP pull at R500 | measured | 1.96 x | 2.08 x | | clusters want 1.26 / 0.99 x baryons, not 5.41 | D |
| G14, growth at z = 2 | within 2 per cent | 4.36-5.77 x | 4.85-6.51 x | | PASS (5.41 fitted to the CMB) | R |

Sources: `SHO30_healthy_model_a/sho30.out` lines 66-87; `DCS1_decoupled_cold_sector/dcs1_g11a.out` lines 21-25 and
`dcs1_g13a.out` lines 3-6. G10a, G11a and G13a are DCS1's rows, carried by SHO30, not rerun by either lane.

**In words against form B's card:** two rows are lost outright (G13a and G14 go from PASS to FAILS). G10 and G11a already
read FAILS for form B and stay FAILS, with much larger misses (G10a joins G10c; G11a's chi2 rises about tenfold).

## 2. Mechanism D, the double count (G10a, G11a, G13a)

- Premise: the cold dark energy is a field that falls into bound systems like dust, and the law reads all the mass.
- DCS1 proved the consequence in Lean (`law_strict_mono`, `dust_raises_Lall`): the law is strictly increasing, so any
  dust inside a galaxy raises every prediction. On one grader, the dust raises G10a's scatter from 0.054 to 0.105 / 0.120
  and G11a's chi2 from 127 / 95 to 1832 / 2514 (`dust_raises_every_row`).
- Clusters show the size of it: with the law on they want 1.26 / 0.99 times the baryons in cold mass; the cosmic share
  gives 5.41.
- Why the dust is there: SHO30 had to take the cold component off the clock (section 4). Every separate carrier it tried
  that is heavy enough to grow structure falls into galaxies (S1-S4).

## 3. Mechanism R, relaxation (G14), and the moving-body line: one number

Both bounds act on the same constant lambda, through the clock's wave speed sqrt(lambda / (W (2 + 3 lambda))) c.

| | canonical | alt |
|---|---|---|
| growth at z = 2 within 2 per cent (law on in the web), lambda at most | 5.4e-6 | 5.4e-6 |
| the same with lambda alone (law off), at most | 1.3e-3 | (same run) |
| galaxies at 600 km/s in 0.01 a0, lambda at least (recomputed) | 9.20e-4 | 9.20e-4 |
| cluster members at 3000 km/s in 0.1 a0, at least (recomputed) | 8.05e-3 | 8.05e-3 |
| clock wave speed at the growth bound, in the web's field | 160 km/s (0.010 a0) | 151 km/s (0.008 a0) |
| fastest body that keeps the law to 10 per cent at that lambda | 46 km/s | 46 km/s |

A clock slow enough to stay free on the web is slower than the galaxies that move through it. The two bounds miss each
other by a factor of 170 (600 km/s) and about 1500 (3000 km/s). SHO30 prints 8.1e-3 for the second; the recomputed value
from its own formula is 8.05e-3, which rounds to that.

## 4. Why the cold dark energy left the clock

With the cold dark energy as the clock's own K(Q) charge (form B's way), long waves grow at mu_K c sqrt(lambda / (2 + 3 lambda)).
At the smallest lambda that SHO30 needs for positive static energy in a galaxy (1.6e-6) and form B's mu_K = 1e9 per Mpc,
that is 8.7e-9 per second: an e-fold every 3.6 years, 4.0e9 times H0. The record's bound for a clock-borne charge is
lambda <= 2 (H/mu_K)^2 = 1.0e-25. No constant lambda serves both.

## 5. What health asks, and what it does not

- SFR1's growth is unbounded in k because the filter divides the clock's negative charge by F(k)^2, which goes to zero at
  short waves. The record's line H2 asks only that the growth rate stay bounded.
- A constant lambda K^2 term does that, but it also acts at k -> 0. Every cost above comes from that long-wave action:
  the clock's slowness on the web (R), and the clock-borne instability that pushes the cold component into galaxies (D).
- Nothing on record shows that bounding the growth at k ell >= 1 needs a term that survives at long wavelengths. A cure
  that acts only at short wavelengths, or a static stabiliser with lambda = 0, is not excluded by anything read here.
  HSX2 tests that.

## 6. Certificates and checks

- `hsx1.py` exit 0, every check PASS (pins equal SHO30's quoted numbers; SHO30's two moving-body bounds reproduced to
  0.04 and 0.6 per cent). `MUTATE=1` (growth bound raised to 1e-2) fails `no_common_lambda` and `slow_clock`, exit 1.
- `HSX1.lean`, exit 0, standard axioms only: `moving_fails_at_growth_bound` (lambda <= 5.4e-6, W >= 9, 600 km/s: the
  moving-body condition fails), `clock_slower_than_galaxies`, `clock_borne_too_fast` (lambda >= 1.6e-6 and mu >= 1e6 H give
  a rate above H). `HSX1_MUTATE.lean`: all three altered statements fail, exit 1. Lean certifies that the conclusions
  follow from SHO30's formulas and numbers, not the formulas.

Files: `CANDIDATES.md`, `hsx1.py` (+ `.out`, `_MUTATE.out`), `HSX1.lean`, `HSX1_MUTATE.lean`, `compile.txt`,
`compile_MUTATE.txt`, `DEPARTURES.md`.
