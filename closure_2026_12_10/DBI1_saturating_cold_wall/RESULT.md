# DBI1 RESULT: DeepSeek's DBI-saturating cold term (B2) is in OSP1's class, and its shape cannot hold the record's wells

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings never pooled.
Criteria `FROZEN_CRITERIA.md` (commit 3a935c01a9, committed alone before any script or Lean file). `out:N` = line N of
`dbi1.out`. Candidate: deepseek_push/ANSWER_2026_12_11.md section B2 (untrusted handoff, read as data).

## The words

- **Step 1: COVERED BY OSP1/OSP2** (out:34), both footings. The DBI c_s^2 is a function of the cold density alone, so DBI
  is a member of OSP1's barotropic class, and its bell shape (stiff near rho_*, soft above) is exactly OSP1's named T3
  static loophole. Non-monotonicity does not take it out of OSP1's class. OSP2's density overlap, as written, does not
  decide a pure cold-density key (its n column used FLH1's quadratic profile); OSP1 does, and this lane closes the
  loophole for the DBI shape without OSP1's H, L or F.
- **Overall: EXCLUDED** (out:35). Rows: the KiDS host-well row (log M_b 10.45, 10.7, 10.9) and the SPARC well row
  (v >= 190 km/s), against the record's forest cap. Conditional on ASSUMPTION E (well edge at today's mean cold
  density) and OSP2's reading of the well rows.
- **Gates (BBN, CMB, forest, G11a, G13a, the 1-D spiral collapse test): NOT EVALUABLE.** The lane stopped at step 1,
  as frozen. No (q_max, rho_*) fit was needed: T1 holds for every pair.

## T1 (Lean): the DBI depth bound

`DBI1.lean`, `depth_bound`. Take the record DBI on the held static clock (CODEX mixed_clock, KR1), with
Q = 1 + eps s(w), s(w) = w/sqrt(1+w^2), eps = q_max = lambda_D^(-1/2). Then the depth a well can hold from its edge
w_e to the forest density w_F = R w_e is c^2 ln(Q_F/Q_e). Suppose the forest cap holds: c_ad(w_F) <= c_F = 13 km/s.
Then

  c^2 ln(Q_F/Q_e) < c_F^2 (R^2 - 1)/2,

for every eps > 0, every scale rho_* and every R > 1. `depth_bound_B2` proves the same for B2's own eps -> 0 form.

- The proof uses three facts: ln y <= y - 1; (1 + eps s_F) s_e <= (1 + eps s_e) s_F; and, with a = sqrt(1+w_e^2) and
  b = sqrt(1+w_F^2), R a b - b^2 < (R^2-1)/2, which holds because the squares differ by (R^2-1)^2/4.
- Build: 7 theorems, axioms [propext, Classical.choice, Quot.sound] only, 0 sorry, 0 errors or warnings
  (`dbi1_axioms.out`). The MUTATE twin (bound (R^2-1)/4) fails to compile at `geom` (`dbi1_mutate.out`).
- `dbi1_sympy.out` re-derives every formula used from K: Q(w), c_ad^2, h = c^2 ln(Q/Q_e), and the B2 limit.
- The bound is sharp. On 1e5 random points at a saturated cap, max depth/bound = 0.9999999997 (out:5; DEPARTURES 1).
- **Meaning.** The DBI enthalpy is bounded (the record's pole). Its forest-allowed part below n_F cannot exceed
  c_F^2 (R^2-1)/2. A well deeper than that holds the forest density n_F somewhere inside it, or has no static solution
  at all. At n_F, mu(n_F) >= 17.02 per Mpc, but the well rows need mu <= 1.00 / 0.765 per Mpc (KiDS) or 7.08 / 5.62
  (SPARC). In speed terms, they need c_s(n_F) >= 221 / 289 km/s (KiDS) or 31 / 39 km/s (SPARC), against <= 13 km/s
  (out:9, 21).

## T2: the record's wells (canonical / alt identical in word)

B(27) = (248.0 km/s)^2 = 61,516 (km/s)^2. B(20.3) = (186.2 km/s)^2 (out:6).

| well (record) | D canonical / alt (km/s)^2 | R = 27 | R = 20.3 | rescue needs edge <= x today's mean |
|---|---|---|---|---|
| KiDS EW2 host log M_b 9.4 | 19,798 / 21,730 | HOLDS | HOLDS | 1.76 / 1.68 |
| KiDS log M_b 10.45 | 74,476 / 81,696 | CROSSES | CROSSES | 0.91 / 0.87 |
| KiDS log M_b 10.7 | 99,907 / 109,587 | CROSSES | CROSSES | 0.79 / 0.75 |
| KiDS log M_b 10.9 | 126,245 / 138,475 | CROSSES | CROSSES | 0.70 / 0.67 |
| SPARC v 30 / 50 / 80 km/s | <= 20,182 | HOLDS | HOLDS | >= 1.74 |
| SPARC v 120 km/s | 57,088 / 54,361 | HOLDS | CROSSES | 1.04 / 1.06 |
| SPARC v 190 km/s | 176,294 / 169,457 | CROSSES | CROSSES | 0.59 / 0.60 |
| SPARC v 300 km/s | 521,731 / 504,686 | CROSSES | CROSSES | 0.34 / 0.35 |

- KiDS depths are CODEX's EW2 potential drops between sampled radii, which are lower bounds on the depth from the edge.
- B2's own pair, rho_* = 2 rho_c0, holds at most (130.7 km/s)^2 in the eps -> 0 form. Over eps in the record's exact
  form the maximum is (157.6 km/s)^2 (out:7). That is below every CROSSES well and below the SPARC v 120 well. So
  "spirals stay on the low-u branch" fails from v of about 120 km/s on the candidate's own numbers.

## Controls (all pass)

- K0: n_F = 6.1335e-26 / 6.1329e-26 kg/m^3 and mu_F = 17.024 / 17.023 per Mpc, matching OSP1 (out:9, 21).
- K1: a planted well at 0.5 B(27) reads HOLDS (out:33).
- MUTATE numeric (c_F x 100): every well reads HOLDS, the word flips to EVADES, exit 1 (`dbi1_num_MUTATE.out`).
- SI check from a separate script: relative difference 0 (`dbi1_si_check.out`). Peak RSS 58 MB.

## Fixed paragraph

- **What this does not cover.** The statement is about a cold term that is a function of the cold density alone, on
  one held static clock. It rests on the forest cap (record), on ASSUMPTION E and on OSP2's reading of the well rows. It
  does not cover a cold term with a second variable, a clock that is not static, or a well whose surroundings sit below
  0.67-0.91 x today's mean cold density (the rescue column). It derives nothing about rule 6.
- **Already in the record.** DBI was in the record before this lane:
  - KR1 FAIL (galaxies capture the dust).
  - The non-monotone c_s^2 (RETRACTIONS 2026-08-19, sf08).
  - The pole and D0's 597 (km/s)^2 lapse budget (CODEX mixed_clock).
- **What is new.** The depth bound c_F^2 (R^2-1)/2 is uniform over every (q_max, rho_*), proved in Lean. It closes
  OSP1's T3 loophole for the DBI shape without H, L or F.
- **Gate words.** No gate word changes. kappa = 1/2, 5.41 and L* stay FITTED.
