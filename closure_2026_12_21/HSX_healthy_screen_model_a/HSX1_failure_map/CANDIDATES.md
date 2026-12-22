# HSX1 CANDIDATES (written before any HSX1 script or number)

Lead's lane. Question Q1 of `../FROZEN_CRITERIA.md`: which four gates SHO30's healthy version of model A fails, by how much,
whether it is one mechanism or several, and whether the failure is forced by health or by the particular cure.

Method: read the record (SHO25, SHO30, SHO31, DCS1, C5_health, SFR1, FMC2); pin every deciding number to the line of the
output file that prints it; recompute from SHO30's own formulas the numbers that tie the failures to one parameter.

Planned computations (from SHO30's printed formulas only, nothing refitted):
1. The four rows: line, value canonical / alt, ratio to the line; the row's word on form B's card beside it.
2. Mechanism labels, fixed now: D (double count: a metric-coupled cold component inside bound systems while the law reads
   the total mass; DCS1's theorem) and R (relaxation: lambda lets the clock come to rest on the web, so the law switches on
   there; FMC2's geodesic state lost). Expected: G10, G11, G13 are D; G14 is R.
3. The moving-body response (1 + W) r / (1 - W r), r = (2 + 3 lambda) v^2 / (lambda c^2), with the law nu = 1/2 + sqrt(1/4 + 1/y):
   reproduce SHO30's 9.2e-4 (600 km/s, 0.01 a0) and 8.1e-3 (3000 km/s, 0.1 a0); then, at the growth bound lambda = 5.4e-6,
   the clock's wave speed sqrt(lambda / (W (2 + 3 lambda))) c at the web's field and the fastest body that keeps the law
   to 10 per cent. Expected: both far below galaxy speeds, so the moving-body and growth bounds are one conflict in one number.
4. Why the carrier left the clock: the clock-borne long-wave rate mu_K sqrt(lambda / (2 + 3 lambda)) against H at the smallest
   lambda that SHO25/SHO30 need for static energy (1.6e-6), at form B's mu_K.
5. Forced by health or by the cure: state which premise each mechanism needs (a k-independent lambda; a carrier that clusters
   like dust on galaxy scales) and whether the record contains any theorem that health (SFR1's H2) requires either.

Expected answer, written now: two mechanisms (D for three rows, R for one), both traced to the constant lambda K^2 cure, D
through the carrier that this cure forces off the clock; health alone (a bound on growth at k ell >= 1) is not shown by the
record to force a k-independent term. Whether another cure exists is HSX2's question, not this lane's.

Lean: one certificate for item 3's inequality (at lambda <= 5.4e-6 and W >= 9 the 10 per cent condition fails at 600 km/s),
with a twin in which every altered statement fails. Information only; no gate word moves; footings never pooled.
