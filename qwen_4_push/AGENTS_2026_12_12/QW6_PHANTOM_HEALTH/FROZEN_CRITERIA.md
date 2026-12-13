# QW6_PHANTOM_HEALTH — FROZEN CRITERIA (committed ALONE, before any script, number, Lean file or capture)

Lane QW6_PHANTOM_HEALTH, qwen_4_push wave 2026-12-12. This file is written and committed before
the lane holds any script, number, result, Lean file or capture. It is not edited after the run;
corrections go to `DEPARTURES.md` append-only.

Standing: kappa = 1/2, the share 5.41 and L* are FITTED, never derived; footings never pooled
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 — this lane prints no footing-dependent
quantity and never pools them); adopts nothing; changes no gate word.

---

## 0. The question, frozen

Claude E1 step 1 (`instructions_from_claude/01_OPEN_QUESTIONS.md` §E1, STEER of 2026-12-12), the
GLM watcher's phantom-fossil mechanism (`glm_suggestions/02_BREAKTHROUGH_PHANTOM_FOSSIL.md`) and
the QW5_QCD_DE_JOIN background (commit `e2cdbab8de`; criteria `5f9dc38863`).

**The rule under test (no data are graded in this lane).** While `w_DE(z) < -1` — which on the
join's own arm A1 is `z > z_cross = 0.630542`, with `w(0) = -0.95473`, `w(1) = -1.11030`,
`w(2) = -1.55994`, `w(3) = -2.04792` — the scalar's effective sound speed squared is negative; the
resulting instability grows fastest at the smallest scales; the scalar therefore POOLS in massive
wells during the phantom era and the pooled amount freezes at `z < z_cross`.

**The frozen question.** Does any named cut-off bound that instability's amplification at a finite
scale **and** leave the record's own S14b / G8 health conditions intact?

**Frozen outcomes (exactly one of three).**
- **HEALTHY CUT-OFF** — a candidate satisfies §2 (i) ∧ (ii) ∧ (iii) below, with the cut-off scale
  stated as a number derived from the candidate's own term, and the algebraic step certified in
  Lean under the record's conventions.
- **NO-GO** — no candidate does. Pre-registered hard stop: the rule dies, **no data are graded**,
  no pooling rule is frozen, SLACS / X-COP / G13a / KiDS are not read in this lane.
- **OPEN (exact missing computation)** — the question cannot be decided without a computation that
  is not on the record; the missing computation must be named exactly.

## 1. The record's perturbation equation, frozen as the lane's convention

The record already contains the linear perturbation equation for the scalar. It is quoted here so
that the lane cannot invent its own:

- `DRV1.Scalar` (`fable_independent_2026/lean_2026/DRV1/Scalar.lean`, S14b addendum A2):
  `reduced_scalar` eliminates the two constraints of KM1's 3×3 system and leaves the mode
  `A ω^2 - B k^2` with `A = (8 + 12 eps)/eps` and `B = 4 (2 - alpha)/alpha`;
  `scalar_healthy` proves `A > 0`, `B > 0` and `c_s^2 = B/A = eps (2 - alpha)/(alpha (2 + 3 eps)) > 0`
  for `eps > 0`, `0 < alpha < 2`; `ghost_if_eps_neg` proves `A < 0` for `-2/3 < eps < 0`.
- `ELV1.D3` (`fable_independent_2026/lean_2026/ELV1/Morawetz4.lean`): `km1_energy_conserved` is the
  same sector in spacetime form, **`A psi_tt = B Laplacian psi`**, with energy density
  `e = (1/2)(A psi_t^2 + B |grad psi|^2)`; `morawetz_neon_bulk` (the no-growing-mode estimate)
  requires `A, B > 0`.
- `ELV1.FRW` (`fable_independent_2026/lean_2026/ELV1/FRW.lean`): the background is the record's
  perfect fluid, `p = w rho`, with `rho' + 3 H (rho + p) = 0` a *conclusion* of `nabla_mu T^{mu nu}
  = 0` on flat FRW; `lambda_rho_const` is the `w = -1` case.

**Frozen reading.** The lane's perturbation equation is the record's own quadratic form,
`A psi_tt = B Laplacian psi` (equivalently `A ω^2 = B k^2`), in an FRW background with the record's
own measure, i.e. `psi'' + 2 H psi' + c_s^2 k^2 psi = 0` in conformal time, `c_s^2 = B/A`. The
effective sound speed squared IS `B/A` in this convention; nothing else is used. The two principal
coefficients are the record's; the lane may relocate the phantom sign between them but may not
change their product's sign convention.

**The dictionary from `w_DE` to the coefficients (frozen, with its exact status).** For a single
scalar the record's conventions give, exactly,
`rho + p = 2 X P_,X` and `c_s^2 = P_,X/(P_,X + 2 X P_,XX)`; the record's `B` is the coefficient
of `(grad delta-phi)^2` and its `A` the coefficient of `(delta-phi-dot)^2`. Hence:
- `w_DE < -1` (NEC violation, `rho + p < 0` with `rho > 0`) forces `P_,X < 0`, i.e. `B < 0`, on the
  no-ghost branch; on the ghost branch the sign sits in `A < 0` instead. Either way the product
  `A*B < 0`, and `c_s^2 = B/A < 0`.
- This dictionary is a **reading**, not a join output: the join's `w(z)` is a background quantity and
  QW5's own REPORT §11 item 5 records that "a QCD-DE perturbation sector is absent by construction".
  The lane must report both the reading's consequences and the fact that the join alone does not
  supply `c_s^2(z)`.

**The second, independent reading the lane must also compute (the record's own fluid route).**
`p = w rho` plus the record's continuity equation gives the adiabatic sound speed
`c_a^2 = dp/drho = w - (1/3) (dw/d ln a)/(1 + w)`, which is a function of the join's own `w(z)`
alone. Its sign must be tabulated over the phantom era; it is NOT assumed to equal `w`.

## 2. What "cuts the instability off" and what "health intact" mean — frozen, operational

A candidate **passes** iff all three hold.

**(i) EXISTS A FINITE CUT-OFF.** The candidate yields a number `0 < k_max < infinity`, derived from
its own term (no fitted number, no data), such that every comoving mode with `k > k_max` is
non-growing (`omega^2 >= 0`), while modes with `k < k_max` are the ones the mechanism uses.

**(ii) THE POOLING SURVIVES WITH A COMPUTABLE AMPLITUDE.** The linear amplification at the scales
the fossil mechanism invokes is bounded: the growth exponent
`E(k) = integral_{z_cross}^{z_max} |c_s(z)| k d eta`, `d eta = dz / H(z)`, must satisfy
`E(k) <= 1` at the frozen pooling wavenumbers
`k_gal = 1/(10 kpc) = 100 Mpc^-1` and `k_cl = 1/(1 Mpc) = 1 Mpc^-1`
(comoving; `H(z)` from the join's own Eqs. 16-17, both word arms A1 and A2 computed and printed
separately). A candidate whose cut-off lies BELOW a pooling wavenumber (so that the pooling scale is
stable) fails (ii): the fossil then cannot form at the well scale at all.

**(iii) S14b / G8 HEALTH INTACT.** On the whole phantom era, with the record's own coefficients:
`eps > 0`, `0 < alpha < 2`, hence `A > 0`, `B > 0`, `c_s^2 > 0` (the hypotheses and conclusion of
`DRV1.scalar_healthy`), and the Morawetz bulk's `A, B > 0` side conditions hold. Health is graded
as a sign condition on the record's own quantities; nothing is re-derived.

**Frozen thresholds.** `E <= 1` (amplification `<= e`) at both pooling wavenumbers is the bar for
(ii); the numbers `100 Mpc^-1` and `1 Mpc^-1` are frozen here, from 10 kpc and 1 Mpc comoving. The
amplification is reported as `log10` of the growth factor, and as the exponent itself, at the frozen
grid `k/Mpc^-1 in {1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3, 1e6}` for `|c_s| in {0.1, 1}`.

## 3. The four named cut-off candidates — exact pass / kill conditions

**(a) A gradient term with its coefficient taken from the action.**
Question frozen: does the action's own gradient term impose a finite, Jeans-like `k_max`?
- PASS requires (i): a `k_max` derived from an action coefficient, finite, with the mode stable
  above it AND unstable below it (a genuine band).
- The lane must derive the dispersion in the record's convention and state whether the coefficient
  is `k`-independent. A `k`-independent gradient coefficient cannot produce `k_max`; a mass term
  produces `k_Jeans = m/|c_s|` whose unstable set is `k > k_Jeans` (an IR cut, the wrong direction);
  only a higher-derivative `k^4` term with a positive coefficient produces
  `k_max = |c_s|/sqrt(c_4)` (a UV cut) — and then `c_4` is a NEW coefficient with the dimensions of a
  length squared, which must be reported as a new postulate if the action does not carry it.
- KILL: no action coefficient yields a finite `k_max` in the required direction; a cut-off that
  requires a new coefficient not in the action fails (a) as stated ("from the action").

**(b) The finite duration of the phantom era.**
Frozen computation: integrate the growth over the phantom era from `z_cross` (= 0.630542 on A1,
0.743323 on A2) to `z_max`, with `z_max in {3, 10, 100, 300}` (`z_max = 3` is the join's own
word-bearing range; larger values are labelled extrapolation, QW5 F8). `eta_ph(z_max)` printed for
both arms, with a convergence line (`z_max` doubled).
- PASS requires (i) a finite `k_max` AND (ii) `E(k) <= 1` at both pooling wavenumbers. A finite
  total duration alone bounds `E(k)` at each fixed `k`; it is a cut-off only if it produces a
  `k_max`. The frozen test is exactly: does a finite `eta_ph` give a finite `k_max`, and is that
  `k_max` above or below the pooling wavenumbers?
- KILL: the amplification is finite at fixed `k` but unbounded over `k`, and/or the `k_max` that
  makes `E <= 1` lies below the pooling wavenumbers.

**(c) The expansion rate and Hubble friction.**
Frozen computation: the damped rate `Gamma(k) = -H + sqrt(H^2 + c_s^2 k^2)` (conformal-time
friction `2 H` in the mode equation `psi'' + 2 H psi' + c_s^2 k^2 psi = 0`) against the free rate
`|c_s| k`, at `z = 1`, `2`, `3` and `k in {1, 10, 100} Mpc^-1`.
- PASS requires (i): friction must produce a `k_max` (a scale above which no growth survives), not a
  rate reduction.
- KILL: `Gamma(k)/ (|c_s| k) -> 1` as `k -> infinity` for every fixed `H`, i.e. friction never
  removes the growth; a reduction of the rate is not a cut-off.

**(d) The record's own G8 / S14b health conditions.**
Frozen computation: instantiate the record's conditions (`eps > 0`, `0 < alpha < 2`, `A > 0`,
`B > 0`, `c_s^2 > 0`, Morawetz's `A, B > 0`) and test them against the phantom branch's required
sign (`c_s^2 < 0`, or `A < 0`).
- PASS requires (i) and (iii): the health conditions must themselves bound the instability at a
  finite scale while remaining satisfied.
- KILL: the conditions are incompatible with the phantom sign (`c_s^2 < 0` and `0 < c_s^2` cannot
  both hold), so they cannot be a cut-off — they exclude the regime.

**Cross-candidate theorem the lane must test (frozen as the decisive structural test).** For any
cut-off of the form "unstable for `k < k_max`, stable above", the amplification at the largest
unstable wavenumber is `>= exp(k_eff * eta_ph * |c_s|)` with `k_eff = min(k_max, k_pool)`.
Therefore (i) ∧ (ii) can hold together only if `k_max * eta_ph * |c_s| <= 1`, i.e.
`k_max <= 1/(eta_ph |c_s|)`, which is BELOW any well scale. The lane must print
`1/(eta_ph |c_s|)` in `Mpc^-1` and as a comoving wavelength, and compare it with `k_gal`, `k_cl`.

## 4. Words (exactly these; nothing else)

`PROVED (scope)` / `PROVED MODULO <named step>` / `OPEN (step)` / `REFUTED` / `NOT EVALUATED` /
`STATEMENT FALSE`, plus the lane outcome `HEALTHY CUT-OFF` / `NO-GO` / `OPEN`.
A REFUTED candidate must carry the exact closed-form reason and the number that kills it. The
absence of a cut-off is a result; it is not reported as a failure of the lane.

## 5. Controls (must PASS / compile)

- **C1 — the w = -1 marginal control: ZERO GROWTH.** At `w = -1` exactly the record's `p = -rho`
  case (`ELV1.FRW.lambda_rho_const`) has constant `rho`, and the mode equation with `c_s^2 = 0`
  gives no growth: the numerical integration must return amplification `= 1` to `1e-9`, and the Lean
  control (`c_s^2 = 0` ⟹ `omega^2 = 0` for every `k`) must compile. This is the pivot of the rule:
  marginality, not a cut-off, is what `w = -1` supplies.
- **C2 — the record's healthy band.** `eps > 0, 0 < alpha < 2` ⟹ `A > 0, B > 0, c_s^2 > 0`
  (a re-instantiation of `DRV1.scalar_healthy`); numerically `c_s^2 > 0` at
  `(eps, alpha) = (1,1)` (value `1/5`, matching QW4_HEALTH_CONST C-I), and the ODE with
  `c_s^2 = +1` must show no growth at `k = 100 Mpc^-1`.
- **C3 — the join reproduction.** The join's own `Model` (imported read-only from
  `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py`) must reproduce the committed
  `w` values at `z = 0, 0.5, 1, 2, 3` for A1 and A2 and the crossing `0.630542` to the printed
  digits; a mismatch stops the lane.
- **C4 — the record's algebra.** `A(1,1) = 20`, `B(1) = 4`, `c_s^2 = 1/5`; `A`, `B`, `c_s^2` are
  reproduced from the record's formulas, not from this lane's own symbols.
- **C5 — ODE convergence.** The mode integration at `k = 100 Mpc^-1` with the step halved must
  agree to `1e-6` relative in the exponent.
- **C6 — the analytic exponent.** The ODE amplification at `k = 100 Mpc^-1` must agree with
  `exp(k * eta_ph * |c_s|)` in the exponent to the accuracy WKB allows (frozen: the two exponents
  within 5 % of each other for `k >= 10 Mpc^-1`), and the ODE must be the one used everywhere.

## 6. Twins (each must FAIL on content; each numerically exits 1; each Lean twin fails to compile)

- **T1 — flip the sign of `c_s^2`.** The twin asserts `c_s^2 > 0` on the phantom branch (numerically
  `c_s^2 := +|c_s|^2`; in Lean the assertion `0 < cs2 eps alpha` for `-2/3 < eps`, `eps < 0`,
  `0 < alpha < 2`). Must fail: the record's own formula gives `c_s^2 < 0` there, and the flipped ODE
  shows no instability, so the lane's own growth check cannot pass.
- **T2 — drop the gradient term.** The twin asserts the instability survives with the gradient term
  removed (`c_s^2 := 0`; in Lean the no-cut-off statement with `B := 0`). Must fail: with no gradient
  term there is no gradient instability, amplification `= 1`, so the assertion is false.
- **T3 — infinite phantom era.** The twin asserts that with the phantom era extended to infinite
  duration the amplification is bounded uniformly in `k` (numerically: `z_max -> infinity`,
  assertion `sup_k log10 A(k) <= 1`; in Lean: `exists C, forall k, exp (k * tau) <= C` with
  `tau > 0`). Must fail: for every finite `tau > 0` and every `C` there is a `k` that violates it.

If a twin PASSES, the criteria are wrong and `DEPARTURES.md` must say so.

## 7. Files this lane will produce (nothing outside its own folder)

`FROZEN_CRITERIA.md` (this file, committed alone), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`qw6_health.py` + `qw6_health.out` + `QW6_PHANTOM_HEALTH_results.json`, `twins/` (numeric twin
captures and the Lean twins), `twins/controls/`, `QW6PhantomHealth.lean`, `build_qw6.py` and its
captures (`qw6_build.out`, `qw6_axioms.out`, `qw6_twins.out`, `qw6_anchors.out`). `_scratch/` stays
untracked and is not committed. No absolute repo path in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
