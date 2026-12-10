# ELV1 addendum A2 — RESULT: field nulls and general domains

Lane ELV1, addendum A2, 2026-12-10. Carl's decision (2026-12-10). Criteria were frozen first
(`FROZEN_CRITERIA_A2.md`, committed alone). Information only; adopts nothing; changes no gate word.
kappa = 1/2 and 5.41 FITTED.

## Verdict, per residual

**Residual N (field nulls): PROVED (strong form, N3).** For phi C^2 and rho continuous on the closed box, form B's
functional is stationary iff div( mu(|grad phi|/a0) grad phi ) = 4 pi G rho at EVERY point of the open box. The
hypothesis grad phi != 0 is gone, and no measure-zero assumption on the null set is made
(`ELV1.D3.formB_stationary3_iff_all`). Neither of the fallback routes (regularised F_eps; nulls of measure zero) was
needed.

**Residual D (general domains): PROVED (D5).** The same holds on any bounded open set U in R^(n+1), nulls included:
for phi C^2 and rho continuous on the closure of U, form B's functional on U is stationary iff the field equation
holds at every point of U (`ELV1.D3.formB_stationaryU_iff`). No boundary regularity of U is assumed.

**S2b (3-D) as a whole: PROVED (PARTIAL).** The two named residuals of A1 are closed. What stays is named in advance
in the criteria and is not a field-null or domain issue:
- phi is assumed C^2 on all of R^(n+1) (not only near U); rho is continuous on closure U;
- U is bounded (the whole space with a condition at infinity is not covered);
- existence of solutions is not addressed (the theorem is "stationary iff the equation holds").

## What the null analysis found

- **Where the obstruction was.** Not in the action: its density is already C^1 on R (A1). As a function of
  s = |grad phi|^2, the flux coefficient Lambda'(s) ~ sqrt(s) is not differentiable at s = 0. That is form B's deep
  limit, mu(x) ~ x, the nu ~ y^(-1/2) end. As a function of the vector v = grad phi the flux is
  Jv(v) = mu(|v|/a0) v = |v| v / (a0 + |v|), with |Jv(v)| <= |v|^2/a0. Lean proves Jv is C^1 on Euclidean R^(n+1),
  with derivative 0 at v = 0 and |DJv(v)| <= 2|v|/a0 everywhere (`Jv_contDiff`, `Jv_hasFDerivAt_zero`,
  `fderiv_Jv_norm_le`). So the flux mu(|grad phi|/a0) grad phi is C^1 on all of R^(n+1) whenever phi is C^2
  (`flux_contDiff`), and A1's generic theorem applies with no condition on grad phi.
- **N4: a C^2 solution has no field null inside matter.** If phi is C^2 and stationary and grad phi(x) = 0 at an
  interior point, then rho(x) = 0 (`null_forces_vacuum`, box; `null_forces_vacuumU`, any bounded open U). The
  reason is DJv(0) = 0: at a null the divergence of the flux is zero, so the equation reads 0 = 4 pi G rho(x).
  Physically: at the centre of a galaxy with rho(0) > 0, form B's potential is not C^2. For a uniform core the deep
  limit gives g ~ sqrt(r) and phi ~ r^(3/2), which is C^1 and not C^2 (this example is worked by hand here; it is not
  in Lean). Newtonian gravity has no such restriction, because there the flux v -> v has derivative I, not 0. The
  mutation twin M-d checks exactly this difference.
- **N1: the weak form covers those centres.** For phi only C^1, stationarity is equivalent to the weak equation:
  the integral of ( mu(|grad phi|/a0) grad phi . grad eta / (4 pi G) + rho eta ) is 0 for every test eta. This holds
  at every point, nulls included, on boxes (`formB_weak3_iff`) and on bounded open U (`formB_weakU_iff`). So a galaxy
  centre is inside the variational statement in the weak sense, which is the strongest honest form there. Lean does
  not prove which C^1 solutions exist.

## How the general domain was done

The brief suggested boxes plus a partition of unity, or Mathlib's whole-space integration by parts. The second
route works directly, and no partition of unity is needed. A test eta has compact support inside U. So both
integral over U of J . grad eta and integral over U of eta div J are whole-space integrals of compactly supported
continuous functions (`integrable_of_zero_off`). Each coordinate is then Mathlib's
`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`, which needs J differentiable only on tsupport eta (`ibpU`).
The first variation uses compactness of closure U for the domination bound (`first_variationK`). The fundamental
lemma works on any open U (`fundamental_lemmaU`). Then `stationaryU_iff` is the generic statement for any C^1 density
L(|grad phi|^2) whose flux is C^1 on an open set containing U.

## Lean inventory (library ELV1, namespace ELV1.D3)

| item | theorem(s) | module |
|---|---|---|
| N2 flux C^1 | `Jv_hasFDerivAt_zero`, `Jv_hasFDerivAt`, `Jv_contDiffAt`, `Jv_differentiable`, `fderiv_Jv_norm_le`, `Jv_contDiff`, `flux_eq_Jv`, `muB_flux_eq`, `flux_contDiff`, `divV_formB` | Nulls3 |
| N3 strong form, box | `formB_stationary3_iff_all` | Nulls3 |
| N1 weak form | `formB_weak3_iff` (box), `formB_weakU_iff` (U) | Nulls3, Domain3 |
| N4 | `fderiv_flux_null`, `null_forces_vacuum` (box), `null_forces_vacuumU` (U) | Nulls3, Domain3 |
| D1-D4 | `first_variationK`, `ibpU`, `fundamental_lemmaU`, `first_variationU_EL`, `stationaryU_iff` | Domain3 |
| D5 | `stationaryU_lit_iff`, `formB_stationaryU_iff` | Domain3 |

## Hygiene

- `lake build ELV1` (LEAN_NUM_THREADS=2; lake 4.34 has no -j): success, 2854 jobs, no errors; the warnings are
  style linters only. On the final rebuild Nulls3 was replayed and Domain3 took 21 s; wall 36.9 s, peak RSS 2.91 GB
  (`elv1_a2_build.out`). A first full build took 20.4 s wall, with Nulls3 7.1 s.
- `#print axioms` on all 31 A2 theorems: propext, Classical.choice, Quot.sound only (`elv1_a2_axioms.out`).
- No sorry, no native_decide, no #eval in the A2 modules.
- MUTATE (`elv1_mutate.out`, all five twins re-run on the final library): ALL AS PREDICTED.
  - M-d: `Jv_hasFDerivAt_zero` with the Newtonian flux v -> v. The mutant fails at the norm bound; the control
    compiles.
  - M-e: `ibpU` with the hypothesis tsupport eta inside U dropped. The mutant fails at the three places that use it;
    the control compiles. The library does not prove the mutant claim false. It is false in general (a boundary
    term appears), but that is not formalized.
  - M-a to M-c from the earlier rounds still behave as predicted.
- No DRV1 file was edited. The A2 Lean is in two new modules, plus one line in the `ELV1.lean` root import.

## Departures

D15 to D17 in DEPARTURES.md.
