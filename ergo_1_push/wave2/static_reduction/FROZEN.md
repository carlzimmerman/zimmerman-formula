# W2A `static_reduction` — FROZEN question, premises, targets, kill conditions

2026-12-30. Lane W2A of ERGO1 wave 2. **Information only; adopts nothing; moves no gate
word.** `kappa = 1/2`, `5.41` and `L*` are FITTED; the canonical (`a0 = 9.3603e-11 m/s^2`)
and alternative (`a0 = 1.1312e-10 m/s^2`) footings are always computed and reported
separately and are never pooled. Cold dark energy is a field component, never a particle.
No data are read. This page states the targets before the lane's graded results are
assembled; the statements below are what `W2A_All.lean` prints axioms for.

## 1. Question

What is the exact spherical static sector of the record's calm-charge form
(`closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md`, sections 3-4), with the
threshold `D0` and the `eps` term kept? In particular:

1. Reduce the full record relation
   `E = 0` below `D0`;  `D = max(D0, E/(1+E)) + eps E` above it, with
   `D = g_c/a0`, `E = g/a0`, `g = g_N + g_c`,
   to the familiar outer-branch law `g_N = g^2/(a0+g) - eps g`, and state exactly when that
   law is and is not the full relation.
2. State exactly where a calm static algebraic solution exists, where it is unique, and
   where the algebraic rotation-curve prescription is invalid.
3. Separate the spherical one-body reduction (which is algebraic) from the non-spherical
   AQUAL equation `div[mu(g/a0) g] = -4 pi G rho_ordinary`, `mu(x) = x/(1+x) - eps`; do not
   claim a pointwise variational principle for discs.
4. Prove the explicit footing identity
   `a0_canonical = sqrt(Omega_Lambda) c H0 / Z` under the flat-Friedmann premise, while
   the alternative footing uses `rho_crit`; keep the two footings separate.

## 2. Premises (record, to be verified not assumed)

* `D = g_c/a0`, `g = a0 E(D)`, `g = g_N + g_c` (`g_N = G M(A)/A^2` in spherical symmetry).
* `E = 0` for `D < D0`; `D = max(D0, E/(1+E)) + eps E` above threshold.
* `D0 = 0.0741 H(z)/H0` (value 0.0741 today), `eps = 0.003`.
* `mu(x) = x/(1+x) - eps`; general body: `div[mu(g/a0) g] = -4 pi G rho_ordinary`.
* `a0 = kappa c sqrt(G rho)` with `kappa = 1/2`; canonical `rho = rho_Lambda`
  (dark-energy density), alternative `rho = rho_crit`.
* Flat Friedmann: `rho_crit = 3 H^2/(8 pi G)`, `rho_Lambda = Omega_Lambda rho_crit`.

Assumed parameter range for the algebraic targets: `a0 > 0`, `0 < eps < D0 < 1`
(record: `eps = 0.003 < D0 = 0.0741`). `D0` is treated as fixed at each z.

## 3. Definitions frozen in `W2A_Algebra.lean` / `W2A_Spherical.lean` / `W2A_Footing.lean`

```
rhs D0 eps E        := max D0 (E/(1+E)) + eps*E
Constitutive D0 eps D E := 0 <= E  /\  (D < D0 -> E = 0)  /\  (D0 <= D -> D = rhs)
Static a0 D0 eps gN D E := Constitutive /\ 0 <= D /\ gN = a0*(E - D)
Ec D0               := D0/(1 - D0)
Dthr D0 eps         := D0 + eps*Ec
gNthr a0 D0 eps     := a0*D0*(D0 - eps)/(1 - D0)
mu eps x            := x/(1+x) - eps
outerLaw a0 eps gN g := gN = g^2/(a0 + g) - eps*g
Gfun p E            := p.a0*(E - rhs p.D0 p.eps E)
fluxDiff p g gN r   := r^2*(mu(g(r)/a0)*g(r) - gN(r))
Z                   := 2*sqrt(8*pi/3) = 4*sqrt(2*pi/3) = sqrt(32*pi/3)
rhoCrit G H         := 3*H^2/(8*pi*G);   rhoLambda G H Om := Om*rhoCrit G H
```

## 4. Frozen targets (what the Lean build must capture on standard axioms only)

T1 **Outer-branch identity (algebra).** For `E >= 0`:
`a0*(E - (E/(1+E) + eps E)) = (a0 E)^2/(a0 + a0 E) - eps*(a0 E)`.
(`outer_identity`)

T2 **Outer-branch iff.** For `Static gN D E` with `D0 <= D`:
`outerLaw gN (a0 E) <-> Ec <= E`, and equivalently `outerLaw <-> gNthr <= gN`.
(`outerLaw_iff`, `outerLaw_iff_gNthr`)

T3 **Threshold branch.** For `Static gN D E` with `D0 <= D` and `D <= Dthr`:
`E = (D - D0)/eps`, `D = D0 + eps E`, `gN = a0*((1-eps)E - D0)`. For `D < Dthr` the
outer law is false; the exact defect is
`(a0 E)^2/(a0 + a0 E) - eps*(a0 E) - gN = a0*(D0 - E/(1+E)) > 0`.
(`transition_E`, `transition_form`, `outerLaw_false_below`, `outer_defect`,
`outer_defect_pos`)

T4 **Active branch is strictly increasing; unique inverse.** `E |-> Gfun E` is strictly
monotone on `[0, oo)` with `Gfun 0 = -a0 D0` and `Gfun Ec = gNthr`; for every
`gN >= -a0 D0` there is exactly one `E >= 0` with `Gfun E = gN`, given explicitly by the
piecewise function `Eactive` (linear on `gN <= gNthr`, positive quadratic root on
`gN > gNthr`); `(rhs Eactive, Eactive)` is `Static`.
(`Gfun_strictMonoOn`, `active_unique`, `active_exists_unique`, `Eactive_spec`,
`active_is_static`)

T5 **Complete branch classification.** For `0 < gN` the `Static` solution is unique;
`E < Ec <-> gN < gNthr`, `E = Ec <-> gN = gNthr`, `Ec < E <-> gNthr < gN`. For
`0 < E` one has `D0 <= D` and `D = rhs E`, `gN = Gfun E`. For `E = 0` one has
`0 <= D <= D0` and `gN = -a0 D`. A `Static` solution exists iff `gN >= -a0 D0`; for
`gN < -a0 D0` none exists; for `-a0 D0 < gN <= 0` there are (at least) two distinct
`solutions: the active one (`E > 0`) and the dead one `(D, E) = (-gN/a0, 0)`.
(`branch_summary`, `static_pos_E`, `static_E_zero`, `static_no_below`,
`static_exists_iff`, `static_unique_pos`, `dead_branch`, `static_two_of_neg`)

T6 **mu-form.** For `g >= 0`, `mu(g/a0)*g = g^2/(a0+g) - eps g`; the record's
`mu(x)=x/(1+x)-eps` is the outer-branch constitutive function only.
(`mu_flux_eq`)

T7 **Spherical reduction.** If the radial flux difference
`r |-> r^2 (mu(g(r)/a0) g(r) - gN(r))` is continuous on `[0, R]` for every `R > 0`,
vanishes at `0`, is differentiable on `(0, oo)` and has zero derivative there, then
`mu(g(r)/a0) g(r) = gN(r)` for every `r > 0`; and then `outerLaw gN (g r)`. This is the
exact sense in which the nonlocal field equation reduces to the algebraic relation in
spherical symmetry. (`spherical_reduction`, `outerLaw_of_spherical`)

T8 **Non-spherical boundary (exact counterexample).** On `R^2 \ {0}` with
`a0 = 994/503`, `eps = 3/1000`, the vortex fields
`gN = (-y, x)/s`, `g = 2 gN`, `s = sqrt(x^2+y^2)`, satisfy
`|g_N| = 1`, `|g| = 2`, `mu(|g|/a0)*g = gN` exactly; both are divergence-free
(`d_x gN_1(.,4) + d_y gN_2(3,.) = 0`), and `g` has curl `2/5 != 0` at `(3,4)`. Hence the
pointwise algebraic field is not a gradient field and is not the static AQUAL field
`g = -grad Phi`. (`vortex_norm`, `vortex_mu`, `vortex_div`, `vortex_curl`,
`vortex_not_curl_free`)

T9 **Footing identity.** With `Z^2 = 32 pi/3`:
`a0 = (1/2) c sqrt(G rho_Lambda)` implies `a0 = sqrt(Omega_Lambda) c H / Z`;
`a0 = (1/2) c sqrt(G rho_crit)` implies `a0 = c H / Z`;
the two satisfy `a0_can = sqrt(Omega_Lambda) a0_alt`;
`a0 = (1/2) c sqrt(G Lambda/(8 pi G))` implies `a0^2 = c^2 Lambda/(32 pi)`.
(`Z_sq`, `a0_canonical`, `a0_alternative`, `footing_ratio`, `a0_canonical_Lambda`)

## 5. Explicitly not claimed (negative scope, to be preserved in RESULT.md)

* No theory, no covariant completion, no gate word; no data; no fit.
* No pointwise variational principle for discs or any non-spherical source; the record's
  `W(|P|)` is a local piece and the AQUAL equation is a nonlocal elliptic equation. We
  prove the spherical reduction and the failure of the pointwise field for the vortex;
  we do not claim a disc free-energy minimisation.
* No derivation of `D0`, `eps`, `kappa = 1/2`, `Omega_Lambda`, `H0`; the footing identity
  is algebraic under the flat-Friedmann premise.
* No claim that the calm static solution is stable, dynamical, or realised by a galaxy.
* The `eps -> 0` plateau "at `D0` any `E` from 0 to the value just above" is not the
  `eps > 0` relation: for `eps > 0` the relation at `D = D0` forces `E = 0`.
* `1/(D0 - eps) = 14.0647` is arithmetic only and is not used.

## 6. Method

1. Write the definitions and the targets above in Lean 4 (`W2A_Algebra`, `W2A_Spherical`,
   `W2A_Footing`); `W2A_All` prints axioms for all 34 named theorems; `build.py` compiles
   every file from source in an empty temporary directory against the pinned Mathlib
   (Lean `v4.34.0-rc2`), rejects `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/
   `opaque`/`implemented_by`/`extern` outside comments, and requires every axiom list to
   be a subset of `{propext, Classical.choice, Quot.sound}`.
2. `W2A_MUTATE.lean` holds 12 deliberately false twins, each a theorem block whose proof
   attempt uses a true target; each must fail inside its own block (the build maps error
   line numbers to theorem blocks).
3. `static_reduction_numbers.py` recomputes the thresholds, both-footing numbers, the
   branch table, the footing identity and the vortex example in exact rational and float
   arithmetic, with no data and no Lean.
4. `RESULT.md` and `results.json` assemble the verdicts; `build.out` and
   `static_reduction_numbers.out` are the captured outputs; source hashes are in
   `results.json`.

## 7. Kill conditions (from the wave-2 brief, plus lane-specific)

* If any target T1-T9 is not proved, or turns out false: report FAIL, not a patch.
* If the full `max(D0, .)` relation cannot be reduced to the claimed branch conditions.
* If the spherical law is presented as the disc equation, or a pointwise variational
  principle is claimed for discs.
* If the outer-branch law is used below threshold without the `E >= Ec` / `gN >= gNthr`
  condition.
* If any proof uses `sorry`, an axiom beyond the three standard ones, or a forbidden
  token; if any false twin is accepted.
* If the footings are pooled, or the `sqrt(Omega_Lambda)` factor is omitted from the
  canonical footing.
* If `D0`, `eps`, `kappa`, `Omega_Lambda` are presented as derived.

## 8. Expected failure modes

* Boundary coincidence at `E = Ec` / `gN = gNthr`: strict inequalities hold only off it;
  the outer law holds at the boundary.
* The recorded `mu(x) = x/(1+x) - eps` fails below threshold (the constitutive slope is
  linear there; the `mu`-form PDE is the outer branch only).
* The calibration mismatch in `D0 > eps` is required for the thresholds we use: the
  monotonicity of `Gfun` on `[Ec, oo)` needs `eps < D0(2 - D0)`, which follows from
  `eps < D0 < 1`.
* Numerical values of the quoted footings are 4-5 digits: the implied
  `Omega_Lambda = (a0_can/a0_alt)^2 = 0.6847006553` reproduces the quoted footings to
  `3.1e-6` relative; this is rounding, not a test of the identity.
* A finite-difference or grep-only check of derivatives/curls is not a proof; the Lean
  targets are the proof.

## 9. What would change the verdict

* A proof that the pointwise algebraic field solves the static AQUAL equation for a
  non-spherical source (it would contradict T8's curl obstruction, which is exact).
* A derivation of `D0`, `eps`, `kappa = 1/2` or `Omega_Lambda` from the action (outside
  this lane).
* A stable, dynamical, or disc realisation of the calm branch (outside this lane).
* A different constitutive relation than the record's (a new theory, not this reduction).

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
