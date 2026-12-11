# SOB1 addendum A8 result: existence for S2b on R^3 by renormalised box exhaustion

Carl's decision (2026-12-11). Criteria `FROZEN_CRITERIA_A8.md` were committed alone, before any A8 Lean, as
3c80328202.
- Information only: this adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.

## Verdict: S2b EXISTENCE ON R^3 is OPEN

Three steps are open. No single named theorem closes the route.

| step | status |
|---|---|
| 1. box problems with background grad Phi_0 | **PROVED** (`box_step`, using SOB1's `aqual_exists` / `aqual_weak_EL`, which take an arbitrary background g) |
| 2. bound uniform in n | **PROVED in the radial l = 0 model** (`uniform_bound_radial`; the constant 4/kappa^2 does not depend on the box radius), with `absorb` and `gauge_invariance`. **OPEN in 3-D**: needs the spherical-harmonic decomposition and the radial change of variables (A7 D30, D31) |
| 3. limit on every fixed box | Minty's trick **PROVED** (`minty_trick`), and the pointwise flux facts it needs at every background (`shift_coco`, `shift_strict`, `shift_coercive`). **OPEN**: the H^1_loc glue (below) |
| 4. the one compactness fact | **not the obstruction**: Rellich on a fixed box is already PROVED in SOB1 (`rellich : IsCompactOperator B.U`, Space.lean) |
| 5. A6's uniqueness class | **NOT MET**. C^1 holds modulo Lieberman (A3's Prop): Phi = Phi_0 + u solves the constant-coefficient equation, so A3 applies locally. The deep-MOND decay (\|u\| <= K/r, flux difference <= K/r^3) is not implied by the integral bound; a pointwise decay theorem is missing |

**Step 3's glue.** u_n lies in H^1_0(Q_n). Restricted to a fixed Q_m, it lies in H^1(Q_m), which has no boundary
condition. SOB1's spaces are per-box sine series with zero trace. Neither SOB1 nor Mathlib has:
- H^1(Q) without a boundary condition;
- a restriction map from H^1_0(Q_n) to H^1(Q_m);
- multiplication by a smooth cutoff on these spaces.

This is infrastructure, not one classical theorem, so no Prop is named for it.

Rellich-Kondrachov (Evans, PDE, 2nd ed., sec. 5.7 Thm 1, UNREAD) would carry the compactness on H^1(Q_m) once
that space exists. On H^1_0 it is already proved here.

## Lean (`SOB1/Exhaust.lean`, namespace `SOB1.EX`)

- **`box_step`.** For every box, every g in L^2(Q; R^d) and every rho in L^2(Q), there is a minimiser of
  int P(Grad a + g) + <rho, U a> that satisfies the weak EL. With g = grad Phi_0, Phi = Phi_0 + u solves form B's
  equation weakly in Q_n, with Phi = Phi_0 on the boundary.
- **`shift_coco`, `shift_strict`, `shift_coercive`.** The renormalised flux b -> gB(a+b) - gB(a), at every
  background a, is:
  - co-coercive with L = 1, i.e. Lipschitz and monotone;
  - strictly monotone;
  - coercive with A7's modulus.
- **`absorb`.** M <= C + D sqrt M implies M <= 2C + D^2. This is how the source bound closes the energy bound.
- **`gauge_invariance`.** A zero-monopole source does not see constants, so the l = 0 gauge v(0) = 0 is free.
- **`uniform_bound_radial`.** The l = 0 model of the box energy inequality is kappa int v'^2 <= int s v, where
  kappa = k/(8 a0) times 4 pi is the far-field weight from grad Phi_0 in t = ln(r/R0). With v(0) = 0 it gives
  int_0^T v'^2 <= (4/kappa^2) int_0^T s^2 (1+t)^2. The bound is uniform in T for any s with
  int_0^inf s^2 (1+t)^2 < inf, which is the source condition <r>^{3/2}(1 + ln_+) delta rho in L^2.
  - Proof: 1-D Hardy (A7) plus s v <= (kappa/8) v^2/(1+t)^2 + (2/kappa) s^2 (1+t)^2.
- **`minty_trick`.** Real inner-product space.
  - Hypotheses: T monotone and continuous along lines at a; a_n -> a weakly; T a_n -> chi weakly; and
    limsup <T a_n, a_n> <= <chi, a>.
  - Conclusion: T a = chi.

Checks:
- Lean: zero sorry; 8/8 targets use only the standard axioms (`sob1_a8_axioms.out`).
- `lake build SOB1` exits 0, peak RSS 3.11 GB (`sob1_a8_build.out`).
- MUTATE: M-absorb, M-gauge, M-minty and M-unif all AS PREDICTED (`sob1_a8_mutate.out`).

## Where S2b on R^3 stands

- A5: the bare variational route is NO-GO.
- A6: uniqueness is PROVED in the C^1 deep-MOND class.
- A7: coercivity is PROVED for form B's flux.
- A8: box step, l = 0 uniform bound and Minty are PROVED. Open:
  - the 3-D uniform bound (spherical decomposition);
  - the H^1_loc glue between boxes;
  - the decay class for A6.
