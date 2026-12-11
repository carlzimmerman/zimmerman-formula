# SOB1 addendum A3: frozen criteria (discharge or sharpen R3-H and R4-H)

Carl's decision (2026-12-10). This file is committed alone, before any A3 Lean. Information only: it adopts nothing,
changes no gate word, and edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and L* stay FITTED.

Context. A2 proved the box minimiser's H^2_loc and the field equation a.e. on regions where |grad u| >= delta > 0
(R3-H). Classical regularity was left as R4-H. DRV1 rows S2b and S14b stay OPEN on these.

## Status words (one per residual)

- **R3-H DISCHARGED**: the a.e. strong form needs no lower bound on |grad u|.
- **R4-H DISCHARGED**: a C^1 representative is proved in Lean.
- **MODULO NAMED CLASSICAL THEOREM**: the residual is reduced to one named, published analytic theorem, stated as a
  Lean `Prop` in SOB1's own terms. Every hypothesis of that theorem that is checkable here is proved for form B.
- **STILL OPEN**: none of the above.

A discharge that adds a hypothesis on the data (rho), not on the solution, is reported as such. The added hypothesis is
named in the word.

## Targets

### N1: R3-H, the flux off and at nulls

- **N1-T1 `radial_coco`.** Let A(w) = a(|w|) w with a >= 0. Suppose g(t) = a(t) t is nondecreasing and L-Lipschitz on
  [0, inf). Then A is co-coercive:

      ||A p - A q||^2 <= L <A p - A q, p - q>   for all p, q.

  Route: the inequality is affine in c = <p, q> on [-|p||q|, |p||q|], so it reduces to the collinear cases, which are
  one-dimensional.
- **N1-T2 `formB_coco`.** Form B's flux mu(|w|/a0) w is co-coercive with L = 1. Hence SOB1's K.Df is co-coercive with
  L = 1/(4 pi G).
- **N1-T3 `nirenberg_flux`.** Take a co-coercive flux (L), a weak solution with rho = U r a.e. for some r in V
  (rho in H^1_0(Q)), and the cut-off data of A2. Then

      int eta^2 |D_h A(Grad a)|^2 <= (2 L N ||Grad a||)^2 + 2 L ||Grad r|| ||Grad a||,

  uniformly in h, with no set S and no lower bound on |Grad a|.
- **N1-T4 `strong_EL_ae_coco`, with `formB_strong_EL_ae_data`.** Under N1-T3's hypotheses, the flux's components are
  in H^1 on {eta >= 1/2}, and sum_l d_l A_l(Grad a) = rho a.e. on {eta > 1/2}. For form B:
  div(mu(|grad u|/a0) grad u) = 4 pi G rho a.e. on every interior region, nulls included.
- **Word.** If T1-T4 close: **R3-H DISCHARGED for the a.e. strong form (data hypothesis: rho in H^1_0(Q))**.
  Otherwise STILL OPEN, with the failing step named.
- **Not claimed.** H^2_loc of u itself at nulls. For p-type degenerate fluxes this is a separate question; the strong
  form does not need it.
- **Named alternative.** Dropping the data hypothesis (rho in L^2 only) is Cianchi-Maz'ya (2018). It is named, not
  used.

### N2: R4-H, a C^1 representative

- **N2-T1 `formB_lieberman_structure`.** g(t) = t mu(t/a0) = t^2/(a0 + t) satisfies g(0) = 0, g > 0 on (0, inf), and
  1 <= t g'(t)/g(t) <= 2 on (0, inf). These are Lieberman's (1991) structure conditions with delta = 1, g0 = 2.
  Proved in Lean.
- **N2-T2 `LiebermanC1` (a `Prop`, not an axiom).** Lieberman, Comm. PDE 16 (1991), Thm 1.7, specialised to SOB1's box.
  Suppose:
  - the flux is A(w) = (g(|w|)/|w|) w with N2-T1's structure;
  - a is a weak solution on Q with rho = 0 a.e. outside a set where it is essentially bounded;
  - U is open with closure in Q.

  Then there is phi in C^1(U) with phi = U a and grad phi = Grad a a.e. on U.
- **N2-T3 `formB_C1_of_lieberman`.** Assume `LiebermanC1` for form B's g. Then, for rho essentially bounded, SOB1's box
  minimiser has a C^1 representative on every U compactly inside Q, and on U it satisfies
  div(mu grad phi) = 4 pi G rho a.e. (with N1, when rho is in H^1_0).
- **Word.** **R4-H MODULO NAMED CLASSICAL THEOREM (Lieberman 1991, Thm 1.7)** if T1-T3 close. **R4-H DISCHARGED** only
  if a C^1 representative is proved outright (not expected). Otherwise STILL OPEN.

### N3: domains other than boxes

- Lipschitz domains by extension: attempted only if N1-N2 land fast. Otherwise **STILL OPEN**, named.

## MUTATE (predictions fixed now)

- **M-coco.** `nirenberg_flux` with co-coercivity weakened to monotonicity with constant 0 (FluxMon A univ 0). The
  twin's proof fails (exit != 0).
- **M-rad.** `radial_coco` with the hypothesis that g is nondecreasing dropped. The twin's proof fails.
- **M-g0.** `formB_lieberman_structure` with the upper bound 2 replaced by 3/2. The statement is false (t g'/g -> 2 as
  t -> 0), so the twin fails.
- **Controls.** Unmutated twins exit 0.

## Hygiene

- `lake build SOB1` with LEAN_NUM_THREADS=2, peak RSS <= 6 GB.
- Zero sorry. `#print axioms` = [propext, Classical.choice, Quot.sound] for every target. Named classical theorems
  enter only as `Prop` hypotheses, never as `axiom`.
- Never import ChainCert.
- Explicit-path commits. Push by replay limited to SOB1 paths. The lakefile is not touched (SOB1 is already a target).
- SOB1_SPINE_PATCH.md is updated, not applied. The verdict is given first.
