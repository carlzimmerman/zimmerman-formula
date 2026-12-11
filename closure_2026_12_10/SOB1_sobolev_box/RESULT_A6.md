# SOB1 addendum A6 result: S2b on R^3, the uniqueness route

Carl's decision (2026-12-11). Criteria `FROZEN_CRITERIA_A6.md`, committed alone before any A6 Lean as 0dca52ba9e.
Information only: this adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2,
X = 5.41 and L* stay FITTED.

## Verdict

| question | word |
|---|---|
| uniqueness on R^3 (C^1 weak solutions; difference -> 0 at infinity; \|w\| \|flux difference\| <= K \|x\|^-(2+eps)) | **PROVED** |
| form B's flux meets the hypotheses (continuous, monotone, strictly monotone) | **PROVED** |
| S2b on R^3 | **OPEN (existence step)**: stated as the Prop `ExistsR3`. Not an axiom, not proved, not a named classical theorem. |

In plain words:
- Two solutions of form B's field equation on all of R^3 with the same source are the same function, provided both
  are C^1, they approach each other at infinity, and the product of their potential difference and their flux
  difference falls faster than 1/r^2.
- Deep-MOND solutions of the same mass satisfy the last condition with room to spare: about 1/r times 1/r^3,
  i.e. 1/r^4.
- So given existence (`ExistsR3`), there is exactly one solution in the deep-MOND decay class
  (`existsUnique_modulo`). Existence itself is still open.

Checks:
- Lean: zero sorry; 7/7 targets use only the standard axioms (`sob1_a6_axioms.out`).
- `lake build SOB1` exits 0, peak RSS 3.19 GB (`sob1_a6_build.out`).
- MUTATE: M-lim, M-strict and M-eps all AS PREDICTED (`sob1_a6_mutate.out`).
- Two Lean witnesses prove the M-lim and M-strict statements false (D27).

## Why route (b), not (a)

Route (a), Perron-type barriers, needs three things that are missing here:
- **Barriers that pin the decay.** For a non-spherical rho, the spherical bracketing densities have masses
  M_- < M < M_+, and their deep-MOND tails differ in the coefficient of log r.
- **Box problems with non-zero boundary data.** SOB1 has only H^1_0.
- **Monotone convergence in H^1_loc(R^3).** Mathlib has no Sobolev spaces on R^3.

Route (b) needs only C^1 functions, compactly supported C^1 test functions, and Lebesgue integrals on R^3, all of
which Mathlib has.

## Lean (`SOB1/Unique.lean`, namespace `SOB1.R3U`)

- **`WeakSol A rho u`.** u is C^1, and int (D phi)(A(D u)) = - int rho phi for every C^1 phi of compact support.
  Fluxes act on covectors D u.
- **`cutoff` (U1).** One `ContDiffBump`, scaled. eta_R is C^1, takes values in [0, 1], equals 1 for |x| <= R and 0
  for |x| > 2R, and |D eta_R| <= C/R. D eta_R = 0 inside the ball of radius R and outside radius 2R.
- **`unique_R3` (U2).** Test with phi = eta_R w. Then:
  - int eta_R <Dw, D> = - int w (D eta_R)(D).
  - The right side is at most vol(B_2R) (C/R) K R^-(2+eps) = 8 C K vol(B1) R^-eps, which tends to 0.
  - If the continuous, non-negative integrand <Dw, D> were positive at some x0, the left side would stay at least
    (its value/2) vol(B(x0, delta)) > 0, a contradiction.
  - Strict monotonicity then gives Du1 = Du2, so w is constant (`is_const_of_fderiv_eq_zero`), and the limit at
    infinity makes the constant 0.
- **`gB_inj`, `AB`, `formB_unique_R3` (U3).**
  - AB p = K.Df(Riesz p), i.e. SOB1's form-B flux applied to the gradient.
  - Monotonicity comes from SOB1's co-coercivity (`formB_Df_coco`).
  - Strictness: co-coercivity turns a zero pairing into equal fluxes. g(t) = t^2/(a0 + t) is strictly increasing,
    so gB is injective, and therefore the gradients are equal.
- **`InClass`, `ExistsR3`, `existsUnique_modulo` (U4).**
  - The class is |u - uref| <= K/|x| and |A(Du) - A(Duref)| <= K/|x|^3 for |x| >= R0. These are the deep-MOND
    orders: w ~ 1/r, and the flux difference is about |grad u| |grad w| ~ 1/r^3.
  - Two members of the class satisfy U2 with eps = 2.
- **`mlim_witness`, `mstrict_witness`.**
  - A = 0, rho = 0: u = 0 and u = 1 both solve, so without the limit hypothesis uniqueness fails.
  - u = 0 and u = a bump both solve, with difference -> 0 and A = 0 monotone, so without strictness uniqueness
    fails.

## What remains

Existence on R^3 is not proved:
- A5 proved the variational route NO-GO.
- SPINE2 reports that the monopole-subtracted operator is not coercive.
- Route (a) needs Sobolev machinery that Mathlib lacks.

The uniqueness theorem fixes what "the" solution means once one exists: it is the only C^1 solution in the deep-MOND
decay class.
