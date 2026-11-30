# NEON06 AMENDMENTS

Criteria `CRITERIA.md`, sha256 5fd3fa70f78467c9a8ee951f1ee13d19fbbc35d8a9840d4e151cc63422d7bb19, frozen
2026-11-30T00:15:25Z.

## A0 (implementation, written after the criteria and before any number of this lane; found while setting up the
## sympy Hessian, before running it)

Criteria 4.1 grades the kinetic matrix "for every k > 0". In this reduction the clock's kinetic entry contains Phi
(w = -d_t theta - Phi - ...), so eliminating delta Phi by its constraint flips the sign of that entry for k below the
dust's Jeans wavenumber (k_J = mu_K, from FLH1's L1). That flip is present at v_* = 0 with no new term at all. It is the
dust's own Jeans instability, which grows at the gravitational rate sqrt(4 pi G rho_d), and is not a ghost. Read
literally, the criterion would fail the plain record theory and KA5 itself.

Implementation: health is graded in the ultraviolet, k -> infinity (k >> mu_K and k >> the gravitational scales). That
is where an indefinite kinetic matrix means ill-posedness (unbounded growth with k). The finite-k matrix is reported
for one radius per cell, to show where the Jeans flip sits. Nothing else in 4.1 changes.

## A1 (POST HOC as to timing: made after the reduced-grid development runs had printed numbers, before the graded run)

Two implementation faults, found in the development runs (`--quick`), were fixed. Neither is a choice: each makes the
code follow the derivation or the frozen text.

1. **Hill test sign.** The first development run built the dust's potential as Phi - v_*^2 B. The derivation (D2,
   `neon06_derive.out`) and the criteria give Phi_eff = Phi + v_*^2 B. With the wrong sign every cell read CLEARS,
   because the hill came from an attractive barrier. After the fix every cell read DEADLOCK on the reduced grid. The
   local force ratio R(r) was right in both runs (its sign was already the derivation's). The wrong-sign run is in
   effect a third twin, and it flipped the word.
2. **Grid of the q = 1 supremum.** The closed-form supremum over the family (criteria section 2) was sampled on a grid
   in t = Sigma B'/gamma_N that had no points between t = 1e-9 and t = 0.007. Where the positive range of t is narrow
   (beta/alpha small, near the peak of g_N), the grid members then appeared to exceed the supremum. The grid now has
   3000 log-spaced points from t = 1e-14 to 0.5 and 3000 from 1 - t = 0.5 down to 1e-12. After the fix no grid value
   exceeds it (`sup viol 0`).

Reporting added after the development numbers, none of it changing a word:
- where the dust-dominated maximum sits, and the largest finite value of the analytic bound there;
- the H9 window (v_* for which H9a and H9b pass in every KiDS cell) and the KRR1 passes, listed separately per member of
  B;
- the "least bad" Phase 2 configuration, with KRR1's deviations included in its metric.

Not done as A0 said: A0 promised the finite-k kinetic matrix at one radius per cell. That was not computed numerically.
The derivation gives it in closed form instead (`neon06_derive.out`, A0_jeans_flip): for the dust alone,
K_YY = mu^2 k^2/(k^2 - mu^2), so the flip sits at k = mu_K (a length of 0.11 pc) at every radius. No word depends on it.
