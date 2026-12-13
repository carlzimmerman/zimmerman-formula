# DEPARTURES — QW4_GAMMA_LIMIT

Umbrella line: information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. Criteria `FROZEN_CRITERIA.md` (`31c937044c`), committed alone before any script, number,
Lean file or build output existed in this folder.

## D1 (statement-shape decision, printed in the criteria)

The frozen class takes the **conforming P1 cell-gradient lattice** with cell-volume weights as the primary family.
Reason: with constant cell gradients the gradient term of A8's `latE` is *exactly* the continuum gradient functional
of the interpolant (an integral of a piecewise-constant integrand), so the Gamma-limit proof needs no quadrature
hypothesis on the dominant term and no consistency hypothesis at all. This is a strict subset of the families A8's
own statement covers ("cell or face gradients"), and it is the subset for which the row's residual can be closed
without a printed extra hypothesis. The record's production discretisation (A10's face lattice) is then treated as
T8 with hypothesis H-CONS, verified numerically. Consequence: the row's residual is discharged for the P1 family
*as a theorem*, and for the production family *modulo H-CONS*.

## D2 (frozen prediction that failed; the frozen threshold is reported as FAIL and not repaired)

Criterion 4 froze "measured L^2 and energy orders >= 1.6" for the frozen (node-lumped) family. Measured: energy
0.993, nodal L2 1.032, gradient 0.964. The prediction was wrong: A8's source term is the node-lumped sum `<c,u>`, and
mass lumping costs one order in both the solution and the energy. The scripts keep the frozen thresholds and print
`FAIL` for them; the failure is not edited away, and `qw4gl_1d.py` exits on the statement-level checks only, with the
rate FAILs printed both in the run and in the summary line (REPORT.md §7). A **post-hoc** diagnostic (script section
B2, labelled post-hoc in the script and in the report) repeats the computation with a consistent source (the exact
integral of rho u_h): measured orders 1.995 / 1.954 / 1.007. So the cause is identified, the Gamma-limit statements
are unaffected (they are rate-free), and no number from B2 is used in any statement of a target.

## D3 (domain and data class narrowed; named)

The proof is for boxes Q in R^d with d in {1,2,3}, Lipschitz g and rho, and homogeneous Dirichlet data in the offsets.
R^3, non-box domains, L^2 data and densities without compact support are NOT covered (REPORT.md §9 O1, O3). This is a
narrowing of SOB1's `Box.aqual_existsUnique` data class (g, rho in L^2 there) and is stated as such; the functional
itself is the same object.

## D4 (the record's two lattices must not be conflated)

A8's `formB_lattice_existsUnique`/`formB_lattice_EL` hold for any linear family G_K, hence for both the cell-gradient
P1 lattice and the face lattices. But A8's R1/R2 *regression* energy (`drv1_a8_regress.py`'s `energy`) is the
**normal-only face field**, and its Gamma-limit is (1/2) int [f(|d_R u|) + f(|d_z u|)], not AQUAL: measured ratio
0.478295853 against the anisotropic prediction 0.478303059, an O(1) distance from 1 (REPORT.md §6.2, T9). So the
statement "the lattice energy converges to AQUAL" is FALSE for that family. The row's PROVED-DISCRETE evidence is
A10's variational solver, which minimises the **full** face field (F-A10), and that family does have Gamma-limit
constant 1 (measured 0.999939567 at n = 256). The lane records the distinction; it does not change any word.

## D5 (certification levels, mixing forbidden)

T1-T3 are Lean-certified (`QW4GL_Lattice.lean`, 29 theorems, standard axioms only, zero sorry). T4-T6 are
paper-grade: every classical lemma used (P1 interpolation error, nodal quadrature, Mazur/convex weak lower
semicontinuity, Kolmogorov-Riesz compactness, Scheffe) is stated with its hypotheses and proved in REPORT.md §4;
none is left as a named unproved input, and none is claimed to be in Mathlib. T8 is PROVED MODULO H-CONS with H-CONS
numerically verified, never claimed as a theorem. A reader who requires every line to be machine-checked should read
the lane word as PROVED (scope: finite-dimensional core) plus paper-grade variational analysis, which is exactly what
the criteria froze.

## D6 (Lean stretch target not built)

`affine_exact` (T7's Lean form) was frozen as a stretch target and was **not built**. With homogeneous Dirichlet data
at the right node, affine data must be written p(x - L) so that the last node vanishes; the statement reduces to a
finite-sum identity that is verified numerically to 2e-16 for every h (REPORT.md §7) but is not Lean-proved in this
build. Reported as NOT BUILT, not as proved.

## D7 (files and repository conventions)

Build from source into an empty folder outside the repository with the record's own `.lake/build` off `LEAN_PATH`
(SLP1 pattern, REPO depth 3 for this folder); `lakefile.toml` untouched; record sources hashed before = after
(4/4 unchanged); no absolute repository path in any committed output (paths in `.out` files are repo-relative);
`_scratch/` not committed. The Lean file's `dif_pos`/`dif_neg` uses produce deprecation warnings only (no errors, no
sorry); they are not rewritten to the newer names because the record's own modules use the same idiom.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
