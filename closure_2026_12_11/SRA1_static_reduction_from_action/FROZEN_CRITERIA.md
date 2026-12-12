# SRA1 — FROZEN CRITERIA: the static reduction of action (A) to the law, from the action's own density, in Lean

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any SRA1 proof file, build script or result.

## Why

The chain's step from the covariant action (A) to the static density L_static, from which FPC1 A5 derives the law,
is cited (FPC1 `CHAIN.md`, `FROZEN_CRITERIA_A5.md`; GCW1 `TRUSTED_BASE.md`). The citation is to a computer-algebra
check (JOINTS J3). The design for this lane read that check: it starts from the weak-field form
L = -(1/(2K))[(grad Phi)^2 + J] + mu_K^2 Phi^2/(2K) - rho Phi and verifies algebra on it. It does not start from a
metric, a volume element, the clock, the curvature or the field P. So the record has no computation of the static
reduction from (A) itself. This lane does that computation in Lean, as far as it can be done exactly, and states
what is left.

## Setting

The record's chart and densities, nothing new: chart x = (t, r, theta, phi), domain `BHS1.A6.D6 U` (r in an open
set U of positive radii, sin theta > 0); the matter density `BHS1.A6.Ldens` of (A); the Hilbert density `HIL1.LEH`;
the jet `FEQ1.cj`. The configuration is static, spherical, in isotropic gauge:

    G^ab = diag(-1/N(r)^2, 1/B(r)^2, 1/(B(r)^2 r^2), 1/(B(r)^2 r^2 sin^2 theta)),  clock tau = t,
    P = (0, p(r), 0, 0),  multiplier lam any field,

with N, B smooth (the `∞` level) and positive on U. The law's function is the record's
W(s) = (a0^2/K)[-s/a0 - ln(1 - s/a0)] on 0 <= s < a0.

## Frozen statements

`SRA1_Defs.lean` (SHA-256 1b71026c11078c6e4fa04fa6b36ed7298b9ddb1ed3265dfbfa31f3f0b9734c63) and the 44 statements
of `SRA1_STATEMENTS_FROZEN.txt` (SHA-256 82012ae5026757e0edc67349bc6c7e74cc9175f6d5f4387347d879c3b28ced2b), each to
be proved with its statement unchanged (compared by script, from `theorem` to `:= by`). Both files compile with exit
0 against the record (every proof `sorry`). In words:

- **A. Exact matter density** (12): the configuration is a background; exact values of the volume factor, Q, the
  unit normal, the acceleration, |P| and Pi; `Ldens_static`: the matter density of (A) equals
  sin theta x N B^3 r^2 [mu^2 (1/N - 1)^2/(2K) + p N'/(N B^2) - W(K|p|/B) - gam F(Pi)] for every W, F, gam and lam;
  the multiplier density vanishes; a witness (N = 2 - 1/(r+1), B = 1 + 1/(r+1)); the P equation's density on the
  configuration.
- **C. Exact Hilbert density** (5): the Ricci scalar in closed form; `LEH_static`: the Hilbert density equals
  sin theta x [a total r-derivative/(4K) + r^2 (4 N'B' + 2 N B'^2/B)/(4K) - Lam N B^3 r^2/(2K)]; its flat-slice and
  no-slip forms; a witness value.
- **B. The P slot and the Legendre step** (13): the derivative of the matter density along P at any jet with P not
  null, for general W and for the law's W; on the configuration the radial P equation holds exactly when
  p = p* = (B/K) a0 y/(a0 + |y|), y = N'/(N B); the one-variable Legendre inequality with its equality case; so the
  matter density is at most its value with P eliminated, with equality only at p*, and that value carries
  (a0^2/K) h(|y|/a0), h(u) = u - ln(1 + u): the law's function.
- **D. Link to FPC1 A5** (10): the total density of (A) on the configuration is sin theta x [total derivative +
  reduced density], exactly; with p = p* and N = 1 + Phi, B = 1 - Phi the reduced density is exactly
  r^2 [A5's L_static(Phi, Phi') with density slot -Lam/K + Rem(Phi, Phi')]; Rem vanishes at Phi = 0, is bounded by
  40 |Phi| times the leading terms on |Phi| <= 1/2, and is not zero (-11/96 at a test point); adding baryons moves
  A5's density slot; A5's spherical Euler-Lagrange equation with slot rho_b - Lam/K is the law's equation with the
  mass term and a source -Lam r^2.
- **E. The P and multiplier equations of the chart action** (4): for every smooth compactly supported variation of
  all four P slots and of lam on the chart (metric and clock held, gam = 0, the law's W), the derivative of the
  action difference exists and equals the integral of the P and multiplier densities; it vanishes for every such
  variation exactly when lam = 0 and p = p* on the chart; the variation class has a member non-zero in every slot at
  any chart point; on the witness with p = 0 some variation has a non-zero derivative.

The design's computer-algebra check (`sra1_check.py`, `sra1_check.out`) and the lead's own check from the metric
(`sra1_lead_check.py`, `sra1_lead_check.out`: Ricci scalar, divergence split, Legendre step, the law's interpolation,
the weak-field identity at 2,000 random points, the remainder ratio at 200,000 points: worst 5.7486) are committed
with these criteria. They are checks of the statements, not proofs.

## Words

Per block, then joined with " ; ":

- A, C and D's exact identities (`total_static`, `total_static_star`, `total_static_le`):
  **EXACT STATIC DENSITY OF (A) PROVED** / **NOT PROVED** (which statements are missing).
- B and E: **P ELIMINATION DERIVED FROM THE CHART ACTION** (B and E all proved) /
  **P ELIMINATION PROVED POINTWISE ONLY** (B proved, `pvar_value` or `pvar_equations` not) / **NOT PROVED**.
- D's weak-field statements: **LINK TO L_static PROVED WITH A NON-ZERO REMAINDER** / **LINK NOT PROVED**.

A frozen statement that turns out false is reported as **STATEMENT FALSE: name**, with the counterexample; a
corrected statement is then a departure with its own name, never a silent edit. A statement that cannot be proved as
frozen may be replaced only by a weaker one, listed as a departure, and the block's word then carries
"(WEAKENED: name)".

## Run of record

A build script in the manner of `build_feq1.py` and `build_bhw1.py`: the import closure of the lane's modules; every
record module compiled from source, one Lean process at a time, into an empty folder outside the repository with the
record's own build folder off the search path; then the lane's modules; a Lean command that lists the axioms of
every theorem under the namespace `SRA1` (only `propext`, `Classical.choice`, `Quot.sound` allowed); a source scan
(no `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by` in code); SHA-256 of the record's sources
before and after.

Twins, each with a control (the twin with its mutation undone must compile):

- T1: `Ldens_static` with the coupling term p N'/(N B) in place of p N'/(N B^2) must fail.
- T2: `P_eq_iff` with the Newtonian value p = (B/K) y in place of p* must fail.
- T3: `lstar_weak` without the remainder must fail (`Rem_ne` proves the mutated claim false).
- T4: `pvar_not_stationary` with p = p* in place of p = 0 must fail.

## Limits (stated now)

- One static, spherical configuration in isotropic gauge, clock tau = t, P radial, off the axis, on radii where N
  and B are positive. Nothing about other gauges, the planar form, or time dependence.
- Block E varies P and the multiplier only. The metric and clock equations of (A) at P different from zero are not
  derived here; that the reduced density's equations in N and B are those equations (symmetric criticality) stays
  cited.
- No slip (B = 1 - Phi with N = 1 + Phi) is put in before any variation; the lane proves the density identity, not
  that solutions have no slip.
- The remainder is bounded and shown non-zero as a density. Dropping it is still a step outside Lean, and no bound
  on the remainder of the Euler-Lagrange equation is proposed.
- The baryon term -rho Phi is not in the Lean density of (A); it enters by hand (D's `Ldens_baryons` says exactly
  that). gam = 0 in B's last statements, in D and in E.
- The law's W is used only inside its domain K|P| < a0.
- kappa, 5.41 and L* stay FITTED. No gate word changes. No file of BHS1, HIL1, FEQ1, FPC1 or DRV1 is edited; the
  lakefile is not edited.
