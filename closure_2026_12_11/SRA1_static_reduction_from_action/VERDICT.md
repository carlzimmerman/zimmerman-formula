# SRA1 — VERDICT: the static reduction of action (A) to the law, from the action's own density

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (commit f61d6e910c, committed alone with `SRA1_Defs.lean` and the 44 statements of
`SRA1_STATEMENTS_FROZEN.txt`). Lean: `SRA1_Static.lean`, `SRA1_Geom.lean`, `SRA1_Legendre.lean`, `SRA1_Weak.lean`,
`SRA1_Link.lean`, `SRA1_PVar.lean`.

## Word

**EXACT STATIC DENSITY OF (A) PROVED ; P ELIMINATION DERIVED FROM THE CHART ACTION ; LINK TO L_static PROVED WITH A
NON-ZERO REMAINDER.**

All 44 frozen statements are proved with their statements unchanged. None was false as frozen; none was weakened.

## Why this lane exists

The chain's step from the covariant action (A) to the static density L_static, where FPC1 A5's Lean begins and
from which the law follows, was cited. The cited check (JOINTS J3) starts from the weak-field form and verifies
algebra on it; it never starts from a metric, a volume element, the clock, the curvature or the field P. The
record held no computation of the static reduction from (A). This lane is that computation, in Lean, as far as it
can be made exact.

## What is proved, in plain words

On the record's chart, for the static spherical configuration in isotropic gauge (lapse N(r), conformal factor
B(r), clock tau = t, P radial with profile p(r), any multiplier), with the record's own densities
(`BHS1.A6.Ldens`, `HIL1.LEH`):

1. **The action's density, exactly** (`Ldens_static`, `RsG_static`, `LEH_static`, `total_static`). Matter:
   sin theta x N B^3 r^2 [mu^2 (1/N - 1)^2/(2K) + p N'/(N B^2) - W(K|p|/B) - gam F(Pi)], for every W, F, gam.
   Gravity: sin theta x [a total r-derivative/(4K) + r^2 (4 N'B' + 2 N B'^2/B)/(4K) - Lam N B^3 r^2/(2K)]. On flat
   slices (B = 1) the gravity part has no gradient term at all (`lgrav_flat`): the Newtonian term exists only
   because B carries a potential.
2. **P is eliminated by the action's own P equation, and the result is the law's function** (`pvar_value`,
   `pvar_equations`, `P_eq_iff`, `legendre_le`, `legendre_eq_iff`, `lmat_le_lmatstar`, `lmat_eq_iff`). For every
   smooth compactly supported variation of all four P slots and of the multiplier on the chart, the action's
   derivative exists and is the integral of the P and multiplier densities; it vanishes for every such variation
   exactly when the multiplier is zero and p = p* = (B/K) a0 y/(a0 + |y|), y = N'/(N B). At p* the P part of the
   density equals (a0^2/K) h(|y|/a0) with h(u) = u - ln(1 + u), and for every other p inside W's domain it is
   strictly smaller: P enters as a maximum. h is the law's function: with the Newtonian term it gives
   mu(x) = x/(1 + x).
3. **The link to A5's starting point, with its remainder** (`lstar_weak`, `static_weak_link`, `Rem_bound`,
   `Rem_ne`, `EL_link`). With p = p* and N = 1 + Phi, B = 1 - Phi, the action's reduced density is exactly
   r^2 [L_static(Phi, Phi') + Rem(Phi, Phi')], where L_static is FPC1 A5's density with density slot -Lam/K. The
   remainder vanishes at Phi = 0, is at most 40 |Phi| times the leading terms for |Phi| <= 1/2 (the proof gives
   5, 6, 2 and 3 on the four terms), and is not zero (-11/96 at a test point). A5's spherical equation with slot
   rho_b - Lam/K is the law's equation with the mass term and a source -Lam r^2.

Every class has a non-zero member and every main statement a witness (`witness_SData`, `pstar_witness_ne`,
`lgrav_witness`, `pvar_nontrivial`, `pvar_not_stationary`).

## What the computation shows about the cited form

- L_static is not exact on the configuration: it is the leading part, with a remainder first order in Phi.
- (A) carries the cosmological-constant source in the potential's equation (density slot -Lam/K); the cited
  form omits it. A5's Lean is unaffected (it takes the density as a free function).
- The baryon term -rho Phi is not in the Lean density of (A); `Ldens_baryons` states that it enters by hand.

## What stays cited after this lane

- That the reduced density's equations in N and B are (A)'s metric and clock equations at P different from zero
  (symmetric criticality). Block E varies P and the multiplier only.
- No slip (B = 1 - Phi), put in before any variation.
- Dropping the remainder (bounded here as a density, not as an equation).
- The baryon coupling; gam = 0 (P14) in the last steps; the other reductions (minisuperspace, 1+1).

## Build (run of record)

`build_sra1.py`, run by the lead into an empty folder outside the repository, with the record's own build folder
taken off the search path (only Mathlib and its dependencies are pre-compiled). Lean 4.34.0-rc2, Mathlib
85e3a25e006c.

- 60 record modules of the import closure (the record chain, HIL1, FEQ1, FPC1 A5 and what they reach) and the
  lane's 7 modules, each compiled from source, one Lean process at a time: every one exit 0, no error, no `sorry`
  warning (`sra1_build.out`). Lane Lean: 2,112 lines (definitions 144, proofs 1,968).
- Axioms (`sra1_axioms.out`): all 172 theorems under the namespace `SRA1`, listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`.
- Source scan: 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Wall time 264 s; peak resident memory 6.53 GB.

## Checks by the lead

- Statements: 44 of 44 identical to the frozen file (script, from `theorem` to `:= by`), none left `sorry`; the
  frozen files' SHA-256 values match the criteria.
- The closed forms were checked from the metric by the lead's own script before the freeze
  (`sra1_lead_check.py`: Ricci scalar, divergence split, Legendre step, the law's interpolation, the weak-field
  identity, the remainder's ratio: worst 5.7486 over 200,000 points) and, separately, by the design's script and
  by the geometry proof's own generator.
- Read in source: the estimate that removes the kink of |P| (`pv_Wlip`: W(K sqrt s) is Lipschitz in s on
  sqrt s <= v1 with K v1 < a0; the record's |P| is a square root, which Lean takes as 0 for time-like P, so no
  derivative of |P| is taken).
- Twins: 6 of 6 twins fail to compile and 6 of 6 controls compile (`sra1_twins.out`). T1 (wrong coupling term), T2b
  (2 p*) and T3b (twice the remainder) fail with unsolved goals; T2 and T3 at an `unfold` step; T4 by a type
  mismatch (see D1).
- Anchors: the 60 record sources have the same SHA-256 before and after (`sra1_anchors.out`).

## Departures

- D1. Two twins were added by the lead (T2b: 2 p* in place of p*; T3b: twice the remainder), because the frozen
  twins T2 and T3 fail at an `unfold` step (the mutated statement no longer names the definition) and not on the
  arithmetic. T2b and T3b fail with unsolved goals. T4 fails by a type mismatch where the proof applies
  `pvar_equations`. Each twin has a control that compiles.
- D2. `SRA1_PVar.lean` imports `FEQ1_MainAux` in addition to the interface's imports (the record's lemmas for
  differentiating under the integral and the fundamental lemma).
- D3. The header comment of `SRA1_Defs.lean` still says "design draft"; the file is the frozen one (hash in the
  criteria) and was not edited.

## Limits

- One static, spherical configuration in isotropic gauge, clock tau = t, P radial, off the axis, on radii where N
  and B are positive. Nothing about other gauges, the planar form or time dependence.
- The items under "What stays cited" are not proved here. In particular this lane does not show that static
  solutions of (A) have no slip, and it does not derive the metric equation with P different from zero.
- The law's W is used inside its domain K|P| < a0.
- kappa, 5.41 and L* stay FITTED. No gate word changes. No file of BHS1, HIL1, FEQ1, FPC1 or DRV1 was edited; the
  lakefile was not edited.
