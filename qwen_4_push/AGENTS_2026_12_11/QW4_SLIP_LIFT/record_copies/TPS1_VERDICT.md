# TPS1 — VERDICT: the two potentials of the static sector, kept apart

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (commit 9bd403df99, committed alone with `TPS1_Defs.lean` and the 34 statements of
`TPS1_STATEMENTS_FROZEN.txt`). Lean: `TPS1_Density.lean`, `TPS1_Slots.lean`, `TPS1_Equations.lean`,
`TPS1_Var.lean`.

## Word

**TWO-POTENTIAL DENSITY PROVED WITH A NON-ZERO REMAINDER ; FIRST-ORDER SLIP DERIVED, THE TWO EQUATIONS GIVE THE
ONE-POTENTIAL EQUATION ; EQUATIONS DERIVED FROM THE LEADING ACTION.** EXACT SLOTS PROVED.

All 34 frozen statements are proved with their statements unchanged. None was false as frozen; none was weakened.

## Why this lane exists

SRA1 linked the action's reduced static density to the chain's static density on the slice N = 1 + Phi,
B = 1 - Phi: equal potentials, put in before any variation. Here the potentials are kept apart, N = 1 + Phi,
B = 1 - Psi, and the reduced density's own two equations are read at first order.

## What is proved, in plain words

1. **The two-potential density, exactly** (`lstar_two`, `lstar_two_link`, `L2_diag`, `Rem2_diag`). For |Phi|,
   |Psi| < 1 the action's reduced density is r^2 [L_static(Phi, Phi') + (Psi' - Phi')^2/(2K)
   + 3 Lam (Psi - Phi)/(2K) + Rem2], where L_static is FPC1 A5's density with density slot -Lam/K. So a slip costs
   a positive quadratic term and is sourced only by the cosmological constant. The remainder vanishes at zero
   potentials, is at most 40 (|Phi| + |Psi|) times the leading terms for |Phi|, |Psi| <= 1/2 (the proof gives 1, 3,
   5 and 14 on the four parts), is SRA1's remainder on equal potentials, and is not zero off them (-5/16 at a test
   point) (`Rem2_zero`, `Rem2_bound`, `Rem2_ne`).
2. **The two equations are the leading action's** (`tvar_weak`, `tvar_value`, `tvar_equations`, `ELpsi_eq`,
   `ELphi_eq`). For potentials C^2 on an open set of radii and every smooth compactly supported variation of both,
   the leading action's derivative exists and equals minus the integral of EPhi dPhi + EPsi dPsi; it vanishes for
   every variation exactly when both equations hold. The law's term is differentiated through Phi' = 0 without an
   extra hypothesis.
3. **The slip** (`slip_first_integral`, `slip_value`, `noslip_iff`, `slip_ne`). The Psi equation holds on a
   connected set iff r^2 (Psi' - Phi') = Lam r^3/2 + c, that is Psi' - Phi' = Lam r/2 + c/r^2. The potentials'
   gradients are equal iff Lam = 0 and c = 0. With Lam different from zero there is slip.
4. **The law's equation does not depend on it** (`two_to_one`, `one_to_two`, `two_iff_one`). The two equations
   hold iff Phi solves the record's one-potential equation (`FPC1A5.ELsph`, density slot rho - Lam/K: the law's
   equation with the mass term and the source -Lam r^2) and the slip has the form above. So the equation SRA1
   reached by putting equal potentials in first is the equation the two-potential variation gives, for every Lam
   and every c.
5. **Exact slots** (`lstar_db1`, `lstar_db`, `lstar_dn1`, `lstar_dn`): the four slot derivatives of the full
   reduced density in closed form, valid through N' = 0; the N' slot is r^2 B'/K + r^2 B p*, with SRA1's p*.

Witnesses: for a0 = K = mu = Lam = 1, Phi = r, Psi_c = r + r^2/4 - c/r and rho = 1/r + 1 + r solve both equations
on r > 0 for every c, with slip (`c_free`, `eqs_witness`); the variation class is non-trivial and zero potentials
with Lam = 1 are not stationary (`tvar_nontrivial`, `tvar_not_stationary`).

## What this changes in the chain's list of cited steps

- "No slip, put in before varying" is no longer needed for the law's equation at first order: `two_iff_one`.
- Still cited: that the reduced density's N and B equations are (A)'s metric equations at P different from zero
  (symmetric criticality); dropping the remainders (bounded as densities, not as terms in the equations); the
  baryon coupling; gam = 0.
- New open item, stated by a theorem: the reduced equations leave c free (`c_free`). Isotropic gauge is fixed
  before varying, so the radial metric equation is absent; c = 0 needs that equation or regularity at the centre.
  With c = 0 and Lam = 0 the potentials are equal, which is what lensing in the record assumes.

## Build (run of record)

`build_tps1.py`, run by the lead into an empty folder outside the repository, with the record's own build folder
taken off the search path (only Mathlib and its dependencies are pre-compiled). Lean 4.34.0-rc2, Mathlib
85e3a25e006c.

- 64 record modules of the import closure (the record chain, HIL1, FEQ1, FPC1 A5, SRA1 and what they reach) and
  the lane's 5 modules, each compiled from source, one Lean process at a time: every one exit 0, no error, no
  `sorry` warning (`tps1_build.out`). Lane Lean: 1,420 lines (definitions 104, proofs 1,316).
- Axioms (`tps1_axioms.out`): all 86 theorems under the namespace `TPS1`, listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`.
- Source scan: 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Wall time 270 s; peak resident memory 6.52 GB.

## Checks by the lead

- Statements: 34 of 34 identical to the frozen file (script, from `theorem` to `:= by`), none left `sorry`; the
  frozen files' SHA-256 values match the criteria.
- Before the freeze: the lead's computer algebra of the N and B equations of the exact reduced density at first
  order, with the static de Sitter weak field as a known answer (`tps1_slip_check.py`, all True), and an
  independent check of every closed form (`tps1_lead_check.py`: the four exact slot derivatives symbolic residual
  0; identities at rounding level; worst remainder ratio 2.875 over 300,000 points).
- Read in source: every frozen statement for junk-value hazards (each `deriv` in a hypothesis or conclusion is
  taken where differentiability holds, or the statement does not depend on it); the integration by parts in
  `tvar_value` (the fluxes are C^1 on U only; the Mathlib lemma asks differentiability on the variation's support).
- Twins: 4 of 4 twins fail to compile and 4 of 4 controls compile (`tps1_twins.out`), each twin on the content:
  T1 (Lam r^3/3) and T2 (density slot rho - Lam/(2K)) at a failed closing arithmetic step, T3 (twice the
  remainder) and T4 (the Psi equation dropped) with unsolved goals.
- Anchors: the 64 record sources have the same SHA-256 before and after (`tps1_anchors.out`).

## Departures

- D1. `TPS1_Equations.lean` imports `TPS1_Slots` (for the two flux lemmas) in addition to the stub's import.
- D2. `TPS1_Var.lean` carries its own copy of the flux derivative lemma (`tv_flux_hasDeriv`) so that it imports
  the definitions only.

## Limits

- First order of the DENSITY: the equations are those of the leading density; the remainder is not bounded as a
  term in the equations.
- SRA1's reduced density: one static spherical configuration in isotropic gauge, P eliminated by its own equation,
  off the axis. Symmetric criticality stays cited.
- c is not fixed (above). The dust source enters by hand. gam = 0.
- kappa, 5.41 and L* stay FITTED. No gate word changes. No file of SRA1, BHS1, HIL1, FEQ1, FPC1 or DRV1 was edited;
  the lakefile was not edited.
