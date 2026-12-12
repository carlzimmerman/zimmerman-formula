# TPS1 — FROZEN CRITERIA: the two potentials of the static sector, kept apart (no slip put in)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Committed alone, before any TPS1 proof file, build script or result.

## Reason

SRA1 (origin 651ce30a66) proved the static reduction of action (A) on the isotropic-gauge configuration with two
functions, the lapse N(r) and the conformal factor B(r): the P-eliminated reduced density is `SRA1.lstar`. Its link
to the chain's static density was proved on the slice N = 1 + Phi, B = 1 - Phi, that is, with equal potentials
("no slip") put in BEFORE any variation. That step stays cited in SRA1's verdict. This lane keeps the two
potentials apart, N = 1 + Phi, B = 1 - Psi, and asks what the reduced density's own two equations say at first
order.

## Setting

`TPS1_Defs.lean` (SHA-256 64f148fccea60d4e4c8270ee91fab88a404e866d92b4b22bd4ad27b0ac05c54d), frozen with this
file. It imports the record through `SRA1_Link` and defines: the two-potential leading density `L2` (per r^2);
its exact remainder `Rem2`; the two Euler-Lagrange expressions in closed form, `EPsi` and `EPhi`, with a dust
source -rho Phi added by hand; the same expressions built from derivatives of `L2` (`ELpsi`, `ELphi`); the data
class `TData` (U open inside r > 0, both potentials C^2 on U); the variation class `TVar` (smooth, compact support
inside U); the action difference `dS`; and witness functions.

## Frozen statements

`TPS1_STATEMENTS_FROZEN.txt` (SHA-256 1addc83ea30e70e7633fd085389e1cc1fa7ff36c97cb7fbc6f242755cbf3839f): 34
statements in four modules. All compile as stated with every proof `sorry` (definitions exit 0; stubs exit 0 with
7, 12, 10 and 5 `sorry` warnings).

- **Block D, `TPS1_Density` (7).** `lstar_two`: for |Phi|, |Psi| < 1 the reduced density at N = 1 + Phi,
  B = 1 - Psi is exactly r^2 (L2 + Rem2). `L2_diag`, `Rem2_diag`: on equal potentials they are FPC1 A5's density
  (slot -Lam/K) and SRA1's remainder. `lstar_two_link`: the reduced density is r^2 [A5's density
  + (Psi' - Phi')^2/(2K) + 3 Lam (Psi - Phi)/(2K) + Rem2]. `Rem2_zero`; `Rem2_bound` (at most 40 (|Phi| + |Psi|)
  times the leading terms for |Phi|, |Psi| <= 1/2); `Rem2_ne` (-5/16 at a point off the diagonal).
- **Block S, `TPS1_Slots` (12).** The four slot derivatives of `L2`; the law's flux a0 x/(a0 + |x|) is
  differentiable everywhere and x minus it is muB(|x|/a0) x; `ELpsi_eq`, `ELphi_eq` (the closed forms are the
  Euler-Lagrange expressions of r^2 (L2 - rho Phi)); the four exact slot derivatives of the full reduced density
  `lstar` in B', B, N', N.
- **Block E, `TPS1_Equations` (10).** `slip_first_integral`: the Psi equation holds on a connected U iff
  r^2 (Psi' - Phi') = Lam r^3/2 + c for a constant c. `two_to_one`: the two equations give the record's
  one-potential equation `FPC1A5.ELsph` with density slot rho - Lam/K. `one_to_two`, `two_iff_one`: the converse
  and the equivalence. `slip_value`, `noslip_of_lam_zero`, `noslip_iff`, `slip_ne`: the slip is Lam r/2 + c/r^2;
  it vanishes iff Lam = 0 and c = 0. `c_free`, `eqs_witness`: an explicit family solving both equations for every
  c, with Phi not zero.
- **Block V, `TPS1_Var` (5).** `tvar_weak`: the derivative of the leading action along any admissible variation
  exists and is the integral of the slot derivatives. `tvar_value`: it equals minus the integral of
  EPhi dPhi + EPsi dPsi. `tvar_equations`: it vanishes for every admissible variation iff both equations hold on
  U. `tvar_nontrivial`, `tvar_not_stationary`.

## Words (one per block, joined by " ; ")

- Block D: TWO-POTENTIAL DENSITY PROVED WITH A NON-ZERO REMAINDER / TWO-POTENTIAL DENSITY NOT PROVED.
- Blocks S and E: FIRST-ORDER SLIP DERIVED, THE TWO EQUATIONS GIVE THE ONE-POTENTIAL EQUATION / NOT PROVED.
  (Requires every statement of block E and, of block S, the four `L2` slot derivatives, the two flux lemmas and
  `ELpsi_eq`, `ELphi_eq`. The four exact slot derivatives of `lstar` are reported separately as
  EXACT SLOTS PROVED / NOT PROVED and do not gate the word.)
- Block V: EQUATIONS DERIVED FROM THE LEADING ACTION (all five) / PROVED IN WEAK FORM ONLY (`tvar_weak` and the two
  witnesses, without `tvar_value` or `tvar_equations`) / NOT PROVED.
- A statement found false as frozen is reported as STATEMENT FALSE: name, with the counterexample; a weaker
  replacement is a departure and the word carries "(WEAKENED: name)".

## Method

- Proofs are written against the frozen stubs; from `theorem` to `:= by` each statement must stay byte-identical
  (script comparison). No `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Run of record: a build script compiles every record module of the import closure and the lane's modules from
  source, one Lean process at a time, into an empty folder outside the repository with the record's own build
  folder off the search path; a Lean command lists the axioms of every theorem under the namespace `TPS1`
  (must be within `propext`, `Classical.choice`, `Quot.sound`); source scan; SHA-256 anchors of the record sources
  before and after.
- Twins, each with a control (the twin with its mutation undone must compile). Each mutation keeps every defined
  name in the statement, so the twin must fail on the content: T1 `slip_first_integral` with Lam r^3/3; T2
  `two_to_one` with density slot rho - Lam/(2K); T3 `lstar_two` with twice the remainder; T4 `tvar_equations`
  with the Psi equation dropped.
- Checks committed with these criteria (checks, not proofs): the design's computer algebra (`tps1_check.py`, 29
  lines, all True); the lead's computer algebra of the N and B equations of the exact reduced density at first
  order (`tps1_slip_check.py`: all True, with the static de Sitter weak field as a known answer); the lead's
  independent check of every closed form, the test point and the remainder ratio (`tps1_lead_check.py`: slot
  derivatives symbolic residual 0; identities at rounding level on 400 random points; worst ratio 2.875 over
  300,000 points against the frozen constant 40).

## Limits (stated before the run)

- First order of the DENSITY. The equations are those of the leading density `L2`; the remainder is bounded as a
  density, not as a term in the equations.
- The reduced density is SRA1's: one static spherical configuration in isotropic gauge with P eliminated by its own
  equation. That its N and B equations are (A)'s metric equations is symmetric criticality, which stays cited.
- Isotropic gauge is fixed before varying, so the radial metric equation is not among the reduced equations. The
  constant c in the slip is therefore not fixed by this lane (`c_free` states it); fixing c = 0 needs that
  equation or regularity at the centre, neither of which is in this lane.
- The dust source -rho Phi enters by hand. gam = 0. Off the axis, r > 0.
- No file of SRA1, BHS1, HIL1, FEQ1, FPC1 or DRV1 is edited; the lakefile is not edited.
