# FEQ1 patch for DRV1's spine (for DRV1 to apply; not applied by FEQ1)

> **27 December 2026, addendum A26 of the spine:** row S18 was graded again and stays OPEN, now only for a sentence on light rays. `FEQ1.field_equations` is used there through OPR2. The row's text in `SPINE.md` is the one that counts.
>
> **27 December 2026, addendum A27 of the spine:** row S18 was graded once more and stays OPEN. What light does around the hole is proved in Lean now, but the graded sentence had a clause on clocks that is false at one corner. `FEQ1.field_equations` is used there through OPR2. The row's text in `SPINE.md` is the one that counts.

Origin: FEQ1 (criteria 67b420c29e; result: see VERDICT.md). Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

FEQ1 changes no count and no row word by itself.

## A22 checklist, row S12d, item 1 (the covariant variation is sympy)

In the P = 0 sector the covariant variation of (A) is now in Lean for a general smooth background on a chart:
`FEQ1.matter_variation` (the matter half), `FEQ1.total_variation` (with `HIL1.hilbert_variation`), and
`FEQ1.field_equations` (stationary for every admissible variation iff the metric, clock and P densities vanish at
every point of the chart). Modules `FEQ1_Defs`, `FEQ1_Jet`, `FEQ1_MainAux`, `FEQ1_Main` (lane folder
`closure_2026_12_11/FEQ1_field_equations/`; `build_feq1.py` rebuilds them from source).

Not covered: the P != 0 sector (where W carries the law), an atlas, boundary terms. The post-Newtonian field
equations of the row were derived from the static density; whether they can now be obtained from `field_equations`
is not done here. The row's other residuals (the held clock against a moving source, items (b)-(d), (f)) are
untouched.

## Row S18

`FEQ1.hole_total_stationary` re-obtains `HIL1.total_action_stationary` from the general first-variation formula
(`total_variation`) and the vanishing of the three densities at the hole (`hole_densities_zero`), on the smooth
class. Two independent Lean routes now give the chart statement.

## The certificate's trusted base (GCW1 `TRUSTED_BASE.md`; information for whoever updates it)

- The cited reduction of (A) to its cosmological form: for flat FRW with a homogeneous clock it is now a theorem
  from the covariant action (`FEQ1.frw_field_equations`, with `frw_Etau_reduced` and `frw_eps_p` linking to FPC1
  A10's reduced expressions).
- Premise `clock_eq`: equals the action's clock equation on FRW (`FEQ1.premise_link`, first part).
- Premise `efe`: equals the action's metric equation plus baryon dust minus the clock's stiff remainder
  S = K (X B0)^2/(2 mu_c^2 a^6), with Lam = 8 pi G rho_L (`FEQ1.premise_link`, residuals; `premise_witness_not_A`
  shows the difference is not zero on the record's model). `efe` stays a premise.
- Still cited: the static reduction to the law and the 1+1 reductions.
