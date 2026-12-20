# SPC2 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** SPC1's word, SPC1-BRANCH-OPEN, rests on a post-hoc reading of its causality check S2. The frozen recipe
took front speeds from two finite wavenumbers (kL★ = 1e5 and 1e6). In the cosmic ray's own field (y = 1e8) those
wavenumbers are still dominated by field-induced terms, and S2 failed there on 12 of 168 points. After the graded numbers
were seen, Carl's decision read S2 from much higher k instead, where an information script found every front equal to
CONE1's closed form. That covered 3 η, 3 backgrounds and 3 angles.

This lane asks the causality question again, with the reading fixed in advance, on SPC1's full grid. The questions:

- Is every characteristic (front) speed of the khronon + P equations finite and real, at every point of SPC1's grid,
  on the superluminal branch?
- Do two independent determinations of the front agree?
  - The principal symbol, the highest-derivative part of the equations, solved for ω/k with no finite-k input.
  - The large-k limit of the phase speeds, with a convergence rule.

If they do, S2's verdict holds without the post-hoc caveat. If they do not, the branch's causality claim is not
supported.

Information only. Adopts nothing and moves no gate word. SPC1's word and Carl's decision stay as recorded. Frozen v3s
κ = 1/2 stays FITTED. The law, a0 and κ are untouched (CONE1 C6). The canonical and alt footings are computed
separately and never pooled. Nothing here is for or against string theory.

## Record checked before freezing (disclosed)

What the writer of this charter already knows:

- **SPC1's graded S2.** It passed on all 156 points with y ≤ 999, against the closed form to 8.1e-13. It failed on the
  12 points at y = 1e8, where the kL★ = 1e5/1e6 extrapolation deviates by relative 2e6 and 2e4.
- **SPC1's `spc1_front_info.py`** (information, post-run). From kL★ ≥ 1e18 every phase speed matched CONE1's closed
  form {γ_L Δ/η, γ_F/η, γ_F/η, 1, 1}, Δ = 1 + 4ηP̄², to < 1e-15. That covered:
  - η/γ_L = 0.99, 1 − 1e-12, 0.1;
  - both footings;
  - y ∈ {0, 999, 1e8};
  - θ ∈ {0°, 45°, 90°}.
- **SPC1's S1 grid.** 2 footings × 12 backgrounds (u ∈ [0, 0.999 a0], 11 values, plus y = 1e8) × 7 angles = 168
  points at the candidate.
- **SPC1's S6 window** under Carl's reading: η/γ_L ∈ {0.99, 0.9, 0.5, 0.25, 0.1}.
  - 1 − 1e-12, 1 − 1e-6 and 1 − 1e-3 are excluded only by PFT1's O3 tensor selector, which mistakes the vector mode for
    a tensor at |ω/k − 1| < 1e-3.
  - 0.8 is excluded by one UNRESOLVED strength.

So a pass is expected at the points already sampled. This lane's contribution is the pre-registered rule, the full grid
and window, and an independent method (the principal symbol) that does not depend on any finite k.

## Two determinations of the front

- **F1, the principal symbol.**
  - Take C5's local matrix on each background (as SPC1 rebinds it), with ω = c k and k → ∞. Keep only the terms of
    highest total degree in (ω, k) in each entry's contribution to the determinant: the principal part.
  - Solve det = 0 for c² as a polynomial equation.
  - This is done symbolically in the background parameters and evaluated at each point. It is written as a new file
    that does not call SPC1's finite-k mode solver.
- **F2, the large-k limit.**
  - The sorted phase speeds ω/k from C5's mode solver, through SPC1's committed machinery unedited, at
    kL★ ∈ {1e12, 1e15, 1e18, 1e21, 1e24}.
  - **Converged** at a point if, for every mode, successive relative changes do not increase over the last three steps
    and the last one is ≤ 1e-12.
  - The F2 front is the kL★ = 1e24 value. A point that does not converge is UNRESOLVED.

## Checks

- **P0 control.** At y = 0 on the canonical footing, θ = 0, the candidate: F1 and F2 both equal CONE1's closed form to
  relative 1e-12, all five modes. Must pass before anything is graded.
- **P1 hyperbolicity (F1).** At every point of the candidate grid (168 points): all five roots c² of the principal
  symbol are real, finite and positive (no zero root).
- **P2 agreement.** At every point: F2 converged, and every F2 front equals the matching F1 root to relative 1e-10.
- **P3 window (report).** P1 and P2 at each η of SPC1's scan, on a reduced grid:
  - 2 footings × {y = 0, 999, 1e8} × 3 angles;
  - η/γ_L ∈ {1 − 1e-12, 1 − 1e-6, 1 − 1e-3, 0.99, 0.9, 0.8, 0.5, 0.25, 0.1}.
- **P4 the two S6 exclusions (report, information).**
  - **O3.** PFT1's O3 tensor check, re-run at η/γ_L ≥ 0.999 with SPC1's own tensor identification:
    |ω/k − 1| < 1e-15 at k ≥ 1e5, the identification SPC1 used for S3.
  - **η/γ_L = 0.8.** The one UNRESOLVED strength (alt footing, y = 1, θ = 0, kL★ = 2.4e-9), recomputed at dps 1600
    and 3200.

  Neither changes SPC1's recorded window. They state what a re-registration would find.
- **P5 closed form (report).** The largest relative difference between the F1 fronts and CONE1's closed form, per
  background.

## Words

- **SPC2-FRONTS-CONFIRMED**: P0, P1 and P2 pass at every point of the candidate grid. S2 then holds on a pre-registered
  rule, and SPC1-BRANCH-OPEN can be quoted without the post-hoc caveat, with its other conditions unchanged (z = 3 only
  for Λ_HL ≲ 2.6 eV).
- **SPC2-FRONTS-FAIL**: P0 passes, and P1 fails somewhere (a complex, infinite or zero characteristic speed), or P2
  finds a converged F2 front differing from F1 by more than 1e-10. The point is named. The branch's causality claim is
  then not supported there.
- **NOT EVALUABLE**: P0 fails, SPC1's or C5's machinery cannot be run unedited, or some point is UNRESOLVED in F2.
  The reason is stated.

## Mutations (each writes `_MUTATE_` outputs and exits 1 when it bites)

- **M1**: η → −η in the background. Bite: P1 fails (complex or negative c²).
- **M2**: F2 is read with SPC1's original recipe (kL★ = 1e5 and 1e6 extrapolation) instead of the limit. Bite: P2 fails
  at y = 1e8. SPC1's graded deviation there was 2e4 to 2e6 against a 1e-10 band.
- **M3**: in F1 only, the coefficient of E_iE^i (η) is halved. Bite: P2 fails at every point, because the vector front
  γ_F/η moves by a factor of 2.

## Lean (certificate and false twin)

`SuperluminalFronts.lean`, with the physics premises as explicit hypotheses and no axiom declarations:

- **(a) Limit from a 1/k² law.** If |v(k)² − c²| ≤ A/k² for all k > 0, with A ≥ 0, then for every ε > 0 and every
  k ≥ √(A/ε) + 1, |v(k)² − c²| ≤ ε.
- **(b) Real positive roots.** A quadratic X² − bX + c₀ = 0 with b > 0, c₀ > 0 and b² ≥ 4c₀ has both roots real and
  positive.
- **(c) Agreement chaining.** |a − b| ≤ δ and |b − c| ≤ δ give |a − c| ≤ 2δ.

The build must exit 0, using standard axioms only. The false twin makes three false claims and must fail with exactly
three errors and exit 1. Both are built from `fable_independent_2026/lean_2026` with the record's relative-path command.

## Rebinding and process

- C5, CONE1 and SPC1 are executed unedited, as SPC1 did: C5 cut at H4 with its outputs sent to devnull, and SPC1's
  script executed without its main grading.
- New code:
  - `spc2_symbol.py` for F1. It does not call the mode solver.
  - `spc2_fronts.py` for F2, P0–P5, the word and the mutations.
- Addendum A1, committed alone before any script, freezes:
  - the exact principal-part rule (degree counting per entry, and how the lapse and other constraint rows enter);
  - the precision (dps);
  - the background list as SPC1's A1;
  - the PFT1 rebinding for P4.
- Scratch smoke tests are disclosed. A fix after a graded run is committed and the graded run is repeated whole.
