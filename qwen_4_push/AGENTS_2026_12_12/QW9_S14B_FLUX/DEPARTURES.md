# QW9_S14B_FLUX · DEPARTURES

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_S14B_FLUX/`. Every departure from `FROZEN_CRITERIA.md`
is recorded here; the criteria file itself is not edited.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

**D1 — the main theorem did not close; F4–F8 are delivered as frozen `def : Prop`s, not as
theorems.** The lane froze the ball/S² Gauss flux lemma as F4–F8 (`FROZEN_CRITERIA.md` §2) and
proved the calculus and measure-theory layer it consumes (F1–F3, `fderiv_norm_apply`,
`fderiv_prodRadial_apply`, `fderiv_bumpNorm_apply`, `integral_eq_polar_closed`,
`ae_iff_closedShellQ_gradedShell`, the cutoff lemmas and `sphereBump_weight_pos`). The remaining
Lean obligation is the continuity/integrability assembly of the three products
`χ ∂_j G`, `(∂_j χ) G`, `χ G` that the Mathlib integration-by-parts lemma
(`integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`) consumes verbatim — each is continuous
away from the origin and identically zero on a neighbourhood of it, but the `Continuous` /
`DifferentiableAt 0` / `Integrable` proofs did not reach a compiling state inside the lane's
budget. The frozen statements F4–F8 are `def : Prop`, never axioms, and nothing depends on them
(the house pattern of `QW5_S14bT.HasWeakGradient` and `QW5.Wseq.WeakSeqCompact`). Consequence:
the lane's word is **OPEN (step)** per `FROZEN_CRITERIA.md` §3 item 5, and no gate word moves.

**D2 — F2's directional form is printed with the coefficient as the product rule delivers it.**
`fderiv_unitVec_apply` states
`D(x) v = ‖x‖⁻¹ • v + (−(‖x‖²)⁻¹ · (‖x‖⁻¹ ⟪x,v⟫)) • x`; the collected form `−‖x‖⁻³ ⟪x,v⟫`
(the frozen prose) is the same real number and is used in `fderiv_homog_smul`. `FROZEN_CRITERIA.md`
F2 names the derivative as the `ContinuousLinearMap` it is, so this is a presentation choice, not a
change of statement. The two forms are related by `field_simp; ring`.

**D3 — the known-answer control evaluates both sides by the same spherical parametrisation.**
`qw9_known_answers.py` integrates both the ball side (`∫_{ball a} ∂_j h`, with the `r² sinφ`
Jacobian) and the sphere side (`∫_{S²} h(a·) θ_j`, with `sinφ dφ dψ`) over the *same*
parametrisation. It is an exact check of the frozen *statements* (0 failed checks), not an
independent derivation of the sphere measure; it therefore certifies that the statements are true
and that the five twin mutations are false, and it does not certify any Lean proof.

**D4 — no record file, sibling lane or lakefile was edited; `QW9Flux_Stub.lean` was a development
scaffold.** A stub module (`QW9Flux_Stub.lean`, an import-only file used to warm the record
import closure during development) existed in the lane folder and was **deleted before the run of
record**; it is absent from the result commit. The record's own lake build folder was off
`LEAN_PATH` throughout; the 28 record sources are SHA-256-identical before and after
(`qw9_flux_anchors.out`).

**D5 — the committed `qw9_flux_build.out` is the final verification run (`--reuse`); the
from-scratch numbers are reported in `REPORT.md` §5 and were produced by the same driver.** The
first full run compiled all 30 record modules and 2 lane modules from source into an empty folder
outside the repo (per-module wall times and peak child RSS in that log), then aborted in the
results step because of a bug in this lane's own `qw9_flux_results.py` (an `re.search` result
sliced as if it were a list). After fixing that bug and the twin/control roots, the driver was
re-run with `--reuse`, which reuses the oleans of the identical sources but redoes the axiom
audit, the twins, the controls, the anchors and the known answers live; that run ends
`QW9_S14B_FLUX BUILD OK`. Every committed capture other than the per-module wall/RSS rows is from
that live run; the per-module rows are marked `reused`. No Lean source differs between the two
runs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
