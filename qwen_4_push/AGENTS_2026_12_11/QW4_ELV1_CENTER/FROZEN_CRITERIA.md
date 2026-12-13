# QW4_ELV1_CENTER — FROZEN CRITERIA (wave 2026-12-11)

Lane QW4_ELV1_CENTER, the shared landing branch of Carl Zimmerman's physics repo. Read the wave brief
`qwen_4_push/AGENTS_2026_12_11/BRIEF.md` first and follow it. This file is committed ALONE, before any
script, number, Lean file or build output exists in this folder. Carl's decision (2026-12-11): keep
pushing; Lean certifies. Information only: this adopts nothing and changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2; neither enters this lane's statements, which are parameter-free in a0).

## The question

ELV1 A6 (`closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A6.md`, commit 086f34dcf3) proved no
growing mode on the scoped class and the Morawetz estimate on the uniform host, and left four items
open. This lane owns the first two:

1. **Galaxy conservation at the centre.** The record's galaxy medium `galG` (A4, `ELV1/Galaxy5.lean`)
   is only proved CONTINUOUS (`continuous_galG`); form B's flux `Jv` is C^1 (`Jv_contDiff`), so the
   linearised medium is built from `fderiv Jv ∘ vGal` and at the centre, where `grad Phi_0 = 0`, it
   behaves like |x| and is not differentiable. `growth_bound_galaxy` (A6, `ELV1/Grow7.lean`, departure
   D33) assumes energy conservation as a hypothesis `hcons`. This lane must SUPPLY that hypothesis for
   `galG` in weak form, or REFUTE it, or prove the classical identity under an explicit added
   regularity hypothesis and state it.
2. **Galaxy local energy decay.** A6's `host_morawetz` handles the uniform host via x = M y,
   G = M M^T. The galaxy medium is anisotropic and does not factor that way. This lane must construct
   a variable-medium Morawetz multiplier with non-negative bulk for `galG`, or report the precise
   obstruction.

Scope guard: the other two A6 open items (existence of galaxy-medium solutions in Lean; finite
propagation speed) are NOT attempted, except that a k = 0 witness comes free as a byproduct.

Facts read before freezing (not results of this lane):
- `galG a0 k R0 i j x = inner (fderiv (Jv a0) (vGal k R0 x)) (single j 1) (single i 1)` with
  `vGal k R0 x = k x/(R0^2 + r^2)`, `r^2 = sq3 x`; record lemmas: `galG_quad`, `galG_lower`,
  `galG_upper`, `continuous_galG`, `norm_vGal`, `fderiv_norm_apply`, `Jv_hasFDerivAt`,
  `Jv_hasFDerivAt_zero`, `Jv_contDiff`, `fderiv_Jv_norm_le`.
- The record's energy machinery: `eDen`, `gflux`, `ecur`, `energy`, `local_conservation`,
  `energy_identity` (Wave4), `energy_conservedW` (Slice6, asks C^1 media), `SuppKI`,
  `hasDerivAt_sliceIntI`, `sliceInt_pdi_succI`, `integrable_sliceI` (Slice6), `ae_ne_zero3`,
  `sq3_pos` (Integrate5), `smoothTransition` API and `sE/aE/bE` smoothing (Smooth5),
  `morawetz_identity_G`, `bulkG`, `gflux`, `qform` (IdentityG5), `galaxy_hardy_fails` (NoGo5).
- Symmetry of `galG` is NOT in the record (grep for symm/self-adjoint of `fderiv Jv` finds nothing),
  although `energy_conservedW` asks it (`hsym`). It must be proved here.

## Frozen statements

All statements live in namespace `QW4EC`, with `open ELV1.D3`, and use the record's `galG`,
`GALift i j z := galG a0 k R0 i j (Fin.tail z)`, `Ioo (-1) (T+1)` windows, `SuppKI`, `pdi`.

| id | statement |
|---|---|
| C-a `T1_galG_explicit` | For a0 > 0, R0 > 0, 0 <= k and x with sq3 x != 0: `galG a0 k R0 i j x = (g/(a0+g)) * (if i = j then 1 else 0) + (a0*g/(a0+g)^2) * (x i * x j / sq3 x)` where `g = gGal k R0 x = k*sqrt(sq3 x)/(R0^2 + sq3 x)`. Derived from `Jv_hasFDerivAt` + `fderiv_norm_apply` + component extraction; the k = 0 case is included (then g = 0 and both sides are 0). |
| C-b `T2_galG_symm` | `galG a0 k R0 i j x = galG a0 k R0 j i x` for all x (from C-a; at x = 0 both sides are 0 by `Jv_hasFDerivAt_zero`). Lifted version for `GALift`. |
| C-c `T3_galG_reg` | Package: (i) `galG a0 k R0 i j 0 = 0`; (ii) `ContDiffAt ℝ 2 (galG a0 k R0 i j) x` whenever sq3 x != 0 (via C-a: sqrt, quotients, products; finite level 2 only, never top); (iii) component bound `abs (galG a0 k R0 i j x) <= 2*k*sqrt(sq3 x)/(a0*R0^2)` for all x (from C-a and g <= k*r/R0^2); (iv) lifted versions at points with `Fin.tail z != 0` (chain rule through `Fin.tail`, which is continuous linear). |
| C-d `T4_energy_conserved_galaxy_weak` | For a0 > 0, R0 > 0, 0 <= k, A > 0, T >= 0, psi : Fin 4 -> R with `ContDiff ℝ 2 psi`, compact Ks with `SuppKI (Ioo (-1) (T+1)) Ks psi`, and the wave equation asked ONLY off the centre worldline: `∀ z, z 0 ∈ Ioo (-1) (T+1) → Fin.tail z != 0 → A * pdi (pdi psi 0) 0 z = ∑ j, pdi (gflux GALift psi j) j.succ z` — then `∀ t s ∈ Ioo (-1) (T+1), energy (fun _ => A) GALift psi t = energy (fun _ => A) GALift psi s`. This is the weak-form supply of `growth_bound_galaxy`'s `hcons`: the classical pointwise local conservation law fails at the centre (eDen is not differentiable there), but the INTEGRATED identity survives because galG vanishes at the centre and the flux is O(r) there. Proof route (frozen, not the result): differentiated-under-integral via the explicit time-derivative of the slice integrand (which needs NO differentiability of galG, since galG is evaluated at the fixed spatial point along the curve t -> emb t y), pointwise local conservation applied only where sq3 != 0 plus a.e.-congruence (`ae_ne_zero3`), and the spatial-divergence-integral-vanishing step done by an excision/cutoff argument (`sigma_eps * ecur` globally C^1 via the Smooth5-style sE smoothing, `sliceInt_pdi_succI` on the product, annulus estimates using T3(iii) and the O(r) flux). |
| C-e `T5_growth_bound_galaxy_discharged` | Corollary: under T4's hypotheses (with K := fun _ => A, k0 := A), the conclusion of `growth_bound_galaxy` holds for `galG` with `hcons` DISCHARGED: `∀ t ∈ Icc 0 T, l2s psi t <= (l2s psi 0 + 2 * energy (fun _ => A) GALift psi 0 / (A * eps^2)) * exp (eps * t)`. Instantiates `growth_bound` (A6 D-a) through T4; no new analysis. |
| W1 witness (k = 0) | T4/T5's hypothesis set is non-vacuous at k = 0: galG vanishes identically then (vGal = 0, `Jv_hasFDerivAt_zero`), so any nonzero time-independent compactly supported C^2 profile solves the off-centre equation trivially; built from the record's bump machinery (e.g. a `phiW`/`psiX`-style bump or `Real.smoothTransition` products), with nonzeroness certified. At k > 0 the hypothesis set is NOT witnessed here: existence of galaxy-medium solutions is the separate A6 open item and out of scope. |
| M-a exploration verdict | A rerunnable sympy script derives, for the structure G = p(r) Id + q(r) xhat(x) (x) exposed by C-a (p = g/(a0+g), q = a0 g/(a0+g)^2), the bulkG of `morawetz_identity_G` for trial radial multipliers a = phi(r) x/(r+R)-type and b = beta(r), reduced to a quadratic form in the jet invariants (psi_t^2, radial/tangential gradient splits, psi^2). Output captured to a .out file with every printed number labelled by its hypothesis set (a0, k, R0, R, r values). Verdict: either a coefficient system solvable by an exhibited family (outcome A input) or explicit sign failures (outcome B input). The script is a search instrument, not a proof; nothing enters the record on its authority alone. |
| M-b `T6_morawetz_identity_galaxy` | `morawetz_identity_G` (A4, IdentityG5) instantiated at `GALift`: for psi ContDiffAt 2 at z, z off the centre worldline, a, b time-independent and differentiable/C^2 respectively, `hsym` from T2, and `hG` differentiability from T3(iv): the identity `(A psi_tt - div(GALift grad psi)) * mult a b psi z = pdi (mden A a b psi) 0 z + ∑ j, pdi (mcurG A a b GALift psi j) j.succ z + bulkG A a b GALift psi z` holds. Side conditions discharged constructively. |
| M-c outcome | EXACTLY ONE of: **outcome A** `T7_bulk_nonneg` — an exhibited multiplier family (explicit phi, beta, R with R > 0 and stated parameter/domain restrictions) with `bulkG A a b GALift psi z >= 0` certified in Lean at every z with rsq z > 0 (off centre), by reducing bulkG through C-a/C-b/T3 to coefficient conditions on (r, jet invariants) and closing them with ring/field_simp/positivity/nlinarith; scope word PROVED (scope: pointwise bulk off centre; the spacetime INTEGRATION step for galaxy local energy decay is then named OPEN). **outcome B** `T7_obstruction` — a precise obstruction: explicit parameters (a0, k, R0, R > 0), an explicit off-centre point z and explicit jet data (psi_t, grad psi, psi values) at which the bulkG of the candidate family evaluates to a strictly negative number, certified in Lean by exact evaluation (norm_num/ring after pdi reduction at the explicit point), together with the structural reason named (which bulkG term carries the sign and why: candidate is the radial-derivative term -(1/2) sum_k a_k pdi (G i j) k * (grad psi . grad psi) whose sign tracks the radial monotonicity of p, q, which changes at r = R0). Word per outcome: outcome A => LOCAL ENERGY DECAY INGREDIENT PROVED (scope) + integration step OPEN; outcome B => obstruction REPORTED, family refuted at the exhibited point, search left OPEN. |

## Thresholds, controls, failure rules

- Build: from source, one Lean process at a time, into an EMPTY folder OUTSIDE the repository, with the
  record's own lake build folder OFF the search path (SLP1 `build_slp1.py` pattern, REPO depth adjusted:
  this lane folder is three levels below the repo root, `LANE/../../..`). `LEAN_NUM_THREADS=2`,
  `nice -n 10`. SHA-256 anchors of every record source in the import closure, before = after.
  Peak resident memory reported. Run ends with the line `QW4EC BUILD OK` only if everything holds.
- Axioms: `#audit_axioms`-style walk over namespace `QW4EC`: every theorem on
  [propext, Classical.choice, Quot.sound] or fewer; zero sorryAx. Source scan: no
  sorry/admit/axiom/unsafe/native_decide/implemented_by in lane code lines.
- Finite ContDiff levels only (level 2 where stated; never `ContDiff ℝ ⊤`).
- Twins (each must FAIL on content: non-zero exit and an error inside the twin file, not an import or
  object-file error) with one control each (the mutation undone, must COMPILE):
  | tag | files | mutation |
  |---|---|---|
  | TW1 | `twins/QW4EC_TW1.lean`, `twins/controls/QW4EC_TW1_control.lean` | T3 mutated to claim `ContDiffAt ℝ 1 (galG ...) 0` at the CENTRE (false for k > 0: the medium behaves like |x| there); control states T3 as frozen. |
  | TW2 | `twins/QW4EC_TW2.lean`, `twins/controls/QW4EC_TW2_control.lean` | C-a mutated: anisotropic denominator `(a0+g)^2` replaced by `(a0+g)` (centre term kept, wrong power); control states C-a as frozen. |
  | TW3 | `twins/QW4EC_TW3.lean`, `twins/controls/QW4EC_TW3_control.lean` | M-c: the bulk value at the exhibited configuration asserted >= 0 when the computation shows it negative (negative bulk presented as positive); control states the true signed inequality. If outcome A fires instead, TW3 mutates the exhibited family's coefficient signs so the nonnegativity proof breaks, and the control is the frozen outcome-A statement. |
  | TW4 | `twins/QW4EC_TW4.lean`, `twins/controls/QW4EC_TW4_control.lean` | T4 mutated: the pointwise local-conservation identity asserted AT the centre worldline (centre term dropped from the excision structure); control states the off-centre identity as frozen. |
  A twin that passes means the criteria were wrong: say so in DEPARTURES.md.
- Numbers: every number printed in REPORT.md or a .out capture carries its source file and the exact
  hypothesis set it depends on. Nothing enters the record without a rerunnable script.
- Commit discipline: FROZEN_CRITERIA.md committed alone (done first); the result commit lands on top;
  pathspec-only `git add`; `git diff --cached --name-status` checked before every commit; `index.lock`
  polled, never deleted; timed-out commits checked with `git log --oneline -3 -- <lane folder>` before
  retry. No absolute repo paths inside committed outputs. Scratch stays in `_scratch/`, not committed.

## Words (house style, exactly)

PROVED (scope) / PROVED MODULO <named step> is NOT used here / OPEN (step) / REFUTED / NOT EVALUATED /
STATEMENT FALSE. Claim closure only for the scope actually established. Expected shape of the verdict
table: item 1 PROVED (scope: weak/integrated conservation for the record's galG on the window class,
equation asked off the centre) or OPEN (step) naming the first blocked step; item 2 per outcome A/B
above, with the integration step for galaxy local energy decay remaining OPEN unless M-c delivers an
integrated estimate (not expected: the record's integration machinery is constant-medium only).

## Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone); `REPORT.md`; lane Lean modules
`QW4EC_Form.lean`, `QW4EC_Centr.lean`, `QW4EC_Mor.lean`; `build_qw4ec.py` and captured
`qw4ec_build.out`, `qw4ec_axioms.out`, `qw4ec_twins.out`, `qw4ec_anchors.out`;
`explore_bulk.py` + captured `.out`; `QW4_ELV1_CENTER_results.json`; `twins/` + `twins/controls/`;
`DEPARTURES.md` (lane departures numbered QD1..); `SOURCES.md` (every record file read, with commit
pin). The run ends with `QW4EC BUILD OK` only if everything holds; otherwise `QW4EC BUILD FAILED`
and the failure is reported honestly.

## Limits

All statements are classical (C^2 solutions, compact support on a window). `galG` is the record's
definition, not re-derived. The k = 0 witness certifies non-vacuity only at k = 0; at k > 0 existence
of galaxy-medium solutions remains the separate A6 open item. A proof in Lean is not evidence about
nature. κ = 1/2, 5.41 and L* stay FITTED; footings never pooled.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
