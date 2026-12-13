# QW5_ELV1_FINISH — FROZEN CRITERIA (wave 2026-12-12)

Lane QW5_ELV1_FINISH, the shared landing branch (main) of Carl Zimmerman's physics repo. Read the
wave brief `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` and `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`
first. This file is committed ALONE, before any script, number, Lean file or build output exists in
this folder. Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and
L* stay FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2;
neither footing enters: every statement here is parameter-free in a0).

## The question

`QW4_ELV1_CENTER` (wave 2026-12-11) proved the excision core of ELV1 A6 item 1 — the lemma
`flux_integral_zero` (a compactly supported continuous current, C^1 off the centre and O(|x|) there,
has divergence with vanishing integral), the slice-differentiation lemma
`hasDerivAt_sliceIntI_cont` in the continuity form the route needs, `continuous_dEdt`, the explicit
medium form C-a, symmetry C-b, regularity C-c and the Morawetz identity T6 — and left item 1 at
**OPEN (step)**: the two pointwise lemmas `hasDerivAt_eDen_gal` and `pdi_eDen_zero` did not compile,
and the bound assembly C-d-ii behind them was not reached. This lane owns exactly that remainder:
prove the two blocked pointwise lemmas, assemble the weak-form energy identity for the record's
galaxy medium `galG`, and discharge the hypothesis `hcons` of `growth_bound_galaxy` (A6 departure
D33). Nothing else is attempted.

Read before freezing (all read-only; none of it is a result of this lane):

- `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/` in full: `REPORT.md`, `FROZEN_CRITERIA.md`,
  `DEPARTURES.md`, `SOURCES.md`, `QW4EC_Form.lean`, `QW4EC_Centr.lean`, `QW4EC_Mor.lean`.
- The record ELV1 modules the import closure needs: `ELV1/Galaxy5.lean`, `ELV1/Slice6.lean`,
  `ELV1/Wave4.lean`, `ELV1/Energy4.lean`, `ELV1/Domain3.lean`, `ELV1/Integrate5.lean`,
  `ELV1/Grow7.lean`, `ELV1/IdentityG5.lean`, `ELV1/Smooth5.lean`, and the root `ELV1.lean`.

This lane IMPORTS the QW4 lane's two modules `QW4EC_Form` and `QW4EC_Centr` (read-only): `GALift`,
`galG_explicit`, `galG_comm`, `galG_contDiffAt`, `galG_bound`, `GALift_contDiffAt`,
`GALift_differentiableAt`, `GALift_pdi_zero`, `cut`, `flux_integral_zero`, `dEdt`,
`continuous_dEdt`, `hasDerivAt_sliceIntI_cont` are USED, not re-derived and not copied. No file of
that lane (or of any other lane, or any record file) is edited; if a sibling edit appears mid-run it
is reported, never overwritten.

The mathematical point of the two blocked lemmas: `eDen` is **not** differentiable at the centre
(the medium is only O(|x|) there, C-c iii), so the 4-D partial `pdi (eDen …) 0` is junk at the
centre and `hasDerivAt_time` cannot be applied to `eDen ∘ emb`. But along the curve
`s ↦ emb s y = (s, y)` the medium is **constant** (`GALift … i j (emb s y) = galG … i j y`, exactly,
`GALift_emb`), so the slice function is a polynomial in the finitely many scalar functions
`s ↦ pdi ψ μ (emb s y)`, each of which is differentiable in `s` because ψ is C². The slice
derivative therefore exists at **every** y, the centre included, and equals `dEdt` — the formal
time derivative with the medium held at the fixed spatial point, which contains no derivative of
`galG`. That is the identity QW4 could not compile and the one this lane freezes.

## Frozen statements

All statements live in namespace `QW5EF`, with `open ELV1.D3`, and use the record's `eDen`, `ecur`,
`gflux`, `energy`, `l2s`, `emb`, `pdi`, `SuppKI`, `Ioo`, and the QW4 lane's `GALift`, `dEdt`,
`flux_integral_zero`, `hasDerivAt_sliceIntI_cont`. `A : ℝ` is the record's `K` slot (`K = fun _ => A`).

| id | statement |
|---|---|
| F1 `hasDerivAt_eDen_gal` | For a0 > 0, R0 > 0, 0 <= k, A : ℝ, ψ with `ContDiff ℝ 2 ψ`, and **every** `t : ℝ` and **every** `y : Fin 3 → ℝ` — the centre `y = 0` included — `HasDerivAt (fun s => eDen (fun _ => A) (GALift a0 k R0) ψ (emb s y)) (dEdt A (GALift a0 k R0) ψ (emb t y)) t`. No differentiability of `galG` is used; none is available at the centre. |
| F2 `pdi_eDen_zero` | For a0 > 0, R0 > 0, 0 <= k, A : ℝ, ψ C², and `z` with `Fin.tail z ≠ 0`: `pdi (eDen (fun _ => A) (GALift a0 k R0) ψ) 0 z - dEdt A (GALift a0 k R0) ψ z = 0` (the medium's own time derivative contributes nothing), with the equality form `pdi_eDen_eq_dEdt` as its corollary. Off the centre worldline only: at the centre `pdi (eDen …) 0` is junk and no statement is made there. |
| F3 `energy_flux_integral_zero` | For a0 > 0, R0 > 0, 0 <= k, A : ℝ, ψ C², `T >= 0`, `Ks` compact with `SuppKI (Ioo (-1) (T+1)) Ks ψ`, and `t0 ∈ Ioo (-1) (T+1)`: `∫ y, dEdt A (GALift a0 k R0) ψ (emb t0 y) = 0`. Discharged by `flux_integral_zero` with the current `c j := fun y => ecur (GALift a0 k R0) ψ j (emb t0 y)`, the O(|x|) flux bound `|c j y| <= C * sqrt (sq3 y)` (from C-c iii) and the a.e. divergence identity (F2 + `local_conservation`, a.e. in y by `ae_ne_zero3`). |
| F4 `T4_energy_conserved_galaxy_weak` | Under the QW4-frozen C-d hypothesis set — a0 > 0, R0 > 0, 0 <= k, A > 0, T >= 0, ψ C², `Ks` compact with `SuppKI (Ioo (-1) (T+1)) Ks ψ`, and the wave equation asked ONLY off the centre worldline, `∀ z, z 0 ∈ Ioo (-1) (T+1) → Fin.tail z ≠ 0 → A * pdi (pdi ψ 0) 0 z = ∑ j, pdi (gflux (GALift a0 k R0) ψ j) j.succ z` — then `∀ t ∈ Ioo (-1) (T+1), ∀ s ∈ Ioo (-1) (T+1), energy (fun _ => A) (GALift a0 k R0) ψ t = energy (fun _ => A) (GALift a0 k R0) ψ s`. |
| F5 `T5_growth_bound_galaxy_discharged` | Corollary of F4 through A6's `growth_bound` (Grow7 D-a) with `hcons` DISCHARGED: for a0 > 0, R0 > 0, 0 <= k, `k0 > 0`, `ε > 0`, `T >= 0`, ψ C², `K` continuous with `k0 <= K`, `Ks` compact, `SuppKI (Ioo (-1) (T+1)) Ks ψ` and the off-centre wave equation: `∀ t ∈ Icc 0 T, l2s ψ t <= (l2s ψ 0 + 2 * energy K (GALift a0 k R0) ψ 0 / (k0 * ε ^ 2)) * Real.exp (ε * t)`. No new analysis: F4 supplies `hcons`. |
| F6 `galG_contDiffAt1_off`, `continuous_ecur_gal`, `ecur_gal_slice_bound` | The three interface facts F3 consumes, stated and proved in this lane: `ContDiffAt ℝ 1 (ecur (GALift …) ψ j) z` off the centre worldline; `Continuous (fun y => ecur (GALift …) ψ j (emb t y))`; the O(|x|) bound `|ecur (GALift …) ψ j (emb t y)| <= C * sqrt (sq3 y)` with one constant C over the window. |
| W1 witness (k = 0) | The F4/F5 hypothesis set is NON-VACUOUS at k = 0: `galG 0 R0 i j = 0` identically (`vGal = 0`, `Jv_hasFDerivAt_zero`), so an explicit non-zero C² compactly supported time-independent profile satisfies the off-centre wave equation trivially, and `energy` is conserved by F4. At k > 0 the hypothesis set is NOT witnessed here: existence of galaxy-medium solutions is the separate A6 open item and out of scope. |

No hypothesis may be added to any frozen statement. The wave equation is asked ONLY off the centre
worldline in F3/F4/F5, exactly as QW4 froze it; nothing is asked at the centre. Every statement is
parameter-free in the footing a0 (a0 here is the record's own symbol in `galG`, not a measured
value).

## Thresholds, controls, failure rules

- Build: from source, one Lean process at a time, into an EMPTY folder OUTSIDE the repository, with
  the record's own lake build folder OFF the search path (pattern of
  `closure_2026_12_11/SLP1_radial_slip/build_slp1.py`; this lane folder is three levels below the
  repo root). Toolchain Lean 4.34.0-rc2, Mathlib revision 85e3a25e006c. `LEAN_NUM_THREADS=2`,
  `nice -n 10`. SHA-256 anchors of every record source in the import closure AND of the two imported
  QW4 lane modules, before = after. Peak resident memory reported. The run ends with the line
  `QW5EF BUILD OK` only if everything holds; otherwise `QW5EF BUILD FAILED` and the failure is
  reported honestly.
- Axioms: an environment walk over namespace `QW5EF`: every theorem on exactly
  `[propext, Classical.choice, Quot.sound]` or fewer; non-standard 0; zero sorryAx. Source scan: no
  `sorry` / `admit` / `axiom` / `unsafe` / `native_decide` / `implemented_by` in lane code lines.
- Finite ContDiff levels only (level 1 or 2 where stated; never `ContDiff ℝ ⊤`).
- Twins (each must FAIL on content: non-zero exit AND an error inside the twin file, not an import
  or object-file error) with one control each (the mutation undone, must COMPILE):
  | tag | files | mutation |
  |---|---|---|
  | TW1 | `twins/QW5EF_TW1.lean`, `twins/controls/QW5EF_TW1_control.lean` | **drop the O(|x|) centre regularity**: claim `ContDiffAt ℝ 1 (galG a0 k R0 i j) 0` at the CENTRE (false for k > 0: the medium behaves like |x| there). Control states the frozen O(|x|) bound `galG_bound` that supplies the centre regularity actually used. |
  | TW2 | `twins/QW5EF_TW2.lean`, `twins/controls/QW5EF_TW2_control.lean` | **flip the galG sign**: claim the frozen explicit form with its right-hand side negated at an explicit off-centre point; false on content (the diagonal entry is positive there). Control states C-a as frozen. |
  | TW3 | `twins/QW5EF_TW3.lean`, `twins/controls/QW5EF_TW3_control.lean` | **F1 with a wrong derivative**: the pointwise slice derivative asserted with the sign of the kinetic (A) term flipped; false on content wherever `pdi ψ 0 * pdi (pdi ψ 0) 0 ≠ 0`. Control states F1 as frozen. |
  | TW4 | `twins/QW5EF_TW4.lean`, `twins/controls/QW5EF_TW4_control.lean` | **F4 with the centre term dropped**: the pointwise local-conservation identity asserted AT the centre worldline (the excision structure removed), which needs the medium differentiable at the centre and is therefore unavailable. Control states the off-centre identity as frozen. |
  A twin that passes means the criteria were wrong: say so in `DEPARTURES.md`.
- Numbers: every number printed in `REPORT.md` or a `.out` capture carries its source file and the
  exact hypothesis set it depends on. Nothing enters the record without a rerunnable script. No
  fabricated numbers.
- Commit discipline: `FROZEN_CRITERIA.md` committed alone (done first); the result commit lands on
  top; pathspec-only `git add` over files this lane created; `git diff --cached --name-status`
  checked before every commit; foreign files unstaged; `.git/index.lock` polled in a bounded loop,
  never deleted; a timed-out commit is checked with `git log --oneline -3 -- <lane folder>` before
  any retry; never rewrite history, never delete a file. No absolute repo paths inside committed
  outputs. `_scratch/` stays untracked and is not committed.

## Words (house style, exactly)

PROVED (scope) / PROVED MODULO <named step> (exact) / OPEN (step) / REFUTED / NOT EVALUATED /
STATEMENT FALSE. Claim closure only for the scope actually established. A negative result is a
deliverable; an invented PASS is the one fatal error.

## Deliverables

`FROZEN_CRITERIA.md` (this file, committed alone); `REPORT.md`; `DEPARTURES.md`; `SOURCES.md`;
lane Lean modules; `build_qw5ef.py` and captured `.out` files (build, axioms, twins, anchors);
`QW5_ELV1_FINISH_results.json`; `twins/` + `twins/controls/`.

## Limits

All statements are classical (C² solutions, compact support on a window). `galG` is the record's
definition, not re-derived. A proof in Lean is not evidence about nature. The k = 0 witness
certifies non-vacuity only at k = 0; existence of galaxy-medium solutions at k > 0 remains the
separate A6 open item and is NOT claimed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
