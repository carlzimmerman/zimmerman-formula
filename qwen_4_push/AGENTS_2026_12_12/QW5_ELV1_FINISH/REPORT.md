# QW5_ELV1_FINISH — RESULT (wave 2026-12-12): the ELV1_CENTER item 1 OPEN step is closed

Lane QW5_ELV1_FINISH, running on main under the committed frozen criteria `FROZEN_CRITERIA.md` (this
file was committed alone, commit f47fda2093, before any script, number, Lean file or build output
existed in this folder — see `SOURCES.md`). Information only: this adopts nothing and changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled (neither footing enters: every statement
here is parameter-free in a0, the record's own symbol inside `galG`).

## The question, and the answer in one line

`QW4_ELV1_CENTER` (wave 2026-12-11, pin 2463162d9b) proved the analytic core of ELV1 A6 item 1 — the
excision lemma `flux_integral_zero`, the slice-differentiation lemma `hasDerivAt_sliceIntI_cont` in the
continuity form the route needs, `continuous_dEdt`, the explicit medium form C-a, symmetry C-b,
regularity C-c and the Morawetz identity T6 — and left the item at **OPEN (step)**: the two pointwise
lemmas `hasDerivAt_eDen_gal` and `pdi_eDen_zero` did not compile, and the bound assembly behind them
was not reached. **This lane closes that step: item 1 is now PROVED (scope), and `hcons` of
`growth_bound_galaxy` is DISCHARGED at the constant slot `K = fun _ => A` (k0 = A > 0), the instance
QW4's C-e freezes.**

The point that makes the two lemmas work — QW4's route intended it, its proof attempt did not compile
(their QD1: tactic failures in the derivative bookkeeping, not a mathematical obstruction) — is that
`eDen` is NOT differentiable at the centre (the medium is only O(|x|) there, C-c iii), so the record's
`hasDerivAt_time` cannot be applied to `eDen ∘ emb` and the 4-D partial `pdi (eDen …) 0` is junk at the
centre. **But along the curve `s ↦ emb s y = (s, y)` the medium is exactly constant**
(`GALift a0 k R0 i j (emb s y) = galG a0 k R0 i j y`
by `GALift_emb`, in every spatial direction), so the slice function is a polynomial in the finitely
many scalar functions `s ↦ pdi ψ μ (emb s y)`, each differentiable in s because ψ is C². The slice
derivative therefore exists at EVERY y — the centre included — and equals `dEdt`, the formal time
derivative with the medium held at the fixed spatial point, which contains no derivative of `galG`.
Off the centre, uniqueness of the derivative then identifies it with the genuine 4-D partial, which is
where the medium's own time derivative is seen to contribute nothing.

## Verdict table (lane words; scope claimed only as established)

| id | frozen statement | word |
|---|---|---|
| F1 | `hasDerivAt_eDen_gal` — the slice derivative of `eDen A GALift ψ` in t, at EVERY y including the centre, equals `dEdt A GALift ψ` | **PROVED (scope: a0 > 0, R0 > 0, 0 ≤ k, A, ψ C², every t and y; no differentiability of the medium used)** |
| F2 | `pdi_eDen_zero` — off the centre worldline `pdi (eDen …) 0 z − dEdt … z = 0` (the medium's own time derivative contributes nothing) | **PROVED (scope: off the centre only; nothing is asserted at the centre, where `pdi` is junk)** |
| F3 | `energy_flux_integral_zero` — `∫ y, dEdt A GALift ψ (emb t0 y) = 0` on the window | **PROVED (scope: as stated; the O(\|x\|) flux bound does the work)** |
| F4 | `T4_energy_conserved_galaxy_weak` — QW4's frozen C-d: `energy (fun _ => A) GALift ψ` constant on `Ioo (-1) (T+1)`, wave equation asked ONLY off the centre worldline | **PROVED (scope: a0 > 0, R0 > 0, 0 ≤ k, A > 0, T ≥ 0, ψ C², compact support, off-centre equation)** |
| F5 | `T5_growth_bound_galaxy_discharged` — A6's `growth_bound` with `hcons` DISCHARGED | **PROVED (scope: constant slot K = fun _ => A, k0 = A > 0).** The general continuous-K statement is delivered as `T5_growth_bound_galaxy_slot` with the slot as an explicit hypothesis — **PROVED (scope: hcons assumed, exactly D33's class)**; it cannot be discharged there (D1) |
| F6 | the three interface facts F3 consumes (C¹ off centre, continuity, one O(\|x\|) constant) | **PROVED (scope: as stated)** |
| W1 | the k = 0 witness | **PROVED (scope: k = 0 ONLY)** |

**Item 1 = PROVED (scope).** A6's own word is the record's to change, not this lane's: children never
write gate words. What is claimed here is exactly the scope printed above, and nothing else.

## 1. What Lean proves (namespace QW5EF; three lane modules; 30 theorems, `qw5ef_axioms.out`)

`QW5EF_Ptwise.lean` (imports the QW4 lane's `QW4EC_Form`, `QW4EC_Centr`, read-only):

| theorem | statement |
|---|---|
| `galG_emb_const` | `GALift … i j (emb s y) = galG … i j y`: the medium is constant along the time slice |
| `hasDerivAt_eDen_gal` (F1) | `HasDerivAt (fun s => eDen (fun _ => A) (GALift …) ψ (emb s y)) (dEdt A (GALift …) ψ (emb t y)) t`, at every `t` and every `y`, the centre included. Proof: product rule on `A (P₀)²` and on each `galG i j y · P_i P_j`, the coefficients being constants in s; `HasDerivAt.fun_sum` over the 3×3 sum; the result matched to `dEdt` by `GALift_emb` |
| `differentiableAt_eDen_gal` | `eDen A GALift ψ` is differentiable at every off-centre z (the medium is C¹ there) |
| `pdi_eDen_eq_dEdt` (F2, equality form) | off the centre: `pdi (eDen …) 0 z = dEdt … z`, by **uniqueness of the derivative**: `hasDerivAt_time` (the record) gives the other candidate, F1 gives the first |
| `pdi_eDen_zero` (F2, residue form) | the difference vanishes |

`QW5EF_Bound.lean`:

| theorem | statement |
|---|---|
| `contDiffAt_ecur_gal` | `ecur GALift ψ j` is C¹ at every off-centre spacetime point |
| `contDiffAt_ecur_gal_slice`, `continuous_ecur_gal_slice` | the current's slice is C¹ off the spatial centre and continuous everywhere |
| `ecur_gal_slice_bound` (F6) | ONE constant over the window: `\|ecur GALift ψ j (emb t y)\| ≤ C √(sq3 y)`; constants from compactness of the spacetime window `Icc (-1) (T+1) × Ks` and the medium's O(\|x\|) bound C-c iii |
| `dEdt_gal_slice_zero`, `continuous_dEdt_gal_slice` | the formal derivative's slice is supported where ψ is, and continuous |
| `energy_flux_integral_zero` (F3) | `∫ y, dEdt A GALift ψ (emb t0 y) = 0`: QW4's `flux_integral_zero` applied with the current `ecur GALift ψ j ∘ emb t0` and `g = dEdt ∘ emb t0`; the divergence identity is F2 + the record's `local_conservation`, a.e. in y (`ae_ne_zero3`) |

`QW5EF_Energy.lean`:

| theorem | statement |
|---|---|
| `suppKI_eDen_gal`, `suppKI_dEdt_gal`, `continuous_eDen_gal` | the two slice integrands are continuous and supported where ψ is |
| `T4_energy_conserved_galaxy_weak` (F4) | QW4's frozen C-d, proved: `∀ t s ∈ Ioo (-1) (T+1), energy (fun _ => A) GALift ψ t = energy … s`. Route: `hasDerivAt_sliceIntI_cont` with F1 as the pointwise derivative, F3 killing the derivative's integral, then the monotonicity argument of the record's `energy_conservedW` |
| `galG_psd` | the medium's quadratic form is non-negative (from `galG_lower`) |
| `T5_growth_bound_galaxy_slot` (F5, general K) | A6's `growth_bound` with `hcons` as an explicit hypothesis |
| `T5_growth_bound_galaxy_discharged` (F5) | the same at `K = fun _ => A`, `k0 = A > 0`, `hcons` supplied by F4 |
| `galG_zero_k`, `GALift_zero_k` | at k = 0 the medium vanishes identically |
| `psiWit`, `contDiff_psiWit`, `pdi_psiWit_zero`, `psiWit_ne_zero`, `suppKI_psiWit`, `isCompact_Ks_wit`, `psiWit_wave` | the witness profile `smoothTransition(1 − sq3(tail z))`: C² (indeed C^∞), time-independent (`pdi ψ 0 = 0`), supported in `{sq3 y ≤ 2}`, value 1 at the spatial origin |
| `witness_k0` (W1) | the F4/F5 hypothesis set is NON-VACUOUS at k = 0, with a non-zero profile, and F4's conclusion holds for it |
| `witness_k0_growth` (W1b) | the same witness satisfies F5's discharged growth bound (`K = fun _ => A`, `k0 = A`), so F5's hypothesis set is non-vacuous at k = 0 too |

## 2. Item 1 in words: exactly what was blocked and how each step is closed

QW4's frozen route had three stages. Stage (c), the excision, was already PROVED there
(`flux_integral_zero`, including the two error estimates and the eps → 0 limit), as were the
slice-differentiation lemma in the continuity form and the continuity of `dEdt`. This lane supplies
the two missing links and the assembly:

1. **F1 — the pointwise derivative at every point, the centre included.** No differentiability of
   `galG` is used anywhere in this lemma, because along the slice the medium is a constant. The
   centre is therefore not special for the *time* derivative: what fails at the centre is the
   *spatial* one, and the route never needs it.
2. **F2 — the identification off the centre.** `pdi (eDen …) 0 z` is the derivative of the same
   slice, so uniqueness gives it equals `dEdt` — the medium's ∂_t contributes nothing because the
   medium is time-independent (`GALift_pdi_zero`), exactly as the frozen C-c (iv) says.
3. **F3 — the integral of the derivative vanishes.** `flux_integral_zero` needs a current that is
   continuous, C¹ off the centre, O(|x|) there, compactly supported, with continuous compactly
   supported divergence. The current is `ecur GALift ψ j ∘ emb t0`; the O(|x|) bound is C-c iii used
   once (`ecur_gal_slice_bound`, one constant over the whole window); the divergence identity holds
   a.e. in y and is *not* continuous at the centre — which is why the lemma is applied with
   `g := dEdt ∘ emb t0` (manifestly continuous) rather than with the divergence itself.
4. **F4 — the assembly.** `hasDerivAt_sliceIntI_cont` gives `d/dt energy = ∫ dEdt`, F3 makes that 0,
   and the derivative-vanishing-on-an-interval argument of `energy_conservedW` gives constancy.
5. **F5 — the slot.** `growth_bound` (A6 D-a) consumes `hcons`; F4 is exactly `hcons` at the
   constant slot, so the growth bound holds with nothing assumed beyond the off-centre wave equation.

No hypothesis was added anywhere: the wave equation is asked only off the centre worldline, the
support is the record's `SuppKI` on the window, and the medium is the record's `galG` — not
re-derived.

## 3. What is NOT claimed

- **General continuous K.** `growth_bound_galaxy` (Grow7, D33) carries a general continuous `K` with
  `hcons`. F4 is stated for the constant slot `K = fun _ => A`, which is what QW4 froze; a general
  continuous `K` has no time-slice derivative, so the F1/F2 route does not apply and the slot is not
  discharged there. `T5_growth_bound_galaxy_slot` delivers that case with the slot as an explicit
  hypothesis. See `DEPARTURES.md` D1.
- **Nothing at the centre worldline is asserted to be differentiable.** F2, the F3 divergence
  identity (a.e. in y) and F4's wave equation all exclude the centre, exactly as QW4 froze C-d.
- **Existence at k > 0.** The witness certifies non-vacuity at k = 0 only; existence of
  galaxy-medium solutions at k > 0 is the separate A6 open item and is out of scope.
- **Galaxy local energy decay.** Untouched. QW4's M-c outcome B (four natural multiplier families
  refuted at sympy-exact rational data; no non-negative-bulk family found) stands, and the
  integration step from a bulk bound to decay remains OPEN.
- **A6's word.** Not changed by this lane. It is information, not a gate word.

## 4. Checks (all numbers from the captures named; no others)

- **Build**: from source, one Lean process at a time, into an EMPTY folder outside the repository,
  with the record's own lake build folder OFF `LEAN_PATH`; toolchain Lean 4.34.0-rc2, Mathlib
  revision 85e3a25e006c35636f0e53b0e9296caca2685bc0. Modules: **19 record + 2 imported QW4 lane
  modules + 3 lane modules**, every one `exit 0, errors 0, sorry-warnings 0` (`qw5ef_build.out`).
- **Axioms**: `AUDIT QW5EF: theorems 30, non-standard 0` — every theorem under namespace QW5EF on
  exactly `[propext, Classical.choice, Quot.sound]`, zero `sorryAx` (`qw5ef_axioms.out`).
- **Source scan**: `sorry / admit / axiom / native_decide / unsafe / implemented_by` code lines: **0**.
- **Twins**: **4/4 fail on content**, each with a non-zero exit and an error inside the twin file
  (`qw5ef_twins.out`): TW1 drops the O(|x|) centre regularity (C¹ at the centre claimed; false for
  k > 0); TW2 flips the `galG` sign at the explicit point x = (1,0,0), a0 = k = R0 = 1, where the
  0–0 entry is **+5/9** — the twin asserts −5/9 and `norm_num` refutes it; TW3 asserts F1 with the
  kinetic term's sign flipped; TW4 asserts the pointwise conservation law AT the centre worldline.
- **Controls**: **4/4 compile** (the mutation undone in each). The control of TW2 is a real
  computation: `QW5EF_TW2C.control_galG_explicit_value : galG 1 1 1 0 0 xW = 5/9`, with
  `xW = (1,0,0)`, obtained by exact evaluation in Lean from C-a (p = 1/3, q = 2/9, p + q = 5/9),
  under the hypothesis set a0 = 1 > 0, k = 1 ≥ 0, R0 = 1 > 0, sq3 xW = 1 ≠ 0.
- **Anchors**: SHA-256 of all 19 record sources in the closure AND of the two imported QW4 lane
  modules, before = after: **unchanged** (`qw5ef_anchors.out`).
- **Peak resident memory** of the largest child process: **3,150,364,672 BYTES (Darwin ru_maxrss)
  = 3.150 GB** (`qw5ef_build.out`).
- **Run verdict line**: `QW5EF BUILD OK`.

## 5. Departures and provenance

- `DEPARTURES.md` D1–D8: D1 the F5 scope (constant slot discharged; general K only with the slot as
  a hypothesis); D2 the two QW4 modules imported, compiled from source and anchored; D3 the
  `pdi_eDen_zero` naming and the two forms delivered; D4 the unused binders (F1 carries a0 > 0,
  R0 > 0, 0 ≤ k as frozen though the slice derivative needs only ψ C²; F3 omits T ≥ 0, which
  `growth_bound` needs and F4/F5 carry); D5 the witness profile choice; D6 the frozen route
  followed and the centre never differentiated; D7 the centre excluded wherever `pdi` is junk;
  D8 commit provenance.
- Commit provenance: `FROZEN_CRITERIA.md` alone in **f47fda2093**; the result commit **0e054bc2bb** is
  pathspec-only over this folder (20 files, checked with `git diff --cached --name-status`, no foreign
  file staged); a third, no-number-changed commit **ede4a48633** quotes the twin/control rows in full
  so §6 is verbatim. `git diff --cached --name-status` was checked before every commit and foreign
  files unstaged; the index lock was polled in a bounded loop (never deleted) and the commit retried
  after a sibling released it; no sibling or record file was edited; `_scratch/` is untracked and not
  committed.

## 6. Build capture (verbatim lines from the captures)

```
qw5ef_build.out (selected lines):
# record modules in the import closure: 19; imported QW4 lane modules: 2; lane modules: 3
QW5EF_Ptwise exit 0 3s errors 0 sorry-warnings 0 source qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/QW5EF_Ptwise.lean
QW5EF_Bound exit 0 2s errors 0 sorry-warnings 0 source qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/QW5EF_Bound.lean
QW5EF_Energy exit 0 2s errors 0 sorry-warnings 0 source qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/QW5EF_Energy.lean
QW5EF_AxAll exit 0; AUDIT QW5EF: theorems 30, non-standard 0
# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: 0
# controls compiling as required: 4/4
# twins failing as required: 4/4
# anchors: 19 record sources + 2 imported QW4 lane modules, unchanged
# peak resident memory of the largest child process: 3150364672 BYTES (Darwin ru_maxrss) = 3.150 GB
QW5EF BUILD OK

qw5ef_twins.out (all rows):
twin QW5EF_TW1 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/twins/QW5EF_TW1.lean:22:2: error: unsolved goals
twin QW5EF_TW2 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/twins/QW5EF_TW2.lean:28:66: error: unsolved goals
twin QW5EF_TW3 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/twins/QW5EF_TW3.lean:21:64: error: unsolved goals
twin QW5EF_TW4 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_12/QW5_ELV1_FINISH/twins/QW5EF_TW4.lean:26:38: error: unsolved goals
control QW5EF_TW1_control exit 0 -> COMPILES AS REQUIRED
control QW5EF_TW2_control exit 0 -> COMPILES AS REQUIRED
control QW5EF_TW3_control exit 0 -> COMPILES AS REQUIRED
control QW5EF_TW4_control exit 0 -> COMPILES AS REQUIRED

qw5ef_axioms.out (summary):
AUDIT QW5EF: theorems 30, non-standard 0
```

## 7. Remaining open steps (named, for the next wave)

1. **Existence of galaxy-medium solutions at k > 0** in Lean — the separate A6 open item; the k = 0
   witness is the only non-vacuity certificate here.
2. **The general-K conservation slot.** `hcons` is discharged only at the constant slot; a general
   continuous K has no time-slice derivative. A natural next step is to freeze the class of
   time-independent C¹ K and prove the corresponding F1/F2/F4 there.
3. **Galaxy local energy decay.** QW4's M-c outcome B stands (four natural multiplier families
   refuted at sympy-exact rational data); the Lean certificate of a strictly negative `bulkG` at an
   explicit off-centre point, a family with all four bulk coefficients non-negative, and the
   integration step from a bulk bound to decay are all still OPEN.
4. **Finite propagation speed** — out of scope everywhere in ELV1 so far.

## Limits

Classical statements only. `galG` is the record's definition, not re-derived. A proof in Lean is not
evidence about nature. The k = 0 witness certifies non-vacuity only at k = 0. kappa = 1/2, 5.41 and
L* stay FITTED; footings never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
