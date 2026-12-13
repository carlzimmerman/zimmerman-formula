# QW4_ELV1_CENTER — RESULT (wave 2026-12-11): weak-form galaxy energy conservation and variable-medium Morawetz

Lane QW4_ELV1_CENTER, restart under the committed frozen criteria `FROZEN_CRITERIA.md` (this file was
committed before any script, Lean file or build output existed in the folder; it appears in commit
3b39241092 — recorded in SOURCES.md). Carl's decision (2026-12-11). Information only: this adopts
nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled (neither
footing enters: every statement here is parameter-free in a0).

The question (ELV1 A6, commit 086f34dcf3, items 1 and 2 of its four open items):
(1) supply the energy-conservation hypothesis `hcons` of `growth_bound_galaxy` for the record's galaxy
medium `galG` in weak form at the centre, or refute it, or prove the classical identity under an added
regularity hypothesis; (2) construct a variable-medium Morawetz multiplier with non-negative bulk for
the anisotropic `galG`, or report the precise obstruction.

## Verdict table (lane words, scope claimed only as established)

| id | frozen statement | word |
|---|---|---|
| C-a | `T1_galG_explicit` — the record's `galG` equals p δ + q xhat⊗xhat, p = g/(a0+g), q = a0 g/(a0+g)², g = `gGal`, at every x with `sq3 x ≠ 0` (k = 0 included) | **PROVED (scope: a0 > 0, R0 > 0, 0 ≤ k, off the centre)** |
| C-b | `T2_galG_symm` — `galG i j x = galG j i x` for all x (centre included), and the lifted `GALift` version | **PROVED (scope: a0 > 0, R0 > 0, 0 ≤ k, all x)** |
| C-c | `T3_galG_reg` — (i) `galG … 0 = 0`; (ii) `ContDiffAt ℝ 2` off the centre; (iii) `|galG i j x| ≤ 2 k sqrt(sq3 x)/(a0 R0²)`; (iv) lifted versions, including time-independence `pdi (GALift i j) 0 z = 0` off the centre | **PROVED (scope: as stated, finite level 2 only)** |
| C-d | `T4_energy_conserved_galaxy_weak` — the weak energy identity on the window for `GALift` with the wave equation asked only off the centre | **OPEN (step: the pointwise slice-derivative identity `hasDerivAt_eDen_gal` and the bound assembly C-d-ii below; the analytic core of the frozen route — the excision lemma `flux_integral_zero` — is PROVED in this lane)** |
| C-e | `T5_growth_bound_galaxy_discharged` | **NOT EVALUATED (depends on C-d)** |
| W1 | the k = 0 witness | **NOT EVALUATED** |
| M-a | the frozen exploration verdict (sympy instrument) | **REPORTED (script; instrument, not a proof)** |
| M-b | `T6_morawetz_identity_galaxy` — the record's variable-medium Morawetz identity instantiated at `GALift` with the side conditions discharged | **PROVED (scope: pointwise, psi C², off the centre worldline, time-independent multiplier)** |
| M-c | outcome A or B | **outcome B REPORTED at script level** (the candidate radial families have strictly negative bulk coefficients at explicit rational data: exact sympy evaluation; the Lean certificate of a negative `bulkG` value is **OPEN (step)** — see section 5) |

Words per the frozen table: item 1 = **OPEN (step)**; item 2 = **outcome B reported (script), Lean
certificate OPEN (step)**. A6's own words are unchanged: galaxy local energy decay stays OPEN, and
`growth_bound_galaxy` (D33) still carries `hcons` as a hypothesis.

## 1. What Lean proves (library ELV1.D3 + lane namespace QW4EC; three lane modules)

`QW4EC_Form.lean` (imports `ELV1.Galaxy5`, `ELV1.Slice6`, `ELV1.IdentityG5`, `ELV1.Grow7`,
`ELV1.Smooth5`, `ELV1.Integrate5`):

| theorem | statement |
|---|---|
| `GALift` | the record's medium lifted to spacetime: `GALift a0 k R0 i j z = galG a0 k R0 i j (Fin.tail z)` |
| `GALift_emb` | `GALift … i j (emb t y) = galG … i j y` (the medium is a function of the spatial point only) |
| `tailCLM`, `tailCLM_single_zero`, `GALift_eq_comp` | `Fin.tail` as a continuous linear map, and `GALift = galG ∘ tailCLM` |
| `galG_apply`, `vGal_apply` | `galG i j x` is the i-th component of `DJv(vGal x) e_j`; `vGal x m = k x_m/(R0² + sq3 x)` |
| `galG_explicit` (C-a) | `galG i j x = (g/(a0+g)) δ_ij + (a0 g/(a0+g)²)(x_i x_j/sq3 x)`, `g = gGal k R0 x`, for `sq3 x ≠ 0`; the k = 0 case is included and both sides vanish |
| `galG_zero_centre`, `galG_centre_zero` | `galG … 0 = 0` |
| `galG_comm` (C-b), `GALift_comm` | the medium is symmetric, at every x and on the lift |
| `contDiff_sq3_fin3`, `galG_contDiffAt` (C-c ii) | `galG i j` is C² at every point with `sq3 x ≠ 0` (agreement with the explicit C² expression on a neighbourhood) |
| `abs_coord_le_sqrt_sq3`, `galG_bound` (C-c iii) | `|galG i j x| ≤ 2 k sqrt(sq3 x)/(a0 R0²)` for all x |
| `GALift_contDiffAt`, `GALift_differentiableAt`, `GALift_pdi_zero` (C-c iv) | the lifted versions at every z with `Fin.tail z ≠ 0`, including stationarity of the medium in time |

`QW4EC_Centr.lean`:

| theorem | statement |
|---|---|
| `cut`, `cut_zero`, `cut_one`, `cut_nonneg`, `cut_le_one`, `contDiff_cut`, `continuous_cut` | the smooth cutoff chi_eps(y) = smoothTransition((4|y|²-eps²)/(3 eps²)): 0 for |y|² ≤ eps²/4, 1 for eps² ≤ |y|², C¹, in [0,1] |
| `pdi_sq3`, `pdi_comp3`, `pdi_div_const`, `hasDerivAt_phase`, `pdi_cutphase`, `pdi_cut`, `pdi_cut_eq_zero` | the cutoff's derivative: `pdi (cut eps) j y = st'(phase) (8 y_j/(3 eps²))`, zero for `eps² < sq3 y` |
| `exists_deriv_smoothTransition_bound`, `cut_pdi_bound` | `|d_j chi_eps| ≤ M |y_j|/eps²` with one constant M independent of eps (M bounds `deriv smoothTransition` on [0,1] and the derivative vanishes outside) |
| `volume_sq3_le`, `measurableSet_sq3_le`, `volume_sq3_le_lt_top` | `volume {y | sq3 y ≤ eps²} ≤ ofReal((2 eps)³)` (sup-norm box) and it is finite |
| `integral_abs_le_of_support` | `|∫ f| ≤ C · volume(s)` for f supported in s with |f| ≤ C |
| `flux_integral_zero` | **THE EXCISION LEMMA**: a compactly supported continuous current c, C¹ off the centre and O(|x|) there (`|c j y| ≤ C sqrt(sq3 y)`), whose divergence is a continuous compactly supported g off the centre, has `∫ g = 0`. Proof: IBP against chi_eps (Mathlib's `integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`, whose hypotheses only ask differentiability on the other factor's support), the two error terms bounded by Cg·8eps³ and C·M·8eps³, then eps → 0 |
| `dEdt`, `continuous_dEdt` | the formal time derivative of the energy density with the medium HELD at the fixed spatial point (it contains no derivative of the medium), and its continuity |
| `hasDerivAt_sliceIntI_cont` | the slice-differentiation lemma with continuity of f and of f′ instead of C¹ (and the support of both on the window); this is the form C-d's route needs, since `eDen` is not C¹ at the centre |

`QW4EC_Mor.lean`:

| theorem | statement |
|---|---|
| `morawetz_identity_gal` (M-b, T6) | the record's variable-medium identity `morawetz_identity_G` at `GALift`: for psi C² at z off the centre, a differentiable and b C² at z, both time-independent, `(A psi_tt − div(GALift ∇psi)) · M = d_t(A psi_t M) + div P_G + bulkG`, with the medium's differentiability and symmetry discharged from C-c/C-b |

## 2. Item 1 in words: what is proved and what is the first blocked step

The frozen route for C-d was: differentiate the slice integrand in t with the medium at the fixed
spatial point (no differentiability of `galG`), use the pointwise conservation law only off the centre
(a.e. in y), and kill the divergence integral by an excision argument. In this run:

- the excision argument is **PROVED** in full generality (`flux_integral_zero`), including the two
  error estimates and the eps → 0 limit — this is the step the criteria calls the hard one;
- the slice-differentiation lemma in the form the route needs (continuity, not C¹) is **PROVED**
  (`hasDerivAt_sliceIntI_cont`), and the formal time derivative `dEdt` (no medium derivatives) is
  defined and proved continuous;
- the pointwise identity `dEdt (emb t y) = ∂_t eDen (emb t y)` (frozen id C-d-i, the lemma
  `hasDerivAt_eDen_gal`) and the formal ∂_t formula `pdi_eDen_zero` were written but **did not
  compile** in this run (Lean tactic failures in the derivative bookkeeping, not a mathematical
  obstruction). They are the first blocked steps, followed by C-d-ii: assembling the bounds
  (|flux| ≤ C r from C-c iii, |dEdt| ≤ Cg by compactness) and the a.e. divergence identity into the
  energy identity, then the monotonicity argument of `energy_conservedW` on the window.

So item 1 is **OPEN (step: `hasDerivAt_eDen_gal` / `pdi_eDen_zero` first, then the bound assembly)**.
The energy-conservation hypothesis `hcons` of `growth_bound_galaxy` is NOT supplied by this lane, and
A6's word for the galaxy (energy conservation OPEN at the centre) is unchanged.

## 3. Item 2 in words: the obstruction (outcome B), script-exact

`explore_bulk.py` (sympy; capture `explore_bulk.out`) derives, for the medium form C-a exhibits
(G = p Id + q xhat⊗xhat) and the radial multiplier a_k = alpha(r) x_k, b = beta(r), the bulkG of
`morawetz_identity_G` as a quadratic form in the jet invariants

  bulk = C_t psi_t² + C_1 |grad psi|² + C_2 u² + C_0 psi²,   u = xhat·grad psi,

with (r = |x|, primes in r)

  C_t = A[(3 alpha + r alpha′)/2 − beta]
  C_1 = p[beta − (alpha + r alpha′)/2] − (1/2) alpha r p′
  C_2 = q[beta − (alpha + r alpha′)/2] + alpha′ r (p+q) − (1/2) alpha r q′
  C_0 = −(1/2)[d_r((p+q) beta′) + 2 (p+q) beta′/r].

Since 0 ≤ u² ≤ |grad psi|², bulk ≥ 0 for every jet at a point iff C_t ≥ 0, C_0 ≥ 0, C_1 ≥ 0 and
C_1 + C_2 ≥ 0. The formula is checked against a direct finite-difference evaluation of the record's
`bulkG` on an explicit polynomial psi (12 rows, agreement ≤ 1.6e−4 = the finite-difference error;
data and hypothesis sets in `explore_bulk.out`, section 1). Sweeps over a0 ∈ {1,2}, k ∈ {0.5,1,3},
R0 ∈ {0.5,1,2}, R ∈ {0.25,0.5,1,3} (72 parameter sets per family, 161-point log grid in r) refute all
four candidate families on content:

- F1 alpha = beta = 1/(r+R): 72/72 parameter sets have a negative coefficient; worst min
  −7.555e−02 at (a0, k, R0, R) = (1, 3, 2, 0.25), r = 0.325 (this is C_1 + C_2 < 0: the
  radial-derivative term −(1/2) alpha r (p′|∇ψ|² + q′u²) with p′, q′ > 0 for r < R0 dominates);
  in the set (1, 0.5, 0.5, 0.25) the failure is instead C_0 < 0 from r ≈ 1.4 (the ψ² coefficient,
  because the medium decays like 1/r so div(G∇b) turns positive at large r);
- F2 alpha = 1/(r+R), beta = 1/(2(r+R)): 72/72 rows negative, worst −6.505e−01 at (1, 3, 0.5, 0.25),
  r = 0.0579;
- F3 alpha = (r+R)^−2, beta = 2(r+R)^−2: 72/72 negative, worst −1.200e+01 at (1, 0.5, 0.5, 0.25),
  r = 0.001;
- F4 alpha = 1/(r+R), beta = 2/(r+R): 72/72 negative, worst −3.000e+00 at (1, 0.5, 0.5, 0.25),
  r = 0.001.

Structural reason (named, per the criteria): the sign of the radial-derivative term
−(1/2) Σ_k a_k ∂_k G_ij ψ_iψ_j tracks the radial monotonicity of p and q. With p = g/(a0+g) and
q = a0 g/(a0+g)², g′ = k(R0²−r²)/(R0²+r²)²: p′ and q′ are positive for r < R0 and negative for r > R0
(section 3 of the capture: at R0 = 1, k = 1, a0 = 1, p′(0.25) = +0.544, p′(1.5) = −0.055), so for
r < R0 the term is negative for alpha > 0. That is the criteria's expected obstruction. A second,
independent failure appears for the 1/r-decaying galaxy medium: C_0 (the ψ² coefficient) turns
negative at large r because d_r((p+q)beta′) + 2(p+q)beta′/r becomes positive there. Both are reported.

Per the frozen M-c wording this is **outcome B**: the candidate families are refuted at explicit
(sympy-exact) rational data; the search for a family with all four coefficients non-negative is left
OPEN. **The Lean certificate that the frozen M-c asks for is itself OPEN (step):** it needs an exact
evaluation of `bulkG` at an off-centre point, which requires the derivative tensor of `galG` at an
axis point (pdi of the explicit C-a form); that computation is not written in this run. No fabricated
bulk value is reported.

## 4. Checks

Filled by the run (captures: `qw4ec_build.out`, `qw4ec_axioms.out`, `qw4ec_twins.out`,
`qw4ec_anchors.out`; numbers from those files, no others):

- Build: from source into an empty folder outside the repository with the record's lake build folder
  off `LEAN_PATH`; one Lean process at a time, `LEAN_NUM_THREADS=2`, `nice -n 10`. Record modules in
  the closure: 19; lane modules: 3. Build/peak-memory/exit lines: quoted verbatim in section 6.
- Axioms: every theorem under the namespace QW4EC on [propext, Classical.choice, Quot.sound]; zero
  sorryAx; source scan clean (no sorry/admit/axiom/unsafe/native_decide/implemented_by in lane code).
- Twins (each fails on content, error inside the twin file) and controls (each compiles):
  TW1 (C¹ at the centre), TW2 (wrong power in C-a), TW3 (bulk sign flipped: a negative bulk presented
  as positive), TW4 (pointwise conservation at the centre worldline). Captured in `qw4ec_twins.out`.
- Anchors: SHA-256 of all 19 record sources in the closure, before = after.

## 5. Departures and what stays open

Commit provenance: the lane's 23 files were staged by this lane and were carried into HEAD by a
sibling's whole-index commit `189b35c0c3` (message: QW4_CHART_DENSITY result) before this lane could
commit; no content was altered and no sibling file was touched. This lane's result commit sits on top
and is pathspec-only over this folder (DEPARTURES QD6).


- QD1–QD4 in `DEPARTURES.md`: (QD1) item 1 delivered as OPEN because two Lean lemmas did not compile
  in budget, with the excision core proved instead; (QD2) the k = 0 witness not attempted; (QD3) the
  Lean certificate of a negative `bulkG` not written (the obstruction is script-exact only); (QD4) the
  FROZEN_CRITERIA commit appears inside a sibling-messaged commit (3b39241092).
- Open, named: `hasDerivAt_eDen_gal` (the pointwise slice derivative with the medium held fixed) and
  `pdi_eDen_zero` (the formal ∂_t formula); the bound assembly C-d-ii; T5; the k = 0 witness; the
  Lean certificate of outcome B (differentiate the explicit `galG` at an axis point and evaluate
  `bulkG`); a variable-medium multiplier family with all four coefficients non-negative for `galG`;
  the integration step that turns a bulk bound into a local energy decay statement for the galaxy.
- A6's four open items are unchanged by this lane: galaxy energy conservation at the centre is still
  OPEN, galaxy local energy decay is still OPEN, existence of galaxy-medium solutions in Lean and
  finite propagation speed were out of scope and remain OPEN. `growth_bound_galaxy` (D33) still asks
  `hcons`.

## 6. Build capture (verbatim lines from `qw4ec_build.out`, `qw4ec_axioms.out`, `qw4ec_twins.out`)

```
qw4ec_build.out (last lines):
QW4EC_Mor exit 0 2s errors 0 sorry-warnings 0 source qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/QW4EC_Mor.lean
QW4EC_AxAll exit 0; AUDIT QW4EC: theorems 44, non-standard 0
# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: 0
# controls compiling as required: 4/4
# twins failing as required: 4/4
# anchors: 19 record sources, unchanged
# peak resident memory of the largest child process: 3148201984 bytes (3148.202 GB)
QW4EC BUILD OK

qw4ec_axioms.out (summary and one theorem line):
QW4EC.GALift_comm : [propext, Classical.choice, Quot.sound]
AUDIT QW4EC: theorems 44, non-standard 0

qw4ec_twins.out (all rows):
# QW4_ELV1_CENTER. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).
twin QW4EC_TW1 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/twins/QW4EC_TW1.lean:15:14: error: unsolved goals
twin QW4EC_TW2 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/twins/QW4EC_TW2.lean:14:67: error: unsolved goals
twin QW4EC_TW3 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/twins/QW4EC_TW3.lean:20:43: error: unsolved goals
twin QW4EC_TW4 exit 1 -> FAILS AS REQUIRED :: qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER/twins/QW4EC_TW4.lean:19:22: error: unsolved goals
# twins failing as required: 4/4
# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.
control QW4EC_TW1_control exit 0 -> COMPILES AS REQUIRED
control QW4EC_TW2_control exit 0 -> COMPILES AS REQUIRED
control QW4EC_TW3_control exit 0 -> COMPILES AS REQUIRED
control QW4EC_TW4_control exit 0 -> COMPILES AS REQUIRED
# controls compiling as required: 4/4

qw4ec_anchors.out (first lines):
2aeb442d62525900b1e41b8d3a62d8e64ddd5f49fca4f29b34f5688eb85a347d  fable_independent_2026/lean_2026/ELV1/Witness6.lean
3cd7a30c9ea5ee595beb8d8ca4dd1aaa75ff5571039520e984f707cd079d0e1d  fable_independent_2026/lean_2026/ELV1/Grow7.lean

# NOTE (QD5): the capture's peak-memory line prints the Darwin ru_maxrss value in BYTES with a
# mis-scaled "(%.3f GB)" factor (the script divided by 1e6, not 1e9). The measured value is
# 3148201984 bytes = 3.148 GB; the script is corrected for any rerun.
```

## Limits

Classical statements only. `galG` is the record's definition, not re-derived. The exploration script is
a search instrument, not a proof; nothing enters the record on its authority alone. A proof in Lean is
not evidence about nature. kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
