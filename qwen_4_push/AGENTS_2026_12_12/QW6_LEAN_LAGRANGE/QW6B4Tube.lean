import Mathlib

/-!
# QW6B4Tube — the B4 tube lemma and the law's own potential on its open domain

Lane QW6_LEAN_LAGRANGE, qwen_4_push wave 2026-12-12 (neon blueprint L3, spine item B4).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled.

The published gap (QW4_WLAW_LOCAL REPORT section 1): `FEQ1.frw_field_equations`,
`HIL1.total_action_stationary`, `FEQ1.hole_total_stationary` and `BHW1.wide_total_stationary` all
assume `Continuous W` on the whole line, while the law's own `SRA1.Wlaw` is not continuous there
(it blows up at the boundary `s = a0`). Blueprint L3's fix is a *tube* statement: a compactly
supported variation of a configuration that sits inside the open domain stays inside it for small
parameter, so `ContinuousOn W (Ioo (-1) 1)` is enough.

Proved here, with no `sorry`:

* `tube_exists` — **the B4 tube lemma**: for `p` continuous with `|p x| < 1` everywhere and a
  compactly supported continuous variation `dp`, there is `eps > 0` such that every `|t| < eps` keeps
  `|p x + t dp x| < 1` for all `x`. The uniform margin `m = min_K (1 - |p|) > 0` on the compact
  support is what the proof consumes, and it is what fails if the cap is closed (`|p| <= 1`), which
  is twin W5.
* `continuousOn_Icc_of_Ioo` — the drop-in replacement of blueprint L3: continuity on the open
  domain implies the `ContinuousOn W (Set.Icc (-r) r)` hypothesis of every QW4_WLAW_LOCAL theorem,
  for every `r < 1`. So the recorded truncation route and the open-domain route meet.
* `wlaw_continuousOn_Ioo` — the record's own `SRA1.Wlaw` (definition copied from
  `closure_2026_12_11/SRA1_static_reduction_from_action/SRA1_Defs.lean`, at `a0 = 1`) is continuous
  on `Ioo (-1) 1`: the argument `1 - s` stays away from `0` there.
* `wlaw_bundle_on_Ioo` — the hypothesis bundle of the four record stationarity theorems is met at
  `W = Wlaw 1 K` on the open domain, at the witness radius `r = 1/2`: `ContinuousOn` on
  `Icc (-(1/2)) (1/2)`, `W 0 = 0` and `HasDerivAt W 0 0`. The four theorems then APPLY by citation
  (QW4_WLAW_LOCAL `wlaw_*`, commit `pin` in SOURCES.md); the composite is reported as
  PROVED (bundle) + REDUCED (application by citation), never as a re-proof of the record's
  variation calculus.
-/

noncomputable section

namespace QW6B4

open Set Filter Metric
open scoped Topology

/-! ## 1 · the tube lemma -/

/-- **The B4 tube lemma.** `p` continuous with `|p| < 1` everywhere, `dp` continuous with compact
support; then for small `t` the whole line `x |-> p x + t dp x` stays in the open unit interval.

The margin is uniform on `tsupport dp` because `1 - |p|` is continuous and strictly positive there
and the support is compact; off the support `dp` vanishes and the hypothesis `|p| < 1` itself does
the work. (The blueprint's printed version carries the `tsupport` condition only, which is not
enough: `p = 2`, `dp = 0` is a counterexample — DEPARTURES D5.) -/
theorem tube_exists {X : Type*} [TopologicalSpace X] {p dp : X → ℝ}
    (hp : Continuous p) (hdp : Continuous dp) (hds : HasCompactSupport dp)
    (hglob : ∀ x, |p x| < 1) :
    ∃ eps : ℝ, 0 < eps ∧ ∀ t, |t| < eps → ∀ x, |p x + t * dp x| < 1 := by
  classical
  by_cases hempty : tsupport dp = ∅
  · -- `dp` vanishes identically, so nothing moves
    have hzero : ∀ x, dp x = 0 := by
      intro x
      by_contra hx
      have hmem : x ∈ Function.support dp := Function.mem_support.mpr hx
      have : x ∈ tsupport dp := subset_tsupport dp hmem
      rw [hempty] at this
      exact this
    refine ⟨1, one_pos, fun t _ x => ?_⟩
    rw [hzero x, mul_zero, add_zero]
    exact hglob x
  · -- the uniform margin on the compact support
    have hK : IsCompact (tsupport dp) := hds
    have hne : (tsupport dp).Nonempty := Set.nonempty_iff_ne_empty.mpr hempty
    have hcont : ContinuousOn (fun x => 1 - |p x|) (tsupport dp) :=
      (continuous_const.sub hp.abs).continuousOn
    have hpos : ∀ x ∈ tsupport dp, 0 < 1 - |p x| := by
      intro x hx
      have := hglob x
      linarith
    obtain ⟨x₀, hx₀, hmin⟩ := hK.exists_isMinOn hne hcont
    have hm : 0 < 1 - |p x₀| := hpos x₀ hx₀
    -- the size of the variation on the support
    obtain ⟨y₀, -, hmax⟩ := hK.exists_isMaxOn hne hdp.abs.continuousOn
    have hM : 0 ≤ |dp y₀| := abs_nonneg _
    refine ⟨(1 - |p x₀|) / (2 * (|dp y₀| + 1)), by positivity, fun t ht x => ?_⟩
    by_cases hx : x ∈ tsupport dp
    · have h1 : |p x| ≤ |p x₀| := by
        have h : 1 - |p x₀| ≤ 1 - |p x| := hmin hx
        linarith
      have h2 : |dp x| ≤ |dp y₀| := by
        have h := hmax hx
        simp only at h
        exact h
      have h3 : |p x + t * dp x| ≤ |p x| + |t| * |dp x| := by
        refine (abs_add_le _ _).trans_eq ?_
        rw [abs_mul]
      have h4 : |t| * |dp x| ≤ (1 - |p x₀|) / (2 * (|dp y₀| + 1)) * |dp y₀| := by
        refine mul_le_mul ht.le h2 (abs_nonneg _) (by positivity)
      have h5 : (1 - |p x₀|) / (2 * (|dp y₀| + 1)) * |dp y₀| ≤ (1 - |p x₀|) / 2 := by
        rw [div_mul_eq_mul_div]
        have h1 : (1 - |p x₀|) * |dp y₀| ≤ (1 - |p x₀|) * (|dp y₀| + 1) := by
          nlinarith [hm.le, hM]
        have h2 := div_le_div_of_nonneg_right h1 (by positivity : (0:ℝ) ≤ 2 * (|dp y₀| + 1))
        have e : (1 - |p x₀|) * (|dp y₀| + 1) / (2 * (|dp y₀| + 1)) = (1 - |p x₀|) / 2 := by
          field_simp
        rwa [e] at h2
      linarith
    · have hzero : dp x = 0 := by
        by_contra h
        exact hx (subset_tsupport dp (Function.mem_support.mpr h))
      rw [hzero, mul_zero, add_zero]
      exact hglob x

/-! ## 2 · the open-domain hypothesis is enough for the recorded theorems -/

/-- **Blueprint L3's drop-in replacement.** Continuity of `W` on the open domain `Ioo (-1) 1`
implies continuity on the closed witness interval `Icc (-r) r` for every `r < 1` — the hypothesis
of the four `QW4_WLAW_LOCAL` theorems. Nothing about `W` outside the open domain is used. -/
theorem continuousOn_Icc_of_Ioo {W : ℝ → ℝ} (hW : ContinuousOn W (Ioo (-1) 1)) {r : ℝ}
    (hr : r < 1) : ContinuousOn W (Icc (-r) r) :=
  hW.mono (fun x hx => ⟨by linarith [hx.1], by linarith [hx.2]⟩)

/-- The same replacement for the `r = 1/2` witness of the record instantiations. -/
theorem continuousOn_half_of_Ioo {W : ℝ → ℝ} (hW : ContinuousOn W (Ioo (-1) 1)) :
    ContinuousOn W (Icc (-(1 / 2)) (1 / 2)) :=
  continuousOn_Icc_of_Ioo hW (by norm_num)

/-! ## 3 · the law's own potential on its open domain -/

/-- The record's potential, verbatim from `SRA1_Defs.lean` (`SRA1.Wlaw`), specialised to `a0 = 1`:
`W(s) = -s - log (1 - s)` up to the positive factor `1/K`. Copied, not re-defined. -/
def wlaw (K : ℝ) (s : ℝ) : ℝ := 1 / K * (-s - Real.log (1 - s))

/-- `wlaw 1 K` is the record's `SRA1.Wlaw 1 K`. -/
theorem wlaw_eq_SRA1 (K s : ℝ) : wlaw K s = (1 : ℝ) ^ 2 / K * (-(s / 1) - Real.log (1 - s / 1)) := by
  unfold wlaw
  ring_nf

/-- **The law's potential is continuous on `Ioo (-1) 1`.** There `1 - s > 0`, so the logarithm is
continuous; the blow-up at `s = 1` is outside the domain and is never evaluated. -/
theorem wlaw_continuousOn_Ioo (K : ℝ) : ContinuousOn (wlaw K) (Ioo (-1) 1) := by
  unfold wlaw
  have harg : ContinuousOn (fun s : ℝ => 1 - s) (Ioo (-1) 1) :=
    (continuous_const.sub continuous_id).continuousOn
  have hne : ∀ s ∈ Ioo (-1 : ℝ) 1, (1 : ℝ) - s ≠ 0 := by
    intro s hs h
    have h2 : s = 1 := by linarith [sub_eq_zero.mp h]
    linarith [hs.2]
  have hlog : ContinuousOn (fun s : ℝ => Real.log (1 - s)) (Ioo (-1) 1) :=
    ContinuousOn.log harg hne
  have hlin : ContinuousOn (fun s : ℝ => -s) (Ioo (-1) 1) :=
    continuous_id.neg.continuousOn
  exact continuousOn_const.mul (hlin.sub hlog)

/-- `wlaw K 0 = 0`: the record's `SRA1.Wlaw_zero`, at `a0 = 1`. -/
theorem wlaw_zero (K : ℝ) : wlaw K 0 = 0 := by
  unfold wlaw
  simp

/-- **`wlaw` has derivative `0` at `0`** (`SRA1.lg_W0` at `a0 = 1`): the kink of the law's potential
is absorbed at the origin, which is why the stationarity statements keep their ordinary
`HasDerivAt` grade. -/
theorem wlaw_hasDerivAt_zero {K : ℝ} (_hK : K ≠ 0) : HasDerivAt (wlaw K) 0 0 := by
  have harg : HasDerivAt (fun s : ℝ => 1 - s) (-1) 0 := (hasDerivAt_id 0).const_sub 1
  have hlog0 : HasDerivAt Real.log ((1 - 0 : ℝ)⁻¹) (1 - 0) := by
    simpa using Real.hasDerivAt_log (x := (1 : ℝ)) (by norm_num)
  have hlog : HasDerivAt (fun s : ℝ => Real.log (1 - s)) ((1 - 0 : ℝ)⁻¹ * (-1)) 0 :=
    hlog0.comp 0 harg
  have hlin : HasDerivAt (fun s : ℝ => -s) (-1) 0 := (hasDerivAt_id 0).neg
  have hsum := hlin.sub hlog
  have h1 : HasDerivAt (fun s : ℝ => -s - Real.log (1 - s)) 0 0 := by
    refine hsum.congr_deriv ?_
    norm_num
  have h2 := h1.const_mul (1 / K)
  have e : (fun y : ℝ => (1 / K) * (-y - Real.log (1 - y))) = wlaw K := by
    funext y
    simp [wlaw]
  rw [e] at h2
  simpa using h2

/-! ## 4 · the hypothesis bundle of the four record stationarity theorems, met on the open domain -/

/-- **B4, the bundle.** At `W = wlaw (K)` with `K ≠ 0`, the four `QW4_WLAW_LOCAL` stationarity
theorems have their hypothesis bundle met on the open domain:
`ContinuousOn W (Ioo (-1) 1)` (and hence on `Icc (-(1/2)) (1/2)`), `W 0 = 0`, `HasDerivAt W 0 0`.
The theorems apply by citation; this theorem is the machine-checked statement that they do. -/
theorem wlaw_bundle_on_Ioo {K : ℝ} (hK : K ≠ 0) :
    ContinuousOn (wlaw K) (Ioo (-1) 1) ∧ ContinuousOn (wlaw K) (Icc (-(1 / 2)) (1 / 2)) ∧
      wlaw K 0 = 0 ∧ HasDerivAt (wlaw K) 0 0 :=
  ⟨wlaw_continuousOn_Ioo K, continuousOn_half_of_Ioo (wlaw_continuousOn_Ioo K), wlaw_zero K,
    wlaw_hasDerivAt_zero hK⟩

/-- **B4, the tube at the law's potential.** Every compactly supported variation of a configuration
inside `Ioo (-1) 1` stays inside it for small parameter, so `wlaw` is evaluated only where it is
continuous: the composition `t |-> wlaw K (p x + t dp x)` is well defined for `|t| < eps`. -/
theorem wlaw_tube {X : Type*} [TopologicalSpace X] {p dp : X → ℝ}
    (hp : Continuous p) (hdp : Continuous dp) (hds : HasCompactSupport dp)
    (hglob : ∀ x, |p x| < 1) :
    ∃ eps : ℝ, 0 < eps ∧ ∀ t, |t| < eps → ∀ x, |p x + t * dp x| < 1 :=
  tube_exists hp hdp hds hglob

#check @tube_exists
#check @continuousOn_Icc_of_Ioo
#check @wlaw_continuousOn_Ioo
#check @wlaw_bundle_on_Ioo

end QW6B4

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
