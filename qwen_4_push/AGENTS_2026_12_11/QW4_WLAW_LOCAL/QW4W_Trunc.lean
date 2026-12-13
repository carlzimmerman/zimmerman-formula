import SRA1_Legendre

/-!
# QW4W_Trunc: truncating a locally continuous potential, and the law's own W on its domain

Lane QW4W_WLAW_LOCAL (Claude B4). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The record's four stationarity theorems (`FEQ1.frw_field_equations`, `HIL1.total_action_stationary`,
`FEQ1.hole_total_stationary`, `BHW1.wide_total_stationary`) assume `Continuous W` on the whole real line. This lane
replaces that hypothesis by `ContinuousOn W (Set.Icc (-r) r)` and proves the same conclusions. The mechanism frozen in
`FROZEN_CRITERIA.md` is truncation:

* `clamp` clamps a real number into `Set.Icc (-r) r`;
* `Wbar W r = W ∘ clamp r` is globally continuous whenever `W` is continuous on `Set.Icc (-r) r`, it agrees with `W`
  at `0`, and it has derivative `0` at `0` whenever `W` does;
* on the interval the configuration actually visits, `Wbar` and `W` coincide, so the action-difference functionals
  agree as germs at `eps = 0` (module `QW4W_Confine`).

The law's own potential `SRA1.Wlaw a0 K s = (a0^2/K) (-(s/a0) - log (1 - s/a0))` is our witness target: `Wlaw_zero`,
`lg_W0` (both from lane SRA1, cited) and `wlaw_continuousOn` (below, on `Set.Icc (-r) r` for `r <= a0/2`) meet the
localized bundle. The boundary `s < a0` is respected by construction: every instantiation uses `r = a0/2 < a0`.
-/

noncomputable section
namespace QW4W

/-! ## 1. The clamp and the truncated potential -/

/-- clamp a real number into `Set.Icc (-r) r`. -/
def clamp (r s : ℝ) : ℝ := min (max s (-r)) r

lemma clamp_continuous (r : ℝ) : Continuous (clamp r) := by
  unfold clamp
  fun_prop

lemma clamp_mem {r : ℝ} (hr : 0 < r) (s : ℝ) : clamp r s ∈ Set.Icc (-r) r := by
  unfold clamp
  exact ⟨le_min (le_max_right _ _) (by linarith), min_le_right _ _⟩

/-- on the interval the clamp is the identity. -/
lemma clamp_eq_self {r s : ℝ} (hs : s ∈ Set.Icc (-r) r) : clamp r s = s := by
  obtain ⟨h1, h2⟩ := hs
  unfold clamp
  rw [max_eq_left h1, min_eq_left h2]

/-- the truncated potential `Wbar s = W (clamp r s)`. -/
def Wbar (W : ℝ → ℝ) (r : ℝ) : ℝ → ℝ := fun s => W (clamp r s)

/-- `Wbar` is globally continuous when `W` is continuous on `Set.Icc (-r) r`. -/
lemma Wbar_continuous {W : ℝ → ℝ} {r : ℝ} (hr : 0 < r)
    (hWc : ContinuousOn W (Set.Icc (-r) r)) : Continuous (Wbar W r) := by
  unfold Wbar
  exact hWc.comp_continuous (clamp_continuous r) (clamp_mem hr)

/-- `Wbar` takes the same value as `W` at `0`. -/
lemma Wbar_zero {W : ℝ → ℝ} {r : ℝ} (hr : 0 ≤ r) : Wbar W r 0 = W 0 := by
  have h1 : (-r : ℝ) ≤ 0 := by linarith
  have h2 : (0 : ℝ) ≤ r := hr
  unfold Wbar clamp
  rw [max_eq_left h1, min_eq_left h2]

/-- `Wbar` has derivative `0` at `0` when `W` does (it is `W` near `0`). -/
lemma Wbar_hasDerivAt {W : ℝ → ℝ} {r : ℝ} (hr : 0 < r) (hW : HasDerivAt W 0 0) :
    HasDerivAt (Wbar W r) 0 0 := by
  have hmem : Set.Ioo (-r) r ∈ nhds (0 : ℝ) := isOpen_Ioo.mem_nhds ⟨by linarith, hr⟩
  have hEq : Wbar W r =ᶠ[nhds 0] W := by
    filter_upwards [hmem] with s hs
    exact congrArg W (clamp_eq_self (Set.mem_Icc.mpr ⟨le_of_lt hs.1, le_of_lt hs.2⟩))
  exact hW.congr_of_eventuallyEq hEq

/-- the truncated potential agrees with `W` at every point of the interval. -/
lemma Wbar_eq_of_mem {W : ℝ → ℝ} {r s : ℝ} (hs : s ∈ Set.Icc (-r) r) : Wbar W r s = W s :=
  congrArg W (clamp_eq_self hs)

/-! ## 2. The law's own potential meets the localized bundle -/

/-- `Wlaw` vanishes at `0` (lane SRA1's `Wlaw_zero`, cited). -/
lemma wlaw_zero (a0 K : ℝ) : SRA1.Wlaw a0 K 0 = 0 := SRA1.Wlaw_zero a0 K

/-- `Wlaw` has derivative `0` at `0` (lane SRA1's `lg_W0`, cited): `W'(0) = 0` is what absorbs the `|P|` kink. -/
lemma wlaw_hasDerivAt {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) :
    HasDerivAt (SRA1.Wlaw a0 K) 0 0 := SRA1.lg_W0 ha hK

/-- `Wlaw` is continuous on `Set.Icc (-r) r` for every `0 < r <= a0/2`; the log's argument `1 - s/a0` stays in
`[1/2, 3/2]`, so it never meets the boundary `s = a0` where `Wlaw` is not defined (`SRA1_Defs.lean:77-78`). -/
lemma wlaw_continuousOn {a0 K r : ℝ} (ha : 0 < a0) (hr : 0 < r) (hr2 : r ≤ a0 / 2) :
    ContinuousOn (SRA1.Wlaw a0 K) (Set.Icc (-r) r) := by
  have hg : ContinuousOn (fun s : ℝ => 1 - s / a0) (Set.Icc (-r) r) := by
    have : Continuous fun s : ℝ => 1 - s / a0 := by fun_prop
    exact this.continuousOn
  have hmem : ∀ s ∈ Set.Icc (-r) r, (1 - s / a0 : ℝ) ∈ {x : ℝ | x ≠ 0} := by
    intro s hs
    have hs2 : s ≤ r := hs.2
    have hsr : s / a0 ≤ 1 / 2 := by
      rw [div_le_iff₀ ha]
      linarith
    have hlt : s / a0 < 1 := by linarith
    show (1 : ℝ) - s / a0 ≠ 0
    intro h
    have : s / a0 = 1 := by linarith
    linarith
  have hlog : ContinuousOn (fun s : ℝ => Real.log (1 - s / a0)) (Set.Icc (-r) r) := by
    simpa only [Function.comp_def] using Real.continuousOn_log.comp hg hmem
  have hlin : ContinuousOn (fun s : ℝ => -(s / a0)) (Set.Icc (-r) r) := by
    have hc : Continuous fun s : ℝ => -(s / a0) := (continuous_id.div_const a0).neg
    exact hc.continuousOn
  have hfun : SRA1.Wlaw a0 K =
      fun s => a0 ^ 2 / K * (-(s / a0) - Real.log (1 - s / a0)) := rfl
  rw [hfun]
  exact (hlin.sub hlog).const_mul (a0 ^ 2 / K)

/-- the truncation radius used at the law's potential is strictly inside the boundary `s < a0`. -/
lemma wlaw_radius_lt {a0 : ℝ} (ha : 0 < a0) : a0 / 2 < a0 := by linarith

/-- the whole localized bundle at `Wlaw`, at the witness radius `r = a0/2`. -/
lemma wlaw_meets_bundle {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) :
    ContinuousOn (SRA1.Wlaw a0 K) (Set.Icc (-(a0 / 2)) (a0 / 2)) ∧
      Wbar (SRA1.Wlaw a0 K) (a0 / 2) 0 = 0 ∧
      HasDerivAt (Wbar (SRA1.Wlaw a0 K) (a0 / 2)) 0 0 := by
  refine ⟨wlaw_continuousOn ha (by linarith) le_rfl, ?_, ?_⟩
  · rw [Wbar_zero (by linarith)]; exact SRA1.Wlaw_zero a0 K
  · exact Wbar_hasDerivAt (by linarith) (SRA1.lg_W0 ha hK)

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
