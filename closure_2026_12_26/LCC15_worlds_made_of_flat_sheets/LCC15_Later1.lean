import Mathlib
/-! Numbers that change in time, all zero at one moment, each changing no faster than a fixed number times the largest of them: they stay zero for a while. -/
open Set Filter Topology
namespace LCC15.Later
variable {L : Type*}

/-- by halving: a bound that holds is halved, again and again -/
lemma halve {f f' : L → ℝ → ℝ} {t C B δ : ℝ} (C0 : 0 ≤ C) (f0 : ∀ m, f m t = 0) (d : ∀ m s, |s - t| < δ → HasDerivAt (f m) (f' m s) s) (b : ∀ m s, |s - t| < δ → |f m s| ≤ B)
    (r : ∀ m s y, |s - t| < δ → (∀ n, |f n s| ≤ y) → |f' m s| ≤ C * y) : ∀ m s, |s - t| < δ → C * |s - t| ≤ 1 / 2 → f m s = 0 := by
  have key : ∀ (n : ℕ) m s, |s - t| < δ → C * |s - t| ≤ 1 / 2 → |f m s| ≤ B / 2 ^ n := by
    intro n
    induction n with
    | zero => intro m s h _; simpa using b m s h
    | succ n ih =>
      intro m s h h'
      have B0 : 0 ≤ B := (abs_nonneg _).trans (b m s h)
      have hs : s ∈ Metric.closedBall t |s - t| := by rw [Metric.mem_closedBall, Real.dist_eq]
      have ht : t ∈ Metric.closedBall t |s - t| := Metric.mem_closedBall_self (abs_nonneg _)
      have near : ∀ u ∈ Metric.closedBall t |s - t|, |u - t| ≤ |s - t| := fun u hu => by rwa [Metric.mem_closedBall, Real.dist_eq] at hu
      have k := (convex_closedBall t |s - t|).norm_image_sub_le_of_norm_hasDerivWithin_le (f := f m) (f' := f' m) (C := C * (B / 2 ^ n)) (fun u hu => (d m u ((near u hu).trans_lt h)).hasDerivWithinAt)
        (fun u hu => by
          have a := near u hu
          rw [Real.norm_eq_abs]
          exact r m u _ (a.trans_lt h) fun n' => ih n' u (a.trans_lt h) ((mul_le_mul_of_nonneg_left a C0).trans h')) ht hs
      rw [f0 m, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs] at k
      refine k.trans ?_
      have : 0 ≤ B / 2 ^ n := by positivity
      calc C * (B / 2 ^ n) * |s - t| = C * |s - t| * (B / 2 ^ n) := by ring
        _ ≤ 1 / 2 * (B / 2 ^ n) := mul_le_mul_of_nonneg_right h' this
        _ = B / 2 ^ (n + 1) := by rw [pow_succ]; field_simp
  intro m s h h'
  have lim : Tendsto (fun n : ℕ => B / 2 ^ n) atTop (𝓝 0) := by
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (1 / 2 : ℝ)) (by norm_num) (by norm_num)).const_mul B
    rw [mul_zero] at this
    exact this.congr fun n => by rw [one_div, inv_pow, div_eq_mul_inv]
  exact abs_nonpos_iff.1 (ge_of_tendsto' lim fun n => key n m s h h')

/-- the largest of them -/
noncomputable def top (f : L → ℝ → ℝ) (s : ℝ) : ℝ := ⨆ m, |f m s|
lemma top0 (f : L → ℝ → ℝ) (s : ℝ) : 0 ≤ top f s := Real.iSup_nonneg fun _ => abs_nonneg _

variable [Nonempty L] {f f' : L → ℝ → ℝ} {t : ℝ} {J : Set ℝ} (u : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, ∀ m, |f m s| ≤ ε)
include u
omit [Nonempty L] in
lemma le_top : ∀ᶠ s in 𝓝 t, ∀ m, |f m s| ≤ top f s := (u 1 one_pos).mono fun s h m => le_ciSup (f := fun m => |f m s|) ⟨1, by rintro _ ⟨n, rfl⟩; exact h n⟩ m
lemma top_to : Tendsto (top f) (𝓝 t) (𝓝 0) := by
  refine Metric.tendsto_nhds.2 fun ε hε => (u (ε / 2) (by linarith)).mono fun s h => ?_
  rw [Real.dist_eq, sub_zero, abs_of_nonneg (top0 f s)]
  exact (ciSup_le h).trans_lt (by linarith)

/-- they stay zero for a while -/
theorem settle (oJ : IsOpen J) (ht : t ∈ J) (d : ∀ m, ∀ s ∈ J, HasDerivAt (f m) (f' m s) s) (r : ∃ C, 0 ≤ C ∧ ∀ᶠ s in 𝓝 t, ∀ m, |f' m s| ≤ C * top f s) : ∀ᶠ s in 𝓝 t, ∀ m, f m s = 0 := by
  obtain ⟨C, C0, r⟩ := r
  have f0 : ∀ m, f m t = 0 := fun m => abs_nonpos_iff.1 (le_of_forall_pos_le_add fun ε hε => by rw [zero_add]; exact (u ε hε).self_of_nhds m)
  obtain ⟨δ, δ0, h⟩ := Metric.eventually_nhds_iff.1 ((r.and (u 1 one_pos)).and (oJ.mem_nhds ht))
  have k := halve (f := f) (f' := f') (t := t) (B := 1) (δ := δ) C0 f0 (fun m s hs => d m s (h hs).2) (fun m s hs => (h hs).1.2 m)
    (fun m s y hs hy => ((h hs).1.1 m).trans (mul_le_mul_of_nonneg_left (ciSup_le hy) C0))
  refine Metric.eventually_nhds_iff.2 ⟨min δ (1 / (2 * C + 2)), lt_min δ0 (by positivity), fun s hs m => k m s (hs.trans_le (min_le_left _ _)) ?_⟩
  have a : |s - t| ≤ 1 / (2 * C + 2) := (hs.trans_le (min_le_right _ _)).le
  refine (mul_le_mul_of_nonneg_left a C0).trans ?_
  rw [mul_one_div, div_le_div_iff₀ (by positivity) (by norm_num)]; linarith
end LCC15.Later
