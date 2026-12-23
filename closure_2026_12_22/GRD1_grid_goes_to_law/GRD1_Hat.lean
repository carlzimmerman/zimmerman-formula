import GRD1_Basic2
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! GRD1, shared facts III: ramps, bumps ("hats") and the smooth function through the lattice values. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

/-- the ramp's profile: 0 up to 1/4, 1 from 3/4 on -/
def sig (t : ℝ) : ℝ := Real.smoothTransition (2 * t - 1 / 2)
theorem sig_zero {t : ℝ} (h : t ≤ 1 / 4) : sig t = 0 := Real.smoothTransition.zero_of_nonpos (by linarith)
theorem sig_one {t : ℝ} (h : 3 / 4 ≤ t) : sig t = 1 := Real.smoothTransition.one_of_one_le (by linarith)
theorem sig_nonneg (t : ℝ) : 0 ≤ sig t := Real.smoothTransition.nonneg _
theorem sig_le_one (t : ℝ) : sig t ≤ 1 := Real.smoothTransition.le_one _
theorem sig_contDiff : ContDiff ℝ 1 sig := by
  have h : ContDiff ℝ 1 Real.smoothTransition := by exact_mod_cast Real.smoothTransition.contDiff (n := 1)
  exact h.comp (by fun_prop : ContDiff ℝ 1 fun t : ℝ => 2 * t - 1 / 2)
theorem sig_continuous : Continuous sig := sig_contDiff.continuous
theorem sig_symm (t : ℝ) : sig t + sig (1 - t) = 1 := by
  unfold sig
  rw [show 2 * (1 - t) - 1 / 2 = 1 - (2 * t - 1 / 2) by ring]
  generalize 2 * t - 1 / 2 = x
  unfold Real.smoothTransition
  rw [sub_sub_cancel]
  have h := Real.smoothTransition.pos_denom x
  have h' : 0 < expNegInvGlue (1 - x) + expNegInvGlue x := by linarith
  rw [div_add_div _ _ h.ne' h'.ne', div_eq_one_iff_eq (mul_pos h h').ne']; ring
theorem integral_sig : ∫ t in (0 : ℝ)..1, sig t = 1 / 2 := by
  have h1 : ∫ t in (0 : ℝ)..1, sig (1 - t) = ∫ t in (0 : ℝ)..1, sig t := by
    have := intervalIntegral.integral_comp_sub_left (a := 0) (b := 1) (fun t => sig t) 1
    simp only [sub_self, sub_zero] at this; exact this
  have h2 : (∫ t in (0 : ℝ)..1, sig t) + ∫ t in (0 : ℝ)..1, sig (1 - t) = 1 := by
    have hc : Continuous fun t : ℝ => sig (1 - t) := sig_continuous.comp (by fun_prop)
    rw [← intervalIntegral.integral_add (sig_continuous.intervalIntegrable _ _) (hc.intervalIntegrable _ _)]
    simp [sig_symm]
  linarith
/-- its derivative -/
def dsig : ℝ → ℝ := deriv sig
theorem dsig_continuous : Continuous dsig := sig_contDiff.continuous_deriv le_rfl
theorem sig_hasDeriv (t : ℝ) : HasDerivAt sig (dsig t) t := (sig_contDiff.differentiable one_ne_zero t).hasDerivAt
theorem dsig_off {t : ℝ} (h : t < 1 / 4 ∨ 3 / 4 < t) : dsig t = 0 := by
  unfold dsig
  rcases h with h | h
  · have e : sig =ᶠ[𝓝 t] fun _ => (0 : ℝ) := by filter_upwards [Iio_mem_nhds h] with s hs using sig_zero (le_of_lt hs)
    rw [e.deriv_eq]; simp
  · have e : sig =ᶠ[𝓝 t] fun _ => (1 : ℝ) := by filter_upwards [Ioi_mem_nhds h] with s hs using sig_one (le_of_lt hs)
    rw [e.deriv_eq]; simp
theorem dsig_bdd : ∃ C : ℝ, 0 ≤ C ∧ ∀ t, |dsig t| ≤ C := by
  obtain ⟨C, hC⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := 1)).exists_bound_of_continuousOn dsig_continuous.continuousOn
  refine ⟨max C 0, le_max_right _ _, fun t => ?_⟩
  by_cases h : t ∈ Icc (0 : ℝ) 1
  · exact (hC t h).trans (le_max_left _ _)
  · rw [dsig_off (by by_contra h'; push Not at h'; exact h ⟨by linarith [h'.1], by linarith [h'.2]⟩), abs_zero]
    exact le_max_right _ _
/-- a universal bound for the slope of the profile -/
def Cs : ℝ := Classical.choose dsig_bdd
theorem Cs_nonneg : 0 ≤ Cs := (Classical.choose_spec dsig_bdd).1
theorem dsig_le (t : ℝ) : |dsig t| ≤ Cs := (Classical.choose_spec dsig_bdd).2 t

namespace Row
variable {L : ℝ} (r : Row L)

/-! ### ramps -/
theorem next_eq (i : ℕ) : r.next i = r.c i + r.gap i := by unfold gap; ring
theorem ramp_eq (i : ℕ) (s : ℝ) : r.ramp i s = sig ((s - r.c i) / r.gap i) := rfl
theorem ramp_zero {i : ℕ} (hi : i < r.N) {s : ℝ} (h : s ≤ r.c i + r.gap i / 4) : r.ramp i s = 0 :=
  sig_zero (by rw [div_le_iff₀ (r.gap_pos hi)]; linarith)
theorem ramp_one {i : ℕ} (hi : i < r.N) {s : ℝ} (h : r.c i + 3 / 4 * r.gap i ≤ s) : r.ramp i s = 1 :=
  sig_one (by rw [le_div_iff₀ (r.gap_pos hi)]; linarith)
theorem ramp_zero' {i : ℕ} (hi : i < r.N) {s : ℝ} (h : s ≤ r.c i) : r.ramp i s = 0 :=
  r.ramp_zero hi (by linarith [r.gap_pos hi])
theorem ramp_one' {i : ℕ} (hi : i < r.N) {s : ℝ} (h : r.next i ≤ s) : r.ramp i s = 1 :=
  r.ramp_one hi (by rw [next_eq] at h; linarith [r.gap_pos hi])
theorem ramp_nonneg (i : ℕ) (s : ℝ) : 0 ≤ r.ramp i s := sig_nonneg _
theorem ramp_le_one (i : ℕ) (s : ℝ) : r.ramp i s ≤ 1 := sig_le_one _
theorem ramp_anti {i : ℕ} (hi : i + 1 < r.N) (s : ℝ) : r.ramp (i + 1) s ≤ r.ramp i s := by
  by_cases h : r.c (i + 1) ≤ s
  · rw [r.ramp_one' (i := i) (by omega) (by rw [r.next_of hi]; exact h)]; exact r.ramp_le_one _ _
  · rw [r.ramp_zero' hi (le_of_lt (not_le.1 h))]; exact r.ramp_nonneg _ _
theorem ramp_contDiff (i : ℕ) : ContDiff ℝ 1 (r.ramp i) := by
  show ContDiff ℝ 1 fun s => sig ((s - r.c i) / r.gap i)
  exact sig_contDiff.comp (by fun_prop : ContDiff ℝ 1 fun s : ℝ => (s - r.c i) / r.gap i)
theorem ramp_continuous (i : ℕ) : Continuous (r.ramp i) := (r.ramp_contDiff i).continuous
/-- gap times the slope of the ramp: lives in the dual cell and has integral gap -/
def bump (i : ℕ) (s : ℝ) : ℝ := dsig ((s - r.c i) / r.gap i)
theorem bump_continuous (i : ℕ) : Continuous (r.bump i) :=
  dsig_continuous.comp (by fun_prop : Continuous fun s : ℝ => (s - r.c i) / r.gap i)
theorem bump_le (i : ℕ) (s : ℝ) : |r.bump i s| ≤ Cs := dsig_le _
theorem ramp_hasDeriv (i : ℕ) (s : ℝ) : HasDerivAt (r.ramp i) (r.bump i s / r.gap i) s := by
  have h := (sig_hasDeriv ((s - r.c i) / r.gap i)).comp s (((hasDerivAt_id' s).sub_const (r.c i)).div_const (r.gap i))
  refine h.congr_deriv ?_
  unfold bump; ring
theorem bump_off {i : ℕ} (hi : i < r.N) {s : ℝ} (h : s ∉ r.dual i) : r.bump i s = 0 := by
  refine dsig_off ?_
  by_cases h1 : s ≤ r.c i
  · left
    have : (s - r.c i) / r.gap i ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) (r.gap_pos hi).le
    linarith
  · right
    have h2 : r.next i ≤ s := by by_contra h3; exact h ⟨not_le.1 h1, not_le.1 h3⟩
    have : 1 ≤ (s - r.c i) / r.gap i := by rw [le_div_iff₀ (r.gap_pos hi)]; rw [r.next_eq] at h2; linarith
    linarith
theorem integral_bump {i : ℕ} (hi : i < r.N) : ∫ s in r.c i..r.next i, r.bump i s = r.gap i := by
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := r.c i) (b := r.next i) (fun s _ => r.ramp_hasDeriv i s)
    (((r.bump_continuous i).div_const _).intervalIntegrable _ _)
  rw [r.ramp_one' hi le_rfl, r.ramp_zero' hi le_rfl, sub_zero, intervalIntegral.integral_div] at h
  exact (div_eq_one_iff_eq (r.gap_pos hi).ne').1 h
theorem integral_ramp {i : ℕ} (hi : i < r.N) : ∫ s in (0 : ℝ)..L, r.ramp i s = L - r.c i - r.gap i / 2 := by
  have hI : ∀ a b, IntervalIntegrable (r.ramp i) volume a b := fun a b => (r.ramp_continuous i).intervalIntegrable a b
  rw [← intervalIntegral.integral_add_adjacent_intervals (hI 0 (r.c i)) (hI _ L),
    ← intervalIntegral.integral_add_adjacent_intervals (hI (r.c i) (r.next i)) (hI _ L)]
  have h1 : ∫ s in (0 : ℝ)..r.c i, r.ramp i s = 0 := by
    rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun s hs => ?_, intervalIntegral.integral_zero]
    rw [uIcc_of_le (r.c_pos hi).le] at hs
    exact r.ramp_zero' hi hs.2
  have h2 : ∫ s in r.next i..L, r.ramp i s = L - r.next i := by
    rw [intervalIntegral.integral_congr (g := fun _ => (1 : ℝ)) fun s hs => ?_, intervalIntegral.integral_const, smul_eq_mul, mul_one]
    rw [uIcc_of_le (r.next_le_L hi)] at hs
    exact r.ramp_one' hi hs.1
  have h3 : ∫ s in r.c i..r.next i, r.ramp i s = r.gap i / 2 := by
    have hg := (r.gap_pos hi).ne'
    have e : ∀ s, r.ramp i s = sig (s / r.gap i - r.c i / r.gap i) := fun s => by rw [ramp_eq, sub_div]
    simp_rw [e]
    rw [intervalIntegral.integral_comp_div_sub (fun t => sig t) hg, sub_self, ← sub_div, r.next_eq, add_sub_cancel_left, div_self hg, integral_sig,
      smul_eq_mul]
    ring
  rw [h1, h2, h3, r.next_eq]; ring

/-! ### hats -/
theorem hat_zero_eq (s : ℝ) : r.hat 0 s = 1 - r.ramp 0 s := by simp [hat]
theorem hat_succ (i : ℕ) (s : ℝ) : r.hat (i + 1) s = r.ramp i s - r.ramp (i + 1) s := by simp [hat]
theorem hat_nonneg {i : ℕ} (hi : i < r.N) (s : ℝ) : 0 ≤ r.hat i s := by
  cases i with
  | zero => rw [hat_zero_eq]; linarith [r.ramp_le_one 0 s]
  | succ i => rw [hat_succ]; linarith [r.ramp_anti hi s]
theorem hat_le_one (i : ℕ) (s : ℝ) : r.hat i s ≤ 1 := by
  cases i with
  | zero => rw [hat_zero_eq]; linarith [r.ramp_nonneg 0 s]
  | succ i => rw [hat_succ]; linarith [r.ramp_le_one i s, r.ramp_nonneg (i + 1) s]
theorem hat_low {i : ℕ} (hi : i < r.N) (h0 : i ≠ 0) {s : ℝ} (h : s ≤ r.c (i - 1)) : r.hat i s = 0 := by
  obtain ⟨i, rfl⟩ := Nat.exists_eq_succ_of_ne_zero h0
  simp only [Nat.succ_eq_add_one, Nat.add_sub_cancel] at h ⊢
  rw [hat_succ, r.ramp_zero' (by omega) h, r.ramp_zero' hi (h.trans (r.c_lt_c (by omega) hi).le), sub_zero]
theorem hat_high {i : ℕ} (hi : i < r.N) {s : ℝ} (h : r.next i ≤ s) : r.hat i s = 0 := by
  cases i with
  | zero => rw [hat_zero_eq, r.ramp_one' hi h, sub_self]
  | succ i => rw [hat_succ, r.ramp_one' hi h, r.ramp_one' (i := i) (by omega) (by rw [r.next_of hi]; exact (r.c_lt_next hi).le.trans h), sub_self]
theorem hat_contDiff (i : ℕ) : ContDiff ℝ 1 (r.hat i) := by
  cases i with
  | zero => rw [show r.hat 0 = fun s => 1 - r.ramp 0 s from funext r.hat_zero_eq]; exact contDiff_const.sub (r.ramp_contDiff 0)
  | succ i => rw [show r.hat (i + 1) = fun s => r.ramp i s - r.ramp (i + 1) s from funext (r.hat_succ i)]; exact (r.ramp_contDiff i).sub (r.ramp_contDiff _)
theorem hat_continuous (i : ℕ) : Continuous (r.hat i) := (r.hat_contDiff i).continuous
theorem hat_sum_range (n : ℕ) (s : ℝ) : ∑ i ∈ Finset.range (n + 1), r.hat i s = 1 - r.ramp n s := by
  induction n with
  | zero => rw [Finset.sum_range_one, hat_zero_eq]
  | succ n ih => rw [Finset.sum_range_succ, ih, hat_succ]; ring
/-- the hats add up to 1, less behind the last centre -/
theorem hat_sum (s : ℝ) : ∑ i ∈ Finset.range r.N, r.hat i s = 1 - r.ramp (r.N - 1) s := by
  have h := r.hat_sum_range (r.N - 1) s
  rwa [Nat.sub_add_cancel r.N_pos] at h
theorem hat_sum_le (s : ℝ) : ∑ i ∈ Finset.range r.N, r.hat i s ≤ 1 := by rw [hat_sum]; linarith [r.ramp_nonneg (r.N - 1) s]
/-- near the outer wall all hats vanish -/
theorem hat_wall {i : ℕ} (hi : i < r.N) {s : ℝ} (h : L - r.gap (r.N - 1) / 4 ≤ s) : r.hat i s = 0 := by
  have hN := r.two
  have hl : r.N - 1 < r.N := by omega
  have e : r.next (r.N - 1) = L := r.next_last (by omega)
  have e' := r.next_eq (r.N - 1)
  have hg := r.gap_pos hl
  have h1 : r.ramp (r.N - 1) s = 1 := r.ramp_one hl (by linarith)
  rcases Nat.lt_or_ge i (r.N - 1) with h2 | h2
  · exact r.hat_high hi ((r.next_le_c h2 hl).trans (by linarith))
  · obtain ⟨k, hk⟩ : ∃ k, r.N - 1 = k + 1 := ⟨r.N - 2, by omega⟩
    obtain rfl : i = k + 1 := by omega
    rw [hk] at h1 e' hg h e hl
    rw [hat_succ, h1, r.ramp_one' (i := k) (by omega) (by rw [r.next_of hl]; linarith), sub_self]
theorem integral_hat_succ {i : ℕ} (hi : i + 1 < r.N) : ∫ s in (0 : ℝ)..L, r.hat (i + 1) s = (r.gap i + r.gap (i + 1)) / 2 := by
  simp_rw [hat_succ]
  rw [intervalIntegral.integral_sub ((r.ramp_continuous _).intervalIntegrable _ _) ((r.ramp_continuous _).intervalIntegrable _ _),
    r.integral_ramp (i := i) (by omega), r.integral_ramp hi]
  have h := r.next_eq i
  rw [r.next_of hi] at h; linarith

/-! ### summation by parts -/
theorem gap_slope {i : ℕ} (hi : i < r.N) (u : ℕ → ℝ) (b : ℝ) : r.gap i * r.slope u b i = (if i + 1 < r.N then u (i + 1) else b) - u i := by
  unfold slope; exact mul_div_cancel₀ _ (r.gap_pos hi).ne'
theorem abel_aux (u : ℕ → ℝ) (n : ℕ) (s : ℝ) :
    ∑ i ∈ Finset.range (n + 1), u i * r.hat i s = u 0 + ∑ i ∈ Finset.range n, (u (i + 1) - u i) * r.ramp i s - u n * r.ramp n s := by
  induction n with
  | zero => rw [Finset.sum_range_one, hat_zero_eq, Finset.sum_range_zero]; ring
  | succ n ih => rw [Finset.sum_range_succ, ih, hat_succ, Finset.sum_range_succ (fun i => (u (i + 1) - u i) * r.ramp i s)]; ring
theorem abel (u : ℕ → ℝ) (s : ℝ) :
    ∑ i ∈ Finset.range r.N, u i * r.hat i s = u 0 + ∑ i ∈ Finset.range r.N, r.gap i * r.slope u 0 i * r.ramp i s := by
  obtain ⟨n, hn⟩ : ∃ n, r.N = n + 1 := ⟨r.N - 1, by have := r.N_pos; omega⟩
  rw [hn, abel_aux, Finset.sum_range_succ (fun i => r.gap i * r.slope u 0 i * r.ramp i s), r.gap_slope (by omega), ite_eq_right (by omega)]
  rw [Finset.sum_congr rfl fun i hi => show r.gap i * r.slope u 0 i * r.ramp i s = (u (i + 1) - u i) * r.ramp i s by
    have := Finset.mem_range.1 hi
    rw [r.gap_slope (by omega), ite_eq_left (by omega)]]
  ring
/-- the slope of the smooth function through u: the lattice slopes times the bumps -/
theorem hasDeriv_sum (u : ℕ → ℝ) (s : ℝ) :
    HasDerivAt (fun s => ∑ i ∈ Finset.range r.N, u i * r.hat i s) (∑ i ∈ Finset.range r.N, r.slope u 0 i * r.bump i s) s := by
  simp_rw [abel]
  refine (HasDerivAt.fun_sum fun i _ => (r.ramp_hasDeriv i s).const_mul (r.gap i * r.slope u 0 i)).const_add (u 0) |>.congr_deriv ?_
  refine Finset.sum_congr rfl fun i hi => ?_
  have := (r.gap_pos (Finset.mem_range.1 hi)).ne'
  field_simp
end Row

/-! ## The smooth function through a lattice state -/
namespace Grid
variable {X Z : ℝ} (g : Grid X Z)
theorem smooth_contDiff (v : ℕ → ℕ → ℝ) : ContDiff ℝ 1 (g.smooth v) := by
  unfold smooth
  exact ContDiff.sum fun i _ => ContDiff.sum fun j _ =>
    contDiff_const.mul (((g.R.hat_contDiff i).comp contDiff_fst).mul ((g.z.hat_contDiff j).comp contDiff_snd))
theorem smooth_test (v : ℕ → ℕ → ℝ) : Test X Z (g.smooth v) := by
  have h1 := g.R.gap_pos (i := g.R.N - 1) (by have := g.R.N_pos; omega)
  have h2 := g.z.gap_pos (i := g.z.N - 1) (by have := g.z.N_pos; omega)
  refine ⟨g.smooth_contDiff v, min (g.R.gap (g.R.N - 1) / 4) (g.z.gap (g.z.N - 1) / 4), by positivity, fun p hp => ?_⟩
  unfold smooth
  refine Finset.sum_eq_zero fun i hi => Finset.sum_eq_zero fun j hj => ?_
  rcases hp with hp | hp
  · rw [g.R.hat_wall (Finset.mem_range.1 hi) (by linarith [min_le_left (g.R.gap (g.R.N - 1) / 4) (g.z.gap (g.z.N - 1) / 4)]), zero_mul, mul_zero]
  · rw [g.z.hat_wall (Finset.mem_range.1 hj) (by linarith [min_le_right (g.R.gap (g.R.N - 1) / 4) (g.z.gap (g.z.N - 1) / 4)]), mul_zero, mul_zero]
theorem grad_smooth_zero (v : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : grad (g.smooth v) p 0
    = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.slope (fun k => v k j) 0 i * (g.R.bump i p.1 * g.z.hat j p.2) := by
  have h1 : HasDerivAt (fun s => g.smooth v (s, p.2)) (fderiv ℝ (g.smooth v) p (1, 0)) p.1 := by
    have hd := (((g.smooth_contDiff v).differentiable one_ne_zero) (p.1, p.2)).hasFDerivAt
    exact hd.comp_hasDerivAt p.1 ((hasDerivAt_id' p.1).prodMk (hasDerivAt_const p.1 p.2))
  have h2 : HasDerivAt (fun s => g.smooth v (s, p.2))
      (∑ j ∈ Finset.range g.z.N, (∑ i ∈ Finset.range g.R.N, g.R.slope (fun k => v k j) 0 i * g.R.bump i p.1) * g.z.hat j p.2) p.1 := by
    have e : (fun s => g.smooth v (s, p.2)) = fun s => ∑ j ∈ Finset.range g.z.N, (∑ i ∈ Finset.range g.R.N, v i j * g.R.hat i s) * g.z.hat j p.2 := by
      funext s; unfold smooth
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun j _ => by rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [e]
    exact HasDerivAt.fun_sum fun j _ => (g.R.hasDeriv_sum (fun k => v k j) p.1).mul_const _
  show fderiv ℝ (g.smooth v) p (1, 0) = _
  rw [h1.unique h2, Finset.sum_comm]
  exact Finset.sum_congr rfl fun j _ => by rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by ring
theorem grad_smooth_one (v : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : grad (g.smooth v) p 1
    = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.z.slope (v i) 0 j * (g.R.hat i p.1 * g.z.bump j p.2) := by
  have h1 : HasDerivAt (fun s => g.smooth v (p.1, s)) (fderiv ℝ (g.smooth v) p (0, 1)) p.2 := by
    have hd := (((g.smooth_contDiff v).differentiable one_ne_zero) (p.1, p.2)).hasFDerivAt
    exact hd.comp_hasDerivAt p.2 ((hasDerivAt_const p.2 p.1).prodMk (hasDerivAt_id' p.2))
  have h2 : HasDerivAt (fun s => g.smooth v (p.1, s))
      (∑ i ∈ Finset.range g.R.N, g.R.hat i p.1 * ∑ j ∈ Finset.range g.z.N, g.z.slope (v i) 0 j * g.z.bump j p.2) p.2 := by
    have e : (fun s => g.smooth v (p.1, s)) = fun s => ∑ i ∈ Finset.range g.R.N, g.R.hat i p.1 * ∑ j ∈ Finset.range g.z.N, v i j * g.z.hat j s := by
      funext s; unfold smooth
      exact Finset.sum_congr rfl fun i _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
    rw [e]
    exact HasDerivAt.fun_sum fun i _ => (g.z.hasDeriv_sum (v i) p.2).const_mul _
  show fderiv ℝ (g.smooth v) p (0, 1) = _
  rw [h1.unique h2]
  exact Finset.sum_congr rfl fun i _ => by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => by ring
end Grid
end GRD1
