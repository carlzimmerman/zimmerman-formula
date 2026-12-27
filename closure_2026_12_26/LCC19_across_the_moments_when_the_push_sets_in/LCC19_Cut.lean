import LCC19_Statement
import LCC13_Vary
/-! A MOMENT HAS NO WEIGHT: let a sum over space-time of two parts be zero whenever both parts are cut off around the moment t0, the second one with the cut-off's slope. Then the first part alone, not cut off, adds up to zero. The cut-off is even around t0, so that its slope pulls one way before t0 and just as much the other way after it. -/
open MeasureTheory MeasureTheory.Measure Set Filter Topology
open scoped ContDiff
namespace LCC19.Cut
open LCC1 LCC2 LCC3

/-- the cut-off: 0 near 0, 1 far away, even and smooth -/
noncomputable def bmp : ContDiffBump (0 : ℝ) := ⟨1, 2, by norm_num, by norm_num⟩
noncomputable def cof (s : ℝ) : ℝ := 1 - bmp s
lemma cof_cd : ContDiff ℝ ∞ cof := contDiff_const.sub bmp.contDiff
lemma cof_even (s : ℝ) : cof (-s) = cof s := by unfold cof; rw [bmp.neg]
lemma cof_near {s : ℝ} (h : |s| ≤ 1) : cof s = 0 := by
  unfold cof; rw [bmp.one_of_mem_closedBall (by rw [mem_closedBall_zero_iff, Real.norm_eq_abs]; exact h), sub_self]
lemma cof_far {s : ℝ} (h : 2 ≤ |s|) : cof s = 1 := by
  unfold cof; rw [bmp.zero_of_le_dist (by rw [dist_zero_right, Real.norm_eq_abs]; exact h), sub_zero]
lemma cof_le (s : ℝ) : |cof s| ≤ 1 := by
  have a := bmp.nonneg' s; have b := bmp.le_one (x := s)
  unfold cof; rw [abs_le]; constructor <;> linarith
lemma cof_d_cont : Continuous (deriv cof) := cof_cd.continuous_deriv (by simp)
lemma cof_d_odd (s : ℝ) : deriv cof (-s) = -deriv cof s := by
  have a : HasDerivAt cof (deriv cof (-s)) (-s) := (cof_cd.differentiable (by simp) _).hasDerivAt
  have b := a.comp s (hasDerivAt_neg s)
  have c : (cof ∘ Neg.neg) = cof := funext cof_even
  rw [c] at b
  rw [b.deriv]; ring
lemma cof_d_far {s : ℝ} (h : 2 < |s|) : deriv cof s = 0 := by
  have : cof =ᶠ[𝓝 s] fun _ => 1 := by
    filter_upwards [(isOpen_lt continuous_const continuous_abs).mem_nhds h] with z hz using cof_far (le_of_lt hz)
  rw [this.deriv_eq]; simp
lemma cof_d_bdd : ∃ M, 0 ≤ M ∧ ∀ s, |deriv cof s| ≤ M := by
  obtain ⟨M, hM⟩ := (isCompact_Icc (a := (-2 : ℝ)) (b := 2)).exists_bound_of_continuousOn cof_d_cont.continuousOn
  refine ⟨max M 0, le_max_right _ _, fun s => ?_⟩
  by_cases h : |s| ≤ 2
  · exact (hM s (abs_le.1 h)).trans (le_max_left _ _)
  · rw [cof_d_far (not_le.1 h), abs_zero]; exact le_max_right _ _

/-- time turned round at t0 -/
noncomputable def turn (t0 : ℝ) (e : Event) : Event := fun i => (if i = 0 then fun x : ℝ => 2 * t0 - x else fun x => x) (e i)
lemma turn_zero (t0 : ℝ) (e : Event) : turn t0 e 0 = 2 * t0 - e 0 := by simp [turn]
lemma turn_succ (t0 : ℝ) (e : Event) (i : Fin 3) : turn t0 e i.succ = e i.succ := by simp [turn, Fin.succ_ne_zero]
lemma turn_pres (t0 : ℝ) : MeasurePreserving (turn t0) := by
  refine volume_preserving_pi (α' := fun _ : Fin 4 => ℝ) (β' := fun _ : Fin 4 => ℝ) (f := fun i => if i = 0 then fun x : ℝ => 2 * t0 - x else fun x => x) fun i => ?_
  by_cases h : i = 0
  · simp only [h, ite_true]; exact measurePreserving_sub_left volume (2 * t0)
  · simp only [h, ite_false]; exact MeasurePreserving.id _
lemma turn_cont (t0 : ℝ) : Continuous (turn t0) := continuous_pi fun i => by
  unfold turn; by_cases h : i = 0
  · simp only [h, ite_true]; fun_prop
  · simp only [h, ite_false]; fun_prop
lemma turn_turn (t0 : ℝ) (e : Event) : turn t0 (turn t0 e) = e := by
  funext i; refine Fin.cases ?_ (fun j => ?_) i
  · rw [turn_zero, turn_zero]; ring
  · rw [turn_succ, turn_succ]
lemma turn_dist (t0 : ℝ) (e : Event) : dist e (turn t0 e) ≤ 2 * |e 0 - t0| := by
  rw [dist_pi_le_iff (by positivity)]
  intro i; refine Fin.cases ?_ (fun j => ?_) i
  · rw [turn_zero, Real.dist_eq, show e 0 - (2 * t0 - e 0) = 2 * (e 0 - t0) by ring, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
  · rw [turn_succ, dist_self]; positivity

/-- the slice of time around t0, in a box -/
def plate (t0 r R : ℝ) : Set Event := Icc (Fin.cons (t0 - r) fun _ => -R) (Fin.cons (t0 + r) fun _ => R)
lemma plate_vol {t0 r R : ℝ} (hr : 0 ≤ r) (hR : 0 ≤ R) : (volume : Measure Event).real (plate t0 r R) = 2 * r * (2 * R) ^ 3 := by
  have h : (Fin.cons (t0 - r) (fun _ => -R) : Event) ≤ Fin.cons (t0 + r) fun _ => R := fun i => by
    refine Fin.cases ?_ (fun j => ?_) i
    · simp only [Fin.cons_zero]; linarith
    · simp only [Fin.cons_succ]; linarith
  unfold Measure.real plate
  rw [Real.volume_Icc_pi_toReal h, Fin.prod_univ_succ]
  simp only [Fin.cons_zero, Fin.cons_succ, Finset.prod_const, Finset.card_univ, Fintype.card_fin]; ring
lemma plate_fin (t0 r R : ℝ) : (volume : Measure Event) (plate t0 r R) < ⊤ := isCompact_Icc.measure_lt_top
lemma plate_mem {t0 r R : ℝ} {e : Event} (h0 : |e 0 - t0| ≤ r) (h : ∀ i : Fin 3, |e i.succ| ≤ R) : e ∈ plate t0 r R := by
  have a := abs_le.1 h0
  constructor <;> intro i <;> refine Fin.cases ?_ (fun j => ?_) i
  · simp only [Fin.cons_zero]; linarith
  · simp only [Fin.cons_succ]; exact (abs_le.1 (h j)).1
  · simp only [Fin.cons_zero]; linarith
  · simp only [Fin.cons_succ]; exact (abs_le.1 (h j)).2

/-- what the slope of the cut-off gives with a continuous function goes to nothing -/
theorem slope_none (t0 : ℝ) {B : Event → ℝ} (cB : Continuous B) (sB : HasCompactSupport B) :
    Tendsto (fun n : ℕ => ∫ e : Event, ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) * B e) atTop (𝓝 0) := by
  obtain ⟨M, M0, hM⟩ := cof_d_bdd
  obtain ⟨R, hR⟩ := sB.isCompact.isBounded.exists_norm_le
  have R' : ∀ e, B e ≠ 0 → ∀ i : Fin 3, |e i.succ| ≤ max R 0 := fun e he i => ((norm_le_pi_norm e i.succ).trans (hR e (subset_tsupport _ he))).trans (le_max_left _ _)
  have R0 : 0 ≤ max R 0 := le_max_right _ _
  set ρ := max R 0
  have uc := sB.uniformContinuous_of_continuous cB
  rw [Metric.tendsto_atTop]
  intro ε hε
  -- how near the values before and after t0 must be
  let q : ℝ := 4 * (M * (2 * ρ) ^ 3) + 1
  have q0 : 0 < q := by positivity
  obtain ⟨δ, δ0, hδ⟩ := Metric.uniformContinuous_iff.1 uc (ε / q) (by positivity)
  obtain ⟨n0, hn0⟩ := exists_nat_gt (4 / δ)
  refine ⟨n0, fun n hn => ?_⟩
  set m : ℝ := (n : ℝ) + 1
  have m0 : 0 < m := by positivity
  have mδ : 4 / δ < m := hn0.trans (by have : (n0 : ℝ) ≤ n := by exact_mod_cast hn
                                       show (n0 : ℝ) < (n : ℝ) + 1; linarith)
  let c : Event → ℝ := fun e => m * deriv cof (m * (e 0 - t0))
  have cc : Continuous c := continuous_const.mul (cof_d_cont.comp (by fun_prop))
  have codd : ∀ e, c (turn t0 e) = -c e := fun e => by
    show m * deriv cof (m * (turn t0 e 0 - t0)) = -(m * deriv cof (m * (e 0 - t0)))
    rw [turn_zero, show m * (2 * t0 - e 0 - t0) = -(m * (e 0 - t0)) by ring, cof_d_odd]; ring
  have cfar : ∀ e : Event, 2 / m < |e 0 - t0| → c e = 0 := fun e he => by
    show m * deriv cof (m * (e 0 - t0)) = 0
    rw [cof_d_far, mul_zero]
    rw [abs_mul, abs_of_pos m0]; rw [div_lt_iff₀ m0] at he; linarith
  have iB : Integrable fun e => c e * B e := (cc.mul cB).integrable_of_hasCompactSupport sB.mul_left
  have cBt : Continuous fun e => c e * B (turn t0 e) := cc.mul (cB.comp (turn_cont t0))
  have t1 : ∫ e, c e * B e = -∫ e, c e * B (turn t0 e) := by
    have a := (turn_pres t0).integral_comp' (f := (⟨⟨turn t0, turn t0, turn_turn t0, turn_turn t0⟩, (turn_cont t0).measurable, (turn_cont t0).measurable⟩ : Event ≃ᵐ Event)) (fun e => c e * B e)
    rw [← a, ← integral_neg]
    refine integral_congr_ae (ae_of_all _ fun e => ?_)
    show c (turn t0 e) * B (turn t0 e) = -(c e * B (turn t0 e))
    rw [codd]; ring
  have iBt : Integrable fun e => c e * B (turn t0 e) := by
    have a := (turn_pres t0).integrable_comp_of_integrable iB
    refine a.neg.congr (ae_of_all _ fun e => ?_)
    show -(c (turn t0 e) * B (turn t0 e)) = c e * B (turn t0 e); rw [codd]; ring
  have t2 : 2 * ∫ e, c e * B e = ∫ e, c e * (B e - B (turn t0 e)) := by
    simp only [mul_sub]; rw [integral_sub iB iBt]; linarith
  have t3 : ∫ e, c e * (B e - B (turn t0 e)) = ∫ e in plate t0 (2 / m) ρ, c e * (B e - B (turn t0 e)) := by
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => ?_).symm
    by_contra h
    have h1 : c e ≠ 0 := left_ne_zero_of_mul h
    have h2 : B e - B (turn t0 e) ≠ 0 := right_ne_zero_of_mul h
    refine he (plate_mem (not_lt.1 fun z => h1 (cfar e z)) fun i => ?_)
    by_cases z : B e = 0
    · have : B (turn t0 e) ≠ 0 := fun y => h2 (by rw [z, y, sub_zero])
      have := R' _ this i; rwa [turn_succ] at this
    · exact R' e z i
  have t4 : ‖∫ e in plate t0 (2 / m) ρ, c e * (B e - B (turn t0 e))‖ ≤ m * M * (ε / q) * (volume : Measure Event).real (plate t0 (2 / m) ρ) := by
    refine norm_setIntegral_le_of_norm_le_const (plate_fin _ _ _) fun e he => ?_
    have a : |e 0 - t0| ≤ 2 / m := by
      have x := he.1 0; have y := he.2 0
      simp only [Fin.cons_zero] at x y; rw [abs_le]; constructor <;> linarith
    have b : dist e (turn t0 e) < δ := lt_of_le_of_lt (turn_dist t0 e) (by
      have : 2 * (2 / m) < δ := by rw [show 2 * (2 / m) = 4 / m by ring, div_lt_iff₀ m0]; rw [div_lt_iff₀ δ0] at mδ; linarith
      linarith)
    have d := (hδ b).le
    rw [Real.norm_eq_abs, abs_mul]
    refine mul_le_mul ?_ (by rwa [Real.dist_eq] at d) (abs_nonneg _) (by positivity)
    show |m * deriv cof (m * (e 0 - t0))| ≤ m * M
    rw [abs_mul, abs_of_pos m0]; exact mul_le_mul_of_nonneg_left (hM _) m0.le
  rw [plate_vol (by positivity) R0] at t4
  rw [Real.dist_eq, sub_zero]
  have t5 : |2 * ∫ e, c e * B e| ≤ m * M * (ε / q) * (2 * (2 / m) * (2 * ρ) ^ 3) := by rw [t2, t3]; exact t4
  rw [abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)] at t5
  have t6 : m * M * (ε / q) * (2 * (2 / m) * (2 * ρ) ^ 3) = 4 * (M * (2 * ρ) ^ 3) * (ε / q) := by field_simp; ring
  rw [t6] at t5
  have t7 : 4 * (M * (2 * ρ) ^ 3) * (ε / q) ≤ ε := by
    rw [mul_div_assoc', div_le_iff₀ q0]; show _ ≤ ε * (4 * (M * (2 * ρ) ^ 3) + 1); nlinarith
  show |∫ e, c e * B e| < ε
  linarith [abs_nonneg (∫ e, c e * B e)]

/-- the cut-off itself goes to 1 -/
theorem cut_all (t0 : ℝ) {I : Event → ℝ} (cI : Continuous I) (sI : HasCompactSupport I) :
    Tendsto (fun n : ℕ => ∫ e : Event, cof (((n : ℝ) + 1) * (e 0 - t0)) * I e) atTop (𝓝 (∫ e, I e)) := by
  refine tendsto_integral_of_dominated_convergence (fun e => |I e|) (fun n => ?_) (cI.integrable_of_hasCompactSupport sI).abs (fun n => ae_of_all _ fun e => ?_) ?_
  · exact ((cof_cd.continuous.comp (by fun_prop)).mul cI).aestronglyMeasurable
  · rw [Real.norm_eq_abs, abs_mul]; exact mul_le_of_le_one_left (abs_nonneg _) (cof_le _)
  · have : ∀ᵐ e : Event, e 0 ≠ t0 := Measure.ae_eval_ne (μ := fun _ : Fin 4 => (volume : Measure ℝ)) 0 t0
    filter_upwards [this] with e he
    have p : 0 < |e 0 - t0| := abs_pos.2 (sub_ne_zero.2 he)
    obtain ⟨n0, hn0⟩ := exists_nat_gt (2 / |e 0 - t0|)
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [eventually_ge_atTop n0] with n hn
    rw [cof_far, one_mul]
    have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    rw [abs_mul, abs_of_pos q]
    rw [div_lt_iff₀ p] at hn0
    have : (n0 : ℝ) ≤ n := by exact_mod_cast hn
    nlinarith

/-- a moment has no weight -/
theorem no_weight (t0 : ℝ) {I B : Event → ℝ} (cI : Continuous I) (sI : HasCompactSupport I) (cB : Continuous B) (sB : HasCompactSupport B)
    (h : ∀ n : ℕ, ∫ e : Event, (cof (((n : ℝ) + 1) * (e 0 - t0)) * I e + ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) * B e) = 0) : ∫ e, I e = 0 := by
  have a := (cut_all t0 cI sI).add (slope_none t0 cB sB)
  rw [add_zero] at a
  refine tendsto_nhds_unique (a.congr fun n => ?_) tendsto_const_nhds
  rw [← h n]
  refine (integral_add ?_ ?_).symm
  · exact ((cof_cd.continuous.comp (by fun_prop)).mul cI).integrable_of_hasCompactSupport sI.mul_left
  · exact ((continuous_const.mul (cof_d_cont.comp (by fun_prop))).mul cB).integrable_of_hasCompactSupport sB.mul_left
end LCC19.Cut
