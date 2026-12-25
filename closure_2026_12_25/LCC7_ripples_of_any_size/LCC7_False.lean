import LCC7_Alter
import LCC7_Law
/-! The altered statements proved false. F1: with lam = 0 a ripple can stand in the push for ever while theta grows without end. F2: rest lasts. F3 to F5: exact ripples of two cells. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff NNReal
namespace LCC7
open LCC1

/-! ### two cells -/

/-- a rule of push for which two cells can be solved by hand -/
noncomputable def easy (x : ℝ) : ℝ := (x - 2) + √(1 + (x - 2) ^ 2)

lemma root_gt (a : ℝ) : |a| < √(1 + a ^ 2) := Real.lt_sqrt_of_sq_lt (by rw [sq_abs]; linarith)

lemma easy_pos (x : ℝ) : 0 < easy x := by have := (abs_lt.1 (root_gt (x - 2))).1; unfold easy; linarith

lemma easy_deriv (x : ℝ) : HasDerivAt easy (1 + (x - 2) / √(1 + (x - 2) ^ 2)) x := by
  have r : (1 : ℝ) + (x - 2) ^ 2 ≠ 0 := by positivity
  have h := ((hasDerivAt_id x).sub_const 2)
  have := h.add (((h.fun_pow 2).const_add 1).sqrt r)
  refine this.congr_deriv ?_
  simp only [id, Nat.cast_ofNat, show 2 - 1 = 1 from rfl, pow_one]; field_simp

lemma easy_rule : Rule easy where
  pos x _ := easy_pos x
  up := by
    refine (strictMono_of_deriv_pos fun x => ?_).strictMonoOn _
    rw [(easy_deriv x).deriv]
    have s := root_gt (x - 2)
    have p : 0 < √(1 + (x - 2) ^ 2) := (abs_nonneg _).trans_lt s
    have : -1 < (x - 2) / √(1 + (x - 2) ^ 2) := by rw [lt_div_iff₀ p]; linarith [(abs_lt.1 s).1]
    linarith
  lip := by
    intro x _
    have r : (1 : ℝ) + (x - 2) ^ 2 ≠ 0 := by positivity
    have c : ContDiffAt ℝ 1 easy x := by
      unfold easy
      exact (contDiffAt_id.sub contDiffAt_const).add (ContDiffAt.sqrt (contDiffAt_const.add ((contDiffAt_id.sub contDiffAt_const).pow 2)) r)
    obtain ⟨K, s, hs, l⟩ := c.exists_lipschitzOnWith
    exact ⟨K, s, nhdsWithin_le_nhds hs, l⟩

/-- + in cell 0, - in cell 1 -/
def sgn (i : Fin 2) : ℝ := if i = 0 then 1 else -1

lemma two_cells {K : ℝ} {I : Set ℝ} {u v : ℝ → ℝ} (hu : ∀ t ∈ I, HasDerivAt u (K * v t) t) (hv : ∀ t ∈ I, HasDerivAt v (u t) t) (b : ∀ t ∈ I, |u t| ≤ 1) :
    Cells easy K (1 / 4) 1 I (fun t i => 2 + sgn i * u t) fun t i => sgn i * v t := by
  have inv : ∀ a : ℝ, 1 / 4 / easy (2 + a) = (√(1 + a ^ 2) - a) / 4 := fun a => by
    have e : easy (2 + a) = a + √(1 + a ^ 2) := by unfold easy; rw [add_sub_cancel_left]
    have p := easy_pos (2 + a)
    rw [e] at p ⊢
    rw [div_eq_iff p.ne']
    have := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + a ^ 2 by positivity)
    nlinarith
  have q : ∀ i : Fin 2, i + 1 = 1 - i ∧ i - 1 = 1 - i := by decide
  have s : ∀ i : Fin 2, sgn (1 - i) = -sgn i := fun i => by fin_cases i <;> simp [sgn]
  have s2 : ∀ i : Fin 2, sgn i ^ 2 = 1 := fun i => by fin_cases i <;> simp [sgn]
  constructor
  · intro t ht i
    have := abs_le.1 (b t ht)
    fin_cases i <;> simp [sgn] <;> linarith
  · intro t ht i
    refine (((hu t ht).const_mul (sgn i)).const_add 2).congr_deriv ?_
    simp only [(q i).1, (q i).2, s, inv]
    have := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + u t ^ 2 by positivity)
    have e1 : (sgn i * u t) ^ 2 = u t ^ 2 := by rw [mul_pow, s2, one_mul]
    have e2 : (-sgn i * u t) ^ 2 = u t ^ 2 := by rw [mul_pow, neg_sq, s2, one_mul]
    rw [e1, e2]
    linear_combination -(K * sgn i * v t) * this + (K * sgn i * v t * u t ^ 2) * (s2 i)
  · intro t ht i
    refine ((hv t ht).const_mul (sgn i)).congr_deriv ?_
    simp only [(q i).1, (q i).2, s, inv]
    have e1 : (sgn i * u t) ^ 2 = u t ^ 2 := by rw [mul_pow, s2, one_mul]
    have e2 : (-sgn i * u t) ^ 2 = u t ^ 2 := by rw [mul_pow, neg_sq, s2, one_mul]
    rw [e1, e2]; ring

/-- lam of the other sign: the two cells ring -/
theorem not_f3 : ¬ F3 := fun f => by
  have c := two_cells (K := -1) (I := Icc 0 (2 * Real.pi)) (u := Real.cos) (v := Real.sin) (fun t _ => (Real.hasDerivAt_cos t).congr_deriv (by ring)) (fun t _ => Real.hasDerivAt_sin t) fun t _ => Real.abs_cos_le_one t
  have := (f 2 easy (-1) (1 / 4) 1 easy_rule (by norm_num) (by norm_num) one_pos _ _ _ _ c Real.two_pi_pos (by funext i; simp) (by funext i; simp) 0 ⟨le_rfl, Real.two_pi_pos.le⟩ 1).1
  simp [sgn] at this; linarith

/-- the slopes come back, theta does not -/
theorem not_f4 : ¬ F4 := fun f => by
  have p := Real.cosh_pos 1
  have c := two_cells (K := 1) (I := Icc (-1) 1) (u := fun t => Real.cosh t / Real.cosh 1) (v := fun t => Real.sinh t / Real.cosh 1)
    (fun t _ => ((Real.hasDerivAt_cosh t).div_const _).congr_deriv (by ring)) (fun t _ => (Real.hasDerivAt_sinh t).div_const _) fun t ht => by
      rw [abs_of_pos (div_pos (Real.cosh_pos t) p), div_le_one p, Real.cosh_le_cosh, abs_one]; exact abs_le.2 ht
  have := (f 2 easy 1 (1 / 4) 1 easy_rule one_pos (by norm_num) one_pos _ _ _ _ c (by norm_num) (by funext i; simp) (-1) ⟨le_rfl, by norm_num⟩ 1).1
  have q := p.ne'
  simp [sgn, q] at this; linarith

/-- a ripple of two cells that dies out and never ends -/
theorem not_f5 : ¬ F5 := fun f => by
  have e : ∀ t : ℝ, HasDerivAt (fun t => Real.exp (-t)) (-Real.exp (-t)) t := fun t => ((hasDerivAt_neg t).exp).congr_deriv (by ring)
  have c := two_cells (K := 1) (I := Ici 0) (u := fun t => Real.exp (-t)) (v := fun t => -Real.exp (-t)) (fun t _ => (e t).congr_deriv (by ring)) (fun t _ => (e t).neg.congr_deriv (by ring)) fun t ht => by
    have ht : 0 ≤ t := ht
    rw [abs_of_pos (Real.exp_pos _)]; exact Real.exp_le_one_iff.2 (by linarith)
  have := (f 2 easy 1 (1 / 4) 1 easy_rule one_pos (by norm_num) one_pos _ _ c 1).1
  simp [sgn] at this; linarith

/-! ### the push alone -/

section
variable (c : Par)

lemma big : ∃ R, 0 < R ∧ ∀ r, R ≤ r → 0 < c.slope r := by
  have K := c.K_pos
  have m : 0 < c.a0 * max c.D0 1 / c.eps := div_pos (mul_pos c.ha (lt_max_of_lt_right one_pos)) c.he
  refine ⟨(c.a0 * max c.D0 1 / c.eps + 1) / c.K, by positivity, fun r hr => ?_⟩
  have := c.slope_ge r
  rw [div_le_iff₀ K] at hr; linarith

lemma w_up {r : ℝ} (h : 0 < r) : c.w (r • up) = c.slope r • up := by
  have n : ‖r • up‖ = r := by rw [norm_smul, up_norm, mul_one, Real.norm_eq_abs, abs_of_pos h]
  unfold Par.w; rw [n, smul_smul, div_mul_cancel₀ _ h.ne']

lemma two_up (r : ℝ) : (r • up) 2 = r := by simp [up_coord]

lemma slope_strict {r s : ℝ} (hr : 0 < c.slope r) (r0 : 0 < r) (h : r < s) : c.slope r < c.slope s := by
  refine lt_of_le_of_ne (c.slope_mono h.le) fun e => ?_
  have s0 := r0.trans h
  have n : c.w (r • up) ≠ 0 := by rw [w_up c r0]; exact smul_ne_zero hr.ne' (norm_ne_zero_iff.1 (by rw [up_norm]; exact one_ne_zero))
  have := c.w_inj n (Q := s • up) (by rw [w_up c r0, w_up c s0, e])
  have := congrArg (fun P : Space => P 2) this
  simp only [two_up] at this; linarith

/-- the push over an even clock -/
noncomputable def rest (R : ℝ) : Plane where
  T t _ := t
  y _ z := c.slope R * z
  P _ _ := R • up

lemma one_par : ∃ _ : Par, True := ⟨⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩, trivial⟩

/-- rest lasts -/
theorem not_f2 : ¬ F2 := fun f => by
  obtain ⟨c, -⟩ := one_par
  obtain ⟨R, R0, hR⟩ := big c
  have s0 := hR R le_rfl
  have e1 : ∀ t z, dt (rest c R).T t z = 1 := fun t z => (hasDerivAt_id t).deriv
  have e2 : dz (rest c R).T = fun _ _ => 0 := by funext t z; exact (hasDerivAt_const z t).deriv
  have e3 : theta (rest c R) = fun _ _ => 0 := by unfold theta; rw [e2]; funext t z; exact (hasDerivAt_const z (0 : ℝ)).deriv
  have e4 : ∀ t z, dz (theta (rest c R)) t z = 0 := fun t z => by rw [e3]; exact (hasDerivAt_const z (0 : ℝ)).deriv
  have e5 : ∀ t z, dz (rest c R).y t z = c.slope R := fun t z => (((hasDerivAt_id z).const_mul (c.slope R)).congr_deriv (mul_one _)).deriv
  have e6 : ∀ t z, dt (rest c R).y t z = 0 := fun t z => (hasDerivAt_const t (c.slope R * z)).deriv
  have g : ∀ t z, grade 0 (rest c R) t z = c.slope R • up := fun t z => by unfold grade; rw [e5, zero_add]
  refine f c 1 0 univ (rest c R) 1 R (c.slope R) 0 one_pos ⟨isOpen_univ, ⟨⟨?_, ?_, ?_⟩, by simp, fun t _ z => by rw [e1]; exact one_pos, fun t _ z => by rw [e5]; exact s0⟩,
    ⟨fun t _ z => ?_, fun t _ z z' => ?_, fun t _ z z' => ?_⟩, ⟨one_pos, fun t _ z => by rw [e1, e1], fun t _ z => by rw [e5, e5], fun t _ z => by rw [e3]⟩, subset_univ _, ⟨fun t _ z => ?_, fun t _ z => ?_⟩⟩
  · exact contDiff_fst.contDiffOn
  · exact (contDiff_const.mul contDiff_snd).contDiffOn
  · exact continuousOn_const
  · rw [g]; exact (w_up c R0).symm
  · rw [e1, e1]; rfl
  · rw [e1, e1, e4, e4, e6, e6]; rfl
  · rw [e1, one_mul]; exact two_up R
  · rw [g, norm_smul, up_norm, mul_one, Real.norm_eq_abs, abs_of_pos s0]

/-! ### lam = 0 -/

/-- the push stands still over a clock that runs uneven for ever -/
noncomputable def stand (Q : ℝ) : Plane where
  T t z := (2 + Real.cos z) * t
  y _ z := ∫ x in (0 : ℝ)..z, c.slope (Q / (2 + Real.cos x))
  P _ z := (Q / (2 + Real.cos z)) • up

/-- for lam = 0 a ripple with the quantity above zero can last for ever -/
theorem not_f1 : ¬ F1 := fun f => by
  obtain ⟨c, -⟩ := one_par
  obtain ⟨R, R0, hR⟩ := big c
  set Q := 3 * R with hQ
  have Q0 : 0 < Q := by positivity
  have N0 : ∀ z, 1 ≤ 2 + Real.cos z ∧ 2 + Real.cos z ≤ 3 := fun z => ⟨by linarith [Real.neg_one_le_cos z], by linarith [Real.cos_le_one z]⟩
  have Np : ∀ z, 0 < 2 + Real.cos z := fun z => one_pos.trans_le (N0 z).1
  set s : ℝ → ℝ := fun z => c.slope (Q / (2 + Real.cos z)) with hs
  have Rq : ∀ z, R ≤ Q / (2 + Real.cos z) := fun z => by rw [le_div_iff₀ (Np z), hQ]; nlinarith [(N0 z).2]
  have s0 : ∀ z, 0 < s z := fun z => hR _ (Rq z)
  have cq : Continuous fun z => Q / (2 + Real.cos z) := continuous_const.div (continuous_const.add Real.continuous_cos) fun z => (Np z).ne'
  have cs : Continuous s := c.slope_cont.comp cq
  have dY : ∀ z, HasDerivAt (fun z => ∫ x in (0 : ℝ)..z, s x) (s z) z := fun z => (cs.integral_hasStrictDerivAt 0 z).hasDerivAt
  have e1 : ∀ t z, dt (stand c Q).T t z = 2 + Real.cos z := fun t z => (((hasDerivAt_id t).const_mul (2 + Real.cos z)).congr_deriv (mul_one _)).deriv
  have e2 : dz (stand c Q).T = fun t z => -Real.sin z * t := by funext t z; exact (((Real.hasDerivAt_cos z).const_add 2).mul_const t).deriv
  have e3 : theta (stand c Q) = fun t z => -Real.cos z * t := by unfold theta; rw [e2]; funext t z; exact ((Real.hasDerivAt_sin z).neg.mul_const t).deriv
  have e5 : ∀ t z, dz (stand c Q).y t z = s z := fun t z => (dY z).deriv
  have e6 : ∀ t z, dt (stand c Q).y t z = 0 := fun t z => (hasDerivAt_const t _).deriv
  have g : ∀ t z, grade 0 (stand c Q) t z = s z • up := fun t z => by unfold grade; rw [e5, zero_add]
  have two : ∀ t z, ((stand c Q).P t z) 2 = Q / (2 + Real.cos z) := fun t z => two_up _
  have NP : ∀ t z, dt (stand c Q).T t z * ((stand c Q).P t z) 2 = Q := fun t z => by rw [e1, two]; exact mul_div_cancel₀ _ (Np z).ne'
  refine f c 0 0 univ (stand c Q) (2 * Real.pi) Q (c.slope Q) 1 le_rfl ⟨isOpen_univ, ⟨⟨?_, ?_, ?_⟩, by simp, fun t _ z => by rw [e1]; exact Np z, fun t _ z => by rw [e5]; exact s0 z⟩,
    ⟨fun t _ z => ?_, fun t _ z z' => by rw [NP, NP], fun t _ z z' => by rw [e6, e6]; simp⟩,
    ⟨Real.two_pi_pos, fun t _ z => by rw [e1, e1, Real.cos_add_two_pi], fun t _ z => by rw [e5, e5]; simp only [hs, Real.cos_add_two_pi], fun t _ z => by rw [e3]; simp only [Real.cos_add_two_pi]⟩,
    subset_univ _, ⟨fun t _ z => NP t z, fun t _ z => ?_⟩⟩ ?_
  · exact ((contDiff_const.add (Real.contDiff_cos.comp contDiff_snd)).mul contDiff_fst).contDiffOn
  · have : ContDiff ℝ 1 fun z => ∫ x in (0 : ℝ)..z, s x := contDiff_one_iff_deriv.2 ⟨fun z => (dY z).differentiableAt, by rw [show deriv (fun z => ∫ x in (0 : ℝ)..z, s x) = s from funext fun z => (dY z).deriv]; exact cs⟩
    exact (this.comp contDiff_snd).contDiffOn
  · exact ((cq.comp continuous_snd).smul continuous_const).continuousOn
  · rw [g]; exact (w_up c (div_pos Q0 (Np z))).symm
  · rw [g, norm_smul, up_norm, mul_one, Real.norm_eq_abs, abs_of_pos (s0 z)]
    exact c.slope_mono (div_le_self Q0.le (N0 z).1)
  · -- the quantity at the time 1
    have ic : ∫ z in (0 : ℝ)..(2 * Real.pi), Real.cos z = 0 := by rw [integral_cos]; simp
    have mt : mean (2 * Real.pi) (theta (stand c Q) 1) = 0 := by
      unfold mean; rw [e3]; simp only [mul_one, intervalIntegral.integral_neg, ic, neg_zero, zero_div]
    unfold lift
    rw [mt, e3]
    simp only [e5]
    set m := mean (2 * Real.pi) (dz (stand c Q).y 1)
    set k := c.slope (Q / 2) with hk
    have split : ∀ z, (-Real.cos z * 1 - 0) * (s z - m) = -Real.cos z * (s z - k) + (m - k) * Real.cos z := fun z => by ring
    simp only [split]
    rw [intervalIntegral.integral_add (f := fun z => -Real.cos z * (s z - k)) (g := fun z => (m - k) * Real.cos z) ((Real.continuous_cos.neg.mul (cs.sub continuous_const)).intervalIntegrable _ _) ((continuous_const.mul Real.continuous_cos).intervalIntegrable _ _), intervalIntegral.integral_const_mul, ic, mul_zero, add_zero]
    have sign : ∀ z, 0 ≤ -Real.cos z * (s z - k) := fun z => by
      rcases le_total 0 (Real.cos z) with h | h
      · have : s z ≤ k := c.slope_mono (div_le_div_of_nonneg_left Q0.le two_pos (by linarith))
        nlinarith
      · have : k ≤ s z := c.slope_mono (div_le_div_of_nonneg_left Q0.le (Np z) (by linarith))
        nlinarith
    refine intervalIntegral.integral_pos Real.two_pi_pos (Real.continuous_cos.neg.mul (cs.sub continuous_const)).continuousOn (fun z _ => sign z) ⟨0, ⟨le_rfl, Real.two_pi_pos.le⟩, ?_⟩
    have : s 0 < k := slope_strict c (s0 0) (div_pos Q0 (Np 0)) (div_lt_div_of_pos_left Q0 two_pos (by rw [Real.cos_zero]; norm_num))
    rw [Real.cos_zero]; linarith

end
end LCC7
