import ELV1.Grow7
import Mathlib.Analysis.SpecialFunctions.JapaneseBracket

/-!
# OPR3, the altered twin on R^3, in the record's own notation (stretch item)

K = 1 and G = -((1 + r^2)^2/15) I, negative. psi = exp(t) (1 + r^2)^(-5/2) solves K psi_tt = div(G grad psi) at every
point, has a finite positive int psi^2, and int psi^2 grows like exp(2t). So G >= 0 cannot be dropped.
-/

open Set Filter Topology MeasureTheory Finset
open ELV1.D3

noncomputable section

namespace OPR3.Twin

def Q (z : Fin 4 → ℝ) : ℝ := 1 + ∑ i : Fin 3, z i.succ ^ 2
def ψ (z : Fin 4 → ℝ) : ℝ := Real.exp (z 0) * Q z ^ (-(5 / 2) : ℝ)
def G (i j : Fin 3) (z : Fin 4 → ℝ) : ℝ := if i = j then -(Q z ^ (2 : ℝ) / 15) else 0

theorem Q_pos (z : Fin 4 → ℝ) : 0 < Q z := by
  have : 0 ≤ ∑ i : Fin 3, z i.succ ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
  unfold Q; linarith

theorem Q_diff (z : Fin 4 → ℝ) : DifferentiableAt ℝ Q z := by unfold Q; fun_prop

theorem pdi_Q (μ : Fin 4) (z : Fin 4 → ℝ) : pdi Q μ z = if μ = 0 then 0 else 2 * z μ := by
  unfold Q
  have hs : ∀ k ∈ (Finset.univ : Finset (Fin 3)), DifferentiableAt ℝ (fun y : Fin 4 → ℝ => y k.succ ^ 2) z :=
    fun k _ => by fun_prop
  rw [pdi_add (by fun_prop) (DifferentiableAt.fun_sum hs), pdi_const, pdi_sum _ hs]
  simp only [pdi_pow2 (differentiableAt_apply _ _), pdi_coord]
  refine Fin.cases ?_ (fun j => ?_) μ
  · simp
  · have e : ∀ k : Fin 3, (Pi.single j.succ (1 : ℝ) : Fin 4 → ℝ) k.succ = if k = j then 1 else 0 := fun k => by
      by_cases h : k = j
      · subst h; simp
      · rw [if_neg h, Pi.single_eq_of_ne fun hh => h (Fin.succ_injective _ hh)]
    simp only [e, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true, zero_add,
      Fin.succ_ne_zero, ite_false]

theorem Qp_diff (p : ℝ) (z : Fin 4 → ℝ) : DifferentiableAt ℝ (fun y => Q y ^ p) z :=
  (Q_diff z).rpow_const (.inl (Q_pos z).ne')

theorem pdi_Qp (p : ℝ) (μ : Fin 4) (z : Fin 4 → ℝ) : pdi (fun y => Q y ^ p) μ z = p * Q z ^ (p - 1) * pdi Q μ z := by
  unfold pdi
  rw [((Q_diff z).hasFDerivAt.rpow_const (p := p) (.inl (Q_pos z).ne')).fderiv]
  simp

theorem pdi_exp (μ : Fin 4) (z : Fin 4 → ℝ) :
    pdi (fun y : Fin 4 → ℝ => Real.exp (y 0)) μ z = if μ = 0 then Real.exp (z 0) else 0 := by
  unfold pdi
  rw [(((hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 4) z)).exp).fderiv]
  by_cases h : μ = 0
  · subst h; simp
  · simp [h, Ne.symm h]

theorem exp_diff (z : Fin 4 → ℝ) : DifferentiableAt ℝ (fun y : Fin 4 → ℝ => Real.exp (y 0)) z := by fun_prop

theorem ψ_t : pdi ψ 0 = ψ := by
  funext z
  unfold ψ
  rw [pdi_mul (exp_diff z) (Qp_diff _ z), pdi_exp, pdi_Qp, pdi_Q]
  simp

theorem flux_eq (j : Fin 3) : gflux G ψ j = fun z => (1 / 3) * (Real.exp (z 0) * (z j.succ * Q z ^ (-(3 / 2) : ℝ))) := by
  funext z
  have h : pdi ψ j.succ z = Real.exp (z 0) * (-(5 / 2) * Q z ^ (-(5 / 2) - 1 : ℝ) * (2 * z j.succ)) := by
    unfold ψ
    rw [pdi_mul (exp_diff z) (Qp_diff _ z), pdi_exp, pdi_Qp, pdi_Q]
    simp [Fin.succ_ne_zero]
  have e : Q z ^ (-(3 / 2) : ℝ) = Q z ^ (2 : ℝ) * Q z ^ (-(5 / 2) - 1 : ℝ) := by
    rw [← Real.rpow_add (Q_pos z)]; norm_num
  unfold gflux
  simp only [G, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  rw [h, e]; ring

/-- psi solves the wave equation with K = 1 and the negative medium G, at every point of spacetime -/
theorem wave (z : Fin 4 → ℝ) : (1 : ℝ) * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z := by
  have hj : ∀ j : Fin 3, pdi (gflux G ψ j) j.succ z =
      (1 / 3) * (Real.exp (z 0) * (Q z ^ (-(3 / 2) : ℝ) - 3 * z j.succ ^ 2 * Q z ^ (-(5 / 2) : ℝ))) := by
    intro j
    have d1 : DifferentiableAt ℝ (fun y : Fin 4 → ℝ => y j.succ) z := differentiableAt_apply _ _
    have d2 : DifferentiableAt ℝ (fun y : Fin 4 → ℝ => y j.succ * Q y ^ (-(3 / 2) : ℝ)) z := d1.mul (Qp_diff _ z)
    rw [flux_eq, pdi_const_mul (f := fun y => Real.exp (y 0) * (y j.succ * Q y ^ (-(3 / 2) : ℝ))) _ ((exp_diff z).mul d2), pdi_mul (exp_diff z) d2, pdi_exp,
      pdi_mul d1 (Qp_diff _ z), pdi_Qp, pdi_Q, pdi_coord]
    have e : (-(3 / 2) - 1 : ℝ) = -(5 / 2) := by norm_num
    simp only [Fin.succ_ne_zero, ite_false, Pi.single_eq_same, e]
    ring
  simp only [hj]
  rw [ψ_t, ψ_t]
  have e : Q z ^ (-(3 / 2) : ℝ) = Q z * Q z ^ (-(5 / 2) : ℝ) := by
    nth_rewrite 2 [← Real.rpow_one (Q z)]
    rw [← Real.rpow_add (Q_pos z)]; norm_num
  simp only [e, Fin.sum_univ_three, ψ]
  have hQ : Q z = 1 + (z (Fin.succ 0) ^ 2 + z (Fin.succ 1) ^ 2 + z (Fin.succ 2) ^ 2) := by
    simp [Q, Fin.sum_univ_three]
  generalize Q z ^ (-(5 / 2) : ℝ) = q
  rw [hQ]; ring

theorem G_neg (z : Fin 4 → ℝ) (v : Fin 3 → ℝ) (hv : v ≠ 0) : ∑ i, ∑ j, G i j z * v i * v j < 0 := by
  have h1 : 0 < ∑ i, v i ^ 2 := by
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hv
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _) ⟨i, Finset.mem_univ i, by have : v i ≠ 0 := hi; positivity⟩
  have h2 : ∑ i, ∑ j, G i j z * v i * v j = -(Q z ^ (2 : ℝ) / 15) * ∑ i, v i ^ 2 := by
    simp only [G, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true, Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [h2]
  have := Real.rpow_pos_of_pos (Q_pos z) 2
  nlinarith [mul_pos this h1]

theorem growth (t : ℝ) : l2s ψ t = Real.exp (2 * t) * l2s ψ 0 := by
  unfold l2s
  rw [← integral_const_mul]
  refine integral_congr_ae (.of_forall fun y => ?_)
  have hQ : ∀ s, Q (emb s y) = 1 + ∑ i, y i ^ 2 := fun s => by simp [Q, emb]
  have h0 : ∀ s, emb s y 0 = s := fun s => by simp [emb]
  simp only [ψ, hQ, h0, Real.exp_zero, one_mul]
  rw [mul_pow, ← Real.exp_nat_mul]; norm_num

theorem l2_pos : 0 < l2s ψ 0 := by
  have hQ : ∀ y : Fin 3 → ℝ, Q (emb 0 y) = 1 + ∑ i, y i ^ 2 := fun y => by simp [Q, emb]
  have e : ∀ y : Fin 3 → ℝ, ψ (emb 0 y) ^ 2 = (1 + ∑ i, y i ^ 2) ^ (-(10 : ℝ) / 2) := fun y => by
    have hp : 0 < 1 + ∑ i, y i ^ 2 := by rw [← hQ]; exact Q_pos _
    simp only [ψ, hQ]
    rw [mul_pow, ← Real.rpow_mul_natCast hp.le]
    simp [emb]; norm_num
  have hc : Continuous fun y : Fin 3 → ℝ => (1 + ∑ i, y i ^ 2) ^ (-(10 : ℝ) / 2) :=
    (by fun_prop : Continuous fun y : Fin 3 → ℝ => 1 + ∑ i, y i ^ 2).rpow_const fun y =>
      .inl (by rw [← hQ]; exact (Q_pos _).ne')
  have hi : Integrable fun y : Fin 3 → ℝ => (1 + ∑ i, y i ^ 2) ^ (-(10 : ℝ) / 2) := by
    refine (integrable_rpow_neg_one_add_norm_sq (E := Fin 3 → ℝ) (μ := volume) (r := 10) (by simp; norm_num)).mono
      hc.aestronglyMeasurable (.of_forall fun y => ?_)
    have h1 : ‖y‖ ^ 2 ≤ ∑ i, y i ^ 2 := by
      have hs : 0 ≤ ∑ i, y i ^ 2 := Finset.sum_nonneg fun _ _ => sq_nonneg _
      have : ‖y‖ ≤ Real.sqrt (∑ i, y i ^ 2) := (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i =>
        Real.abs_le_sqrt (Finset.single_le_sum (f := fun i => y i ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i))
      calc ‖y‖ ^ 2 ≤ Real.sqrt (∑ i, y i ^ 2) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) this 2
        _ = _ := Real.sq_sqrt hs
    have h2 : 0 < 1 + ‖y‖ ^ 2 := by positivity
    rw [Real.norm_of_nonneg (Real.rpow_nonneg (by linarith) _), Real.norm_of_nonneg (Real.rpow_nonneg h2.le _)]
    exact Real.rpow_le_rpow_of_nonpos h2 (by linarith) (by norm_num)
  unfold l2s
  simp only [e]
  rw [integral_pos_iff_support_of_nonneg (fun y => Real.rpow_nonneg (by rw [← hQ]; exact (Q_pos _).le) _) hi]
  have : (Function.support fun y : Fin 3 → ℝ => (1 + ∑ i, y i ^ 2) ^ (-(10 : ℝ) / 2)) = Set.univ :=
    Set.eq_univ_of_forall fun y => (Real.rpow_pos_of_pos (hQ y ▸ Q_pos (emb 0 y)) _).ne'
  rw [this]
  simp

/-- THE TWIN: with G < 0 the record's growth bound (ELV1 `growth_bound`, `growth_time_bound`) has no analogue -/
theorem negative_medium_grows :
    (∀ z (v : Fin 3 → ℝ), v ≠ 0 → ∑ i, ∑ j, G i j z * v i * v j < 0) ∧
    (∀ z, (1 : ℝ) * pdi (pdi ψ 0) 0 z = ∑ j : Fin 3, pdi (gflux G ψ j) j.succ z) ∧
    0 < l2s ψ 0 ∧ ∀ t, l2s ψ t = Real.exp (2 * t) * l2s ψ 0 :=
  ⟨G_neg, wave, l2_pos, growth⟩

end OPR3.Twin

#print axioms OPR3.Twin.negative_medium_grows
