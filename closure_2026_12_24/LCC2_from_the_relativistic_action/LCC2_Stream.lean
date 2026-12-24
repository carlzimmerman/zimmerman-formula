import LCC2_Statement
/-! U3: the streams. -/
open MeasureTheory Set Filter Topology Matrix
namespace LCC2
open LCC1

lemma pair_eq (g : Tab) (V W : Fin 4 → ℝ) : pair g V W = V ⬝ᵥ (g *ᵥ W) := by
  simp only [pair, dotProduct, mulVec, Finset.mul_sum]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring

lemma pair_symm {g : Tab} (h : g.IsSymm) (V W : Fin 4 → ℝ) : pair g V W = pair g W V := by
  rw [pair_eq, pair_eq, dotProduct_mulVec, ← mulVec_transpose, h.eq, dotProduct_comm]

lemma quad_start (F : ℝ → ℝ) (a b c : ℝ) (h : ∀ t, F t = a + t * b + t ^ 2 * c) : HasDerivAt F b 0 := by
  have : F = fun t => a + t * b + t ^ 2 * c := funext h
  rw [this]
  have := (((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a).fun_add (((hasDerivAt_id (0 : ℝ)).fun_pow 2).mul_const c)
  exact this.congr_deriv (by simp)

lemma settled_iff {g : Tab} (hg : g.IsSymm) (M : ℝ) (V p : Fin 4 → ℝ) (e : ℝ) :
    Settled g M V p e ↔ (V = e • (g⁻¹ *ᵥ p)) ∧ pair g⁻¹ p p = -M ^ 2 := by
  have hI : (g⁻¹).IsSymm := by unfold Matrix.IsSymm; rw [Matrix.transpose_nonsing_inv, hg.eq]
  have d1 : ∀ a, HasDerivAt (fun t : ℝ => stream g M V (p + t • Pi.single a 1) e) (V a - e * (g⁻¹ *ᵥ p) a) 0 := fun a => by
    refine quad_start _ (stream g M V p e) _ (-(e / 2 * g⁻¹ a a)) fun t => ?_
    have s : ∀ q : Fin 4 → ℝ, stream g M V q e = q ⬝ᵥ V - e / 2 * (pair g⁻¹ q q + M ^ 2) := fun q => rfl
    have q1 : pair g⁻¹ (p + t • Pi.single a 1) (p + t • Pi.single a 1) = pair g⁻¹ p p + 2 * t * (g⁻¹ *ᵥ p) a + t ^ 2 * g⁻¹ a a := by
      have x1 : pair g⁻¹ p (Pi.single a 1) = (g⁻¹ *ᵥ p) a := by rw [pair_symm hI, pair_eq, single_dotProduct, one_mul]
      have x2 : pair g⁻¹ (Pi.single a 1) p = (g⁻¹ *ᵥ p) a := by rw [pair_eq, single_dotProduct, one_mul]
      have x3 : pair g⁻¹ (Pi.single a 1) (Pi.single a 1) = g⁻¹ a a := by rw [pair_eq, single_dotProduct, one_mul]; simp
      have : pair g⁻¹ (p + t • Pi.single a 1) (p + t • Pi.single a 1) =
          pair g⁻¹ p p + t * pair g⁻¹ p (Pi.single a 1) + t * pair g⁻¹ (Pi.single a 1) p + t ^ 2 * pair g⁻¹ (Pi.single a 1) (Pi.single a 1) := by
        simp only [pair_eq, mulVec_add, mulVec_smul, add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, smul_eq_mul]; ring
      rw [this, x1, x2, x3]; ring
    rw [s, s, q1, add_dotProduct, smul_dotProduct, single_dotProduct, smul_eq_mul]; ring
  have d2 : HasDerivAt (fun t : ℝ => stream g M V p (e + t)) (-(pair g⁻¹ p p + M ^ 2) / 2) 0 :=
    quad_start _ (stream g M V p e) _ 0 fun t => by unfold stream; ring
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨funext fun a => ?_, ?_⟩
    · have := (d1 a).unique (h1 a); simp only [Pi.smul_apply, smul_eq_mul]; linarith
    · have := d2.unique h2; linarith
  · rintro ⟨h1, h2⟩
    refine ⟨fun a => ?_, ?_⟩
    · convert d1 a using 1; have := congrFun h1 a; simp only [Pi.smul_apply, smul_eq_mul] at this; linarith
    · convert d2 using 1; rw [h2]; ring

theorem u3 : U3 := by
  intro g M V hg hd hM
  have u : IsUnit g.det := isUnit_iff_ne_zero.2 hd
  constructor
  · intro p e he hs
    obtain ⟨h1, h2⟩ := (settled_iff hg M V p e).1 hs
    have gV : g *ᵥ V = e • p := by rw [h1, mulVec_smul, mulVec_mulVec, mul_nonsing_inv _ u, one_mulVec]
    have v : pair g V V = -(e * M) ^ 2 := by
      rw [pair_eq, gV]; conv_lhs => rw [h1]
      rw [smul_dotProduct, dotProduct_smul, dotProduct_comm, ← pair_eq, h2, smul_eq_mul, smul_eq_mul]; ring
    have r : √(-pair g V V) = e * M := by rw [v, neg_neg]; exact Real.sqrt_sq (by positivity)
    refine ⟨by rw [v]; have : 0 < e * M := by positivity
               nlinarith, by rw [r]; field_simp, fun a => ?_, ?_⟩
    · have := congrFun gV a
      simp only [mulVec, dotProduct, Pi.smul_apply, smul_eq_mul] at this
      rw [this]; field_simp
    · have s : stream g M V p e = p ⬝ᵥ V - e / 2 * (pair g⁻¹ p p + M ^ 2) := rfl
      rw [s, h2, r, h1, dotProduct_smul, ← pair_eq, h2, smul_eq_mul]; ring
  · intro hV
    have p0 : 0 < √(-pair g V V) := Real.sqrt_pos.2 (by linarith)
    have sq := Real.mul_self_sqrt (show 0 ≤ -pair g V V by linarith)
    refine ⟨(√(-pair g V V) / M)⁻¹ • (g *ᵥ V), √(-pair g V V) / M, by positivity, (settled_iff hg _ _ _ _).2 ⟨?_, ?_⟩⟩
    · rw [mulVec_smul, mulVec_mulVec, nonsing_inv_mul _ u, one_mulVec, smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
    · rw [pair_eq, mulVec_smul, mulVec_mulVec, nonsing_inv_mul _ u, one_mulVec, smul_dotProduct, dotProduct_smul, dotProduct_comm, ← pair_eq, smul_eq_mul, smul_eq_mul]
      have : pair g V V = -(√(-pair g V V) * √(-pair g V V)) := by rw [sq]; ring
      generalize √(-pair g V V) = r at *
      rw [this]; field_simp
end LCC2
