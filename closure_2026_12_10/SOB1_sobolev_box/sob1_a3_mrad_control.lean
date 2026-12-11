import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem radial_coco_twin (a : ℝ → ℝ) (L : ℝ)
    (hmono : ∀ s t, 0 ≤ s → s ≤ t → a s * s ≤ a t * t)
    (hlip : ∀ s t, 0 ≤ s → 0 ≤ t → |a s * s - a t * t| ≤ L * |s - t|) :
    FluxCoco (fun w : E => a ‖w‖ • w) L := by
  intro p q
  set s := ‖p‖
  set t := ‖q‖
  set c := inner ℝ p q
  set α := a s
  set β := a t
  have hs : 0 ≤ s := norm_nonneg _
  have ht : 0 ≤ t := norm_nonneg _
  have hc : |c| ≤ s * t := abs_real_inner_le_norm p q
  have hpp : inner ℝ p p = s ^ 2 := real_inner_self_eq_norm_sq p
  have hqq : inner ℝ q q = t ^ 2 := real_inner_self_eq_norm_sq q
  have hqp : inner ℝ q p = c := real_inner_comm p q
  have eN : ‖α • p - β • q‖ ^ 2 = α ^ 2 * s ^ 2 - 2 * (α * β * c) + β ^ 2 * t ^ 2 := by
    rw [← real_inner_self_eq_norm_sq]
    simp only [inner_sub_left, inner_sub_right, inner_smul_left, inner_smul_right, conj_trivial, hpp, hqq, hqp]
    ring
  have eI : inner ℝ (α • p - β • q) (p - q) = α * s ^ 2 - (α + β) * c + β * t ^ 2 := by
    simp only [inner_sub_left, inner_sub_right, inner_smul_left, conj_trivial, hpp, hqq, hqp]
    ring
  show ‖α • p - β • q‖ ^ 2 ≤ L * inner ℝ (α • p - β • q) (p - q)
  rw [eN, eI]
  -- the two collinear cases
  have g0 : ∀ r, 0 ≤ r → 0 ≤ a r * r := fun r hr => by simpa using hmono 0 r le_rfl hr
  have gL : ∀ r, 0 ≤ r → a r * r ≤ L * r := fun r hr => by
    have := hlip r 0 hr le_rfl
    simp only [mul_zero, sub_zero, abs_of_nonneg hr] at this
    exact (le_abs_self _).trans this
  have case1 : (α * s - β * t) ^ 2 ≤ L * ((α * s - β * t) * (s - t)) := by
    have hG := hlip s t hs ht
    have hsg : 0 ≤ (α * s - β * t) * (s - t) := by
      rcases le_total s t with h | h
      · have := hmono s t hs h; nlinarith
      · have := hmono t s ht h; nlinarith
    have habs : |(α * s - β * t) * (s - t)| = (α * s - β * t) * (s - t) := abs_of_nonneg hsg
    rw [abs_mul] at habs
    have hL0 : 0 ≤ L := by
      rcases eq_or_ne s t with h | h
      · have := hlip (s + 1) 0 (by linarith) le_rfl
        have h1 := g0 (s + 1) (by linarith)
        simp only [mul_zero, sub_zero, abs_of_nonneg h1, abs_of_nonneg (by linarith : (0:ℝ) ≤ s + 1)] at this
        nlinarith
      · have h1 := abs_nonneg (α * s - β * t)
        have h2 : 0 < |s - t| := abs_pos.2 (sub_ne_zero.2 h)
        nlinarith
    calc (α * s - β * t) ^ 2 = |α * s - β * t| * |α * s - β * t| := by rw [sq, abs_mul_abs_self]
      _ ≤ |α * s - β * t| * (L * |s - t|) := mul_le_mul_of_nonneg_left hG (abs_nonneg _)
      _ = L * (|α * s - β * t| * |s - t|) := by ring
      _ = L * ((α * s - β * t) * (s - t)) := by rw [habs]
  have case2 : (α * s + β * t) ^ 2 ≤ L * ((α * s + β * t) * (s + t)) := by
    have h1 := g0 s hs; have h2 := g0 t ht
    have h3 := gL s hs; have h4 := gL t ht
    have : α * s + β * t ≤ L * (s + t) := by linarith
    nlinarith
  -- affine in c
  set P := L * (α * s ^ 2 + β * t ^ 2) - (α ^ 2 * s ^ 2 + β ^ 2 * t ^ 2)
  set R := L * (α + β) - 2 * (α * β)
  have e1 : P - s * t * R = L * ((α * s - β * t) * (s - t)) - (α * s - β * t) ^ 2 := by simp only [P, R]; ring
  have e2 : P + s * t * R = L * ((α * s + β * t) * (s + t)) - (α * s + β * t) ^ 2 := by simp only [P, R]; ring
  have k1 : 0 ≤ P - s * t * R := by rw [e1]; linarith
  have k2 : 0 ≤ P + s * t * R := by rw [e2]; linarith
  have key : 0 ≤ P - c * R := by
    have hc1 := le_abs_self c
    have hc2 := neg_abs_le c
    rcases le_total 0 R with hR | hR
    · nlinarith
    · nlinarith
  have e3 : L * (α * s ^ 2 - (α + β) * c + β * t ^ 2) - (α ^ 2 * s ^ 2 - 2 * (α * β * c) + β ^ 2 * t ^ 2)
      = P - c * R := by simp only [P, R]; ring
  linarith

end SOB1
