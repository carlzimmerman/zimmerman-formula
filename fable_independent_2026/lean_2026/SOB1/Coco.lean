import SOB1.H2loc

/-!
# SOB1.Coco — A3 N1: co-coercive radial fluxes (form B), with no lower bound on |grad u|

* `radial_coco` (N1-T1): A(w) = a(|w|) w with g(t) = a(t) t nondecreasing and L-Lipschitz on [0, inf) satisfies
  ||A p - A q||^2 <= L <A p - A q, p - q>. The inequality is affine in c = <p, q> on [-|p||q|, |p||q|], so it reduces to
  the two collinear cases, which are one-dimensional.
* `formB_coco` (N1-T2): form B's flux, L = 1; SOB1's K.Df, L = 1/(4 pi G).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- co-coercivity -/
def FluxCoco (A : E → E) (L : ℝ) : Prop := ∀ p q, ‖A p - A q‖ ^ 2 ≤ L * inner ℝ (A p - A q) (p - q)

/-- N1-T1 -/
theorem radial_coco (a : ℝ → ℝ) (L : ℝ)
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

/-- form B's scalar profile g(t) = muB(t/a0) t = t^2/(a0 + t): the difference identity -/
theorem gB_prof_sub {a0 : ℝ} (ha : 0 < a0) {s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    DRV1.muB (s / a0) * s - DRV1.muB (t / a0) * t
      = (s - t) * ((a0 * s + a0 * t + s * t) / ((a0 + s) * (a0 + t))) := by
  unfold DRV1.muB
  have h1 : 0 < a0 + s := by linarith
  have h2 : 0 < a0 + t := by linarith
  field_simp
  ring

theorem gB_prof_k {a0 : ℝ} (ha : 0 < a0) {s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    0 ≤ (a0 * s + a0 * t + s * t) / ((a0 + s) * (a0 + t)) ∧
      (a0 * s + a0 * t + s * t) / ((a0 + s) * (a0 + t)) ≤ 1 := by
  have h1 : 0 < a0 + s := by linarith
  have h2 : 0 < a0 + t := by linarith
  refine ⟨by positivity, ?_⟩
  rw [div_le_one (by positivity)]
  nlinarith [sq_nonneg a0]

/-- N1-T2: form B's flux is co-coercive with L = 1 -/
theorem formB_coco {a0 : ℝ} (ha : 0 < a0) : FluxCoco (gB (E := E) a0) 1 := by
  have h := radial_coco (E := E) (fun t => DRV1.muB (t / a0)) 1 (fun s t hs hst => by
      have ht : 0 ≤ t := hs.trans hst
      have e := gB_prof_sub ha hs ht
      have k := (gB_prof_k ha hs ht).1
      have : (s - t) * ((a0 * s + a0 * t + s * t) / ((a0 + s) * (a0 + t))) ≤ 0 :=
        mul_nonpos_of_nonpos_of_nonneg (by linarith) k
      linarith)
    (fun s t hs ht => by
      rw [gB_prof_sub ha hs ht, abs_mul, abs_of_nonneg (gB_prof_k ha hs ht).1, one_mul]
      exact mul_le_of_le_one_right (abs_nonneg _) (gB_prof_k ha hs ht).2)
  intro p q
  exact h p q

theorem coco_smul {A : E → E} {L κ : ℝ} (hκ : 0 ≤ κ) (h : FluxCoco A L) : FluxCoco (fun w => κ • A w) (κ * L) := by
  intro p q
  rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_nonneg hκ, inner_smul_left, conj_trivial, mul_pow]
  have := h p q
  have : κ ^ 2 * ‖A p - A q‖ ^ 2 ≤ κ ^ 2 * (L * inner ℝ (A p - A q) (p - q)) :=
    mul_le_mul_of_nonneg_left this (sq_nonneg κ)
  calc κ ^ 2 * ‖A p - A q‖ ^ 2 ≤ κ ^ 2 * (L * inner ℝ (A p - A q) (p - q)) := this
    _ = κ * L * (κ * inner ℝ (A p - A q) (p - q)) := by ring

/-- SOB1's flux for form B: co-coercive with L = 1/(4 pi G) -/
theorem formB_Df_coco {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) :
    FluxCoco ((Box.formBCoef hG ha).Df (E := E)) (1 / (4 * π * G)) := by
  have hκ : 2 * (Box.formBCoef hG ha).c / (Box.formBCoef hG ha).a0 ^ 2 = 1 / (4 * π * G) := by
    simp only [Box.formBCoef]; field_simp; ring
  have hf : (Box.formBCoef hG ha).Df (E := E) = fun w => (1 / (4 * π * G)) • gB a0 w := by
    funext w; rw [Df_eq, hκ]; rfl
  have h0 : 0 ≤ 1 / (4 * π * G) := by have := Real.pi_pos; positivity
  rw [hf]
  have := coco_smul h0 (formB_coco (E := E) ha)
  simpa using this

end SOB1
