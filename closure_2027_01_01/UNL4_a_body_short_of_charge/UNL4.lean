import Mathlib
/-! UNL4. The sum by hand of the frozen page, as mathematics. Everything is over a0.
  The candidate's push at rest on its upper branch: cold pull D = E/(1+E) + eps E, ordinary pull n = E - D, with eps = 3/1000.
  The branch begins at the let-go point E0 = 2/25, where E0/(1+E0) is the threshold D0 = 2/27.
  threshold_is_D0      : (2/25)/(1 + 2/25) = 2/27.
  let_go_point         : at E0 the cold pull is 25081/337500 and the ordinary pull 1919/337500.
  full_amount          : their ratio, the settled charge over the ordinary mass of a point body filled to its let-go radius, is 25081/1919,
                         between 13.069 and 13.070.
  short_iff            : a body holding X/k times its ordinary mass (X the cosmic ratio, k > 0 the share of its patch's ordinary matter
                         that it kept) holds less than the full amount exactly when k > X * 1919/25081.
  share_541            : for X = 5.41 that share lies between 0.4139 and 0.4140.
  rest_pull_factored   : the ordinary pull at rest less its let-go value, factored.
  no_rest_below        : on the branch (E >= 2/25) the ordinary pull at rest is at least 1919/337500: charge cannot rest on the law
                         where the ordinary pull is smaller. That is the let-go radius.
  rest_pull_strictMono : on the branch the ordinary pull at rest rises strictly with the push, so each ordinary pull has at most one
                         rest state: the law is one curve, and the settled charge inside a radius cannot exceed what it gives.
Nothing here is about nature: arithmetic and algebra only. That capture gives X/k, and that X = 5.41, are inputs.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace UNL4

/-- cold pull over a0 on the upper branch of the push, for a push E -/
noncomputable def coldPull (eps E : ℝ) : ℝ := E / (1 + E) + eps * E
/-- ordinary pull over a0 that calm charge balances at rest -/
noncomputable def ordPull (eps E : ℝ) : ℝ := E - coldPull eps E

theorem threshold_is_D0 : (2/25 : ℝ) / (1 + 2/25) = 2/27 := by norm_num

theorem let_go_point :
    coldPull (3/1000) (2/25) = 25081/337500 ∧ ordPull (3/1000) (2/25) = 1919/337500 := by
  unfold ordPull coldPull; constructor <;> norm_num

theorem full_amount :
    coldPull (3/1000) (2/25) / ordPull (3/1000) (2/25) = 25081/1919
      ∧ (13.069 : ℝ) < 25081/1919 ∧ (25081/1919 : ℝ) < 13.070 := by
  obtain ⟨h1, h2⟩ := let_go_point
  refine ⟨?_, ?_, ?_⟩
  · rw [h1, h2]; norm_num
  · norm_num
  · norm_num

theorem short_iff (X k : ℝ) (hk : 0 < k) : X / k < 25081/1919 ↔ X * (1919/25081) < k := by
  have h : X / k < 25081/1919 ↔ X < 25081/1919 * k := by
    constructor
    · intro h
      have := mul_lt_mul_of_pos_right h hk
      have e : X / k * k = X := by field_simp
      rw [e] at this; exact this
    · intro h
      have e : X / k = X * k⁻¹ := div_eq_mul_inv X k
      have hk' : 0 < k⁻¹ := inv_pos.mpr hk
      have := mul_lt_mul_of_pos_right h hk'
      have e2 : 25081/1919 * k * k⁻¹ = 25081/1919 := by field_simp
      rw [e2] at this; rw [e]; exact this
  rw [h]; constructor <;> intro h' <;> linarith

theorem share_541 : (0.4139 : ℝ) < 5.41 * (1919/25081) ∧ (5.41 : ℝ) * (1919/25081) < 0.4140 := by
  constructor <;> norm_num

theorem rest_pull_factored (E : ℝ) (hE : 0 < 1 + E) :
    ordPull (3/1000) E - 1919/337500 = 997/1000 * (E - 2/25) * (E + 1919/26919) / (1 + E) := by
  have h : (1 + E) ≠ 0 := ne_of_gt hE
  unfold ordPull coldPull; field_simp; ring

theorem no_rest_below (E : ℝ) (hE : 2/25 ≤ E) : 1919/337500 ≤ ordPull (3/1000) E := by
  have h1 : (0:ℝ) < 1 + E := by linarith
  have key := rest_pull_factored E h1
  have pos : 0 ≤ 997/1000 * (E - 2/25) * (E + 1919/26919) / (1 + E) := by
    apply div_nonneg
    · apply mul_nonneg
      · apply mul_nonneg (by norm_num) (by linarith)
      · linarith
    · linarith
  linarith

theorem rest_pull_strictMono {E1 E2 : ℝ} (h1 : 2/25 ≤ E1) (h12 : E1 < E2) :
    ordPull (3/1000) E1 < ordPull (3/1000) E2 := by
  have a1 : (0:ℝ) < 1 + E1 := by linarith
  have a2 : (0:ℝ) < 1 + E2 := by linarith
  have n1 : (1 + E1) ≠ 0 := ne_of_gt a1
  have n2 : (1 + E2) ≠ 0 := ne_of_gt a2
  have key : ordPull (3/1000) E2 - ordPull (3/1000) E1
      = (E2 - E1) * ((E1 * E2 + E1 + E2) - 3/1000 * ((1 + E1) * (1 + E2))) / ((1 + E1) * (1 + E2)) := by
    unfold ordPull coldPull; field_simp; ring
  have p : 0 ≤ E1 * E2 := mul_nonneg (by linarith) (by linarith)
  have pos : 0 < (E2 - E1) * ((E1 * E2 + E1 + E2) - 3/1000 * ((1 + E1) * (1 + E2))) / ((1 + E1) * (1 + E2)) := by
    apply div_pos
    · apply mul_pos (by linarith)
      nlinarith [p]
    · exact mul_pos a1 a2
  linarith

end UNL4
