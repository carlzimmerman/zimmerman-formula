import Mathlib
/-! # WND1: a0 from winds of young stars. What is proved (kappa is NOT derived here)
1. `wind_budget`: halo mass `V^3/(10 G H)`, ordinary share `f`, winds that carry off `s m Q/V`: then `(α V)^4/(G m) = 10 α^4 H/f (V + s Q)`.
2. `grows_with_stars`: at one speed this grows with the star share, so gas-rich galaxies must lie low.
3. `near_constant`: it is within a factor `1 + e` of `10 α^4 H s Q/f` if `V ≤ e s Q`.
4. `toy_not_formB`: stars made from a share `f` of the first mass with efficiency `x/(x+q)`, the cold part kept, do not obey `b (g + a) = g^2` for any `a` if `f < 1`.
The premises (winds, halo formula) are inputs. -/
namespace WND1

theorem wind_budget {G H V f α s Q m : ℝ} (hG : 0 < G) (hH : 0 < H) (hV : 0 < V) (hf : 0 < f) (hs : 0 ≤ s) (hQ : 0 ≤ Q)
    (h : m = f * (V ^ 3 / (10 * G * H)) - s * m * (Q / V)) : (α * V) ^ 4 / (G * m) = 10 * α ^ 4 * H / f * (V + s * Q) := by
  have p : 0 < V + s * Q := by positivity
  have e : m * (V + s * Q) = f * V ^ 4 / (10 * G * H) := by
    have h1 : m * V = f * (V ^ 3 / (10 * G * H)) * V - s * m * Q := by
      calc m * V = (f * (V ^ 3 / (10 * G * H)) - s * m * (Q / V)) * V := by rw [← h]
        _ = _ := by field_simp
    have h2 : f * (V ^ 3 / (10 * G * H)) * V = f * V ^ 4 / (10 * G * H) := by ring
    linarith
  have e2 : m = f * V ^ 4 / (10 * G * H) / (V + s * Q) := by rw [eq_div_iff p.ne', e]
  rw [e2]; field_simp

theorem grows_with_stars {α H f V Q s t : ℝ} (hα : 0 < α) (hH : 0 < H) (hf : 0 < f) (hQ : 0 < Q) (h : s < t) :
    10 * α ^ 4 * H / f * (V + s * Q) < 10 * α ^ 4 * H / f * (V + t * Q) := by
  have k : 0 < 10 * α ^ 4 * H / f := by positivity
  have := mul_lt_mul_of_pos_right h hQ
  exact mul_lt_mul_of_pos_left (by linarith) k

theorem near_constant {α H f V Q s e : ℝ} (hH : 0 < H) (hf : 0 < f) (hV : 0 ≤ V) (h : V ≤ e * (s * Q)) :
    10 * α ^ 4 * H / f * (s * Q) ≤ 10 * α ^ 4 * H / f * (V + s * Q) ∧ 10 * α ^ 4 * H / f * (V + s * Q) ≤ (1 + e) * (10 * α ^ 4 * H / f * (s * Q)) := by
  have k : 0 ≤ 10 * α ^ 4 * H / f := by positivity
  constructor
  · exact mul_le_mul_of_nonneg_left (by linarith) k
  · have := mul_le_mul_of_nonneg_left h k; nlinarith

theorem toy_not_formB {f q : ℝ} (hf : 0 < f) (hf1 : f < 1) (hq : 0 < q) :
    ¬ ∃ a : ℝ, ∀ x : ℝ, 0 < x → f * x * (x / (x + q)) * ((1 - f) * x + f * x * (x / (x + q)) + a) = ((1 - f) * x + f * x * (x / (x + q))) ^ 2 := by
  rintro ⟨a, h⟩
  have key : ∀ x : ℝ, 0 < x → (x + (1 - f) * q) ^ 2 = f * (x * (x + (1 - f) * q) + a * (x + q)) := by
    intro x hx
    have hp : x + q ≠ 0 := by positivity
    have h1 := h x hx
    have e : f * x * (x / (x + q)) * ((1 - f) * x + f * x * (x / (x + q)) + a) - ((1 - f) * x + f * x * (x / (x + q))) ^ 2
        = x ^ 2 / (x + q) ^ 2 * (f * (x * (x + (1 - f) * q) + a * (x + q)) - (x + (1 - f) * q) ^ 2) := by
      field_simp; ring
    have h2 : x ^ 2 / (x + q) ^ 2 * (f * (x * (x + (1 - f) * q) + a * (x + q)) - (x + (1 - f) * q) ^ 2) = 0 := by rw [← e]; linarith
    have h3 : x ^ 2 / (x + q) ^ 2 ≠ 0 := by positivity
    have := (mul_eq_zero.mp h2).resolve_left h3; linarith
  have k1 := key 1 one_pos; have k2 := key 2 two_pos; have k3 := key 3 three_pos
  have : f = 1 := by nlinarith
  linarith

end WND1

#print axioms WND1.wind_budget
#print axioms WND1.grows_with_stars
#print axioms WND1.near_constant
#print axioms WND1.toy_not_formB
