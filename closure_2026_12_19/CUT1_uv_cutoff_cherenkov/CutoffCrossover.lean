/-
CUT1: the finite statements behind the Cherenkov cutoff from a z = 3 UV term.
Dispersion w^2 = v^2 k^2 + k^6 / L^4 (L = Lambda_HL > 0), particle speed vp with 0 < v < vp <= 1.
(a1) at k_x with k_x^4 = L^4 (vp^2 - v^2) the phase speed equals vp (the crossover);
(a2) then k_x^4 <= L^4 (1 - v^2), i.e. k_x <= L (1 - v^2)^(1/4);
(a3) above the crossover the mode is faster than the particle (no Cherenkov emission);
(b1) survival: D = 2 / (S G p kc^2) >= path  <->  kc^2 <= 2 / (S G p path);
(b2) D is antitone in kc;
(c)  the trap: a phase speed A / k^3 (A > 0) falls below any vp > 0 for all large k, so such a mode never closes its
     own channel by itself.
Premises are hypotheses; no axiom declarations. Information only; frozen v3s kappa = 1/2 FITTED.
-/
import Mathlib

theorem crossover_speed (v vp L k : ℝ) (hL : 0 < L) (hk : k ^ 4 = L ^ 4 * (vp ^ 2 - v ^ 2)) :
    v ^ 2 * k ^ 2 + k ^ 6 / L ^ 4 = vp ^ 2 * k ^ 2 := by
  have hL4 : L ^ 4 ≠ 0 := by positivity
  have : k ^ 6 = k ^ 4 * k ^ 2 := by ring
  rw [this, hk]
  field_simp
  ring

theorem crossover_le (v vp L k : ℝ) (hL : 0 < L) (hvp : vp ^ 2 ≤ 1)
    (hk : k ^ 4 = L ^ 4 * (vp ^ 2 - v ^ 2)) : k ^ 4 ≤ L ^ 4 * (1 - v ^ 2) := by
  rw [hk]
  have : 0 < L ^ 4 := by positivity
  nlinarith

theorem above_crossover_fast (v vp L k : ℝ) (hL : 0 < L) (hk : 0 < k)
    (h : L ^ 4 * (vp ^ 2 - v ^ 2) < k ^ 4) : vp ^ 2 * k ^ 2 < v ^ 2 * k ^ 2 + k ^ 6 / L ^ 4 := by
  have hL4 : 0 < L ^ 4 := by positivity
  have hk2 : 0 < k ^ 2 := by positivity
  have e : k ^ 6 / L ^ 4 = k ^ 2 * (k ^ 4 / L ^ 4) := by ring
  have h2 : vp ^ 2 - v ^ 2 < k ^ 4 / L ^ 4 := by rw [lt_div_iff₀ hL4]; linarith
  rw [e]
  nlinarith [mul_lt_mul_of_pos_left h2 hk2]

theorem survive_iff_kc (S G p kc P : ℝ) (hS : 0 < S) (hG : 0 < G) (hp : 0 < p) (hk : 0 < kc) (hP : 0 < P) :
    P ≤ 2 / (S * G * p * kc ^ 2) ↔ kc ^ 2 ≤ 2 / (S * G * p * P) := by
  have h1 : 0 < S * G * p * kc ^ 2 := by positivity
  have h2 : 0 < S * G * p * P := by positivity
  rw [le_div_iff₀ h1, le_div_iff₀ h2]
  constructor <;> intro h <;> nlinarith

theorem dloss_antitone_kc (S G p kc kc' : ℝ) (hS : 0 < S) (hG : 0 < G) (hp : 0 < p) (hk : 0 < kc)
    (h : kc ≤ kc') : 2 / (S * G * p * kc' ^ 2) ≤ 2 / (S * G * p * kc ^ 2) := by
  have h0 : 0 < S * G * p := by positivity
  have hk2 : kc ^ 2 ≤ kc' ^ 2 := by nlinarith
  apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
  nlinarith [mul_le_mul_of_nonneg_left hk2 h0.le]

theorem slow_heavy_trap (A vp : ℝ) (_hA : 0 < A) (hvp : 0 < vp) :
    ∃ K : ℝ, ∀ k : ℝ, K < k → A / k ^ 3 < vp := by
  refine ⟨max 1 (A / vp), fun k hk => ?_⟩
  have hk1 : 1 < k := lt_of_le_of_lt (le_max_left _ _) hk
  have hkA : A / vp < k := lt_of_le_of_lt (le_max_right _ _) hk
  have hk0 : 0 < k := by linarith
  have hk3 : k ≤ k ^ 3 := by nlinarith [mul_pos hk0 hk0, mul_le_mul_of_nonneg_left hk1.le (mul_pos hk0 hk0).le]
  have : A < vp * k := by rwa [div_lt_iff₀ hvp, mul_comm] at hkA
  rw [div_lt_iff₀ (by positivity)]
  nlinarith

#print axioms crossover_speed
#print axioms crossover_le
#print axioms above_crossover_fast
#print axioms survive_iff_kc
#print axioms dloss_antitone_kc
#print axioms slow_heavy_trap
