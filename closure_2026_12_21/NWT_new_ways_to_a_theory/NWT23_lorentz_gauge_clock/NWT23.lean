import Mathlib

/-!
# NWT23: the exact parts

Lean certifies that the conclusions follow from the premises, not the premises. The premises (action, `g = η Dφ Dφ`, field equations)
are read from arXiv:1807.01100, 2306.00963, 2507.00968. `p0..p3` are the components of `φ^a`; `e^a = Dφ^a` is the coframe.
From `τ² = -φ_a φ^a`: `dτ = (φ⁰ e⁰ - φ¹ e¹ - φ² e² - φ³ e³)/τ`, whose frame components enter `clock_rate_one`.
-/

namespace NWT23

/-- The clock's rate is fixed: `g⁻¹(dτ,dτ) = -1` for every configuration, so `Q = 1` identically. -/
theorem clock_rate_one (p0 p1 p2 p3 τ : ℝ) (hτ : 0 < τ) (h : τ ^ 2 = p0 ^ 2 - p1 ^ 2 - p2 ^ 2 - p3 ^ 2) :
    -(p0 / τ) ^ 2 + (-p1 / τ) ^ 2 + (-p2 / τ) ^ 2 + (-p3 / τ) ^ 2 = -1 := by
  have : τ ≠ 0 := hτ.ne'
  field_simp
  nlinarith

/-- `H` is the Hessian of the clock (symmetric), `u` the raised gradient. Constant norm (`H u = 0`) makes the clock's
observers fall freely (`u H = 0`): no acceleration, `Y = 0`. -/
theorem clock_falls_freely (H : Fin 4 → Fin 4 → ℝ) (u : Fin 4 → ℝ) (hs : ∀ m n, H m n = H n m)
    (hn : ∀ m, ∑ n, H m n * u n = 0) : ∀ n, ∑ m, u m * H m n = 0 := by
  intro n
  rw [← hn n]
  exact Finset.sum_congr rfl fun m _ => by rw [hs m n, mul_comm]

/-- The law's extra pull, `g - g²/(a₀+g)`, differs between any two different fields. -/
theorem extra_pull_varies (a0 g1 g2 : ℝ) (ha : 0 < a0) (h1 : 0 < g1) (h12 : g1 < g2) :
    g1 - g1 ^ 2 / (a0 + g1) < g2 - g2 ^ 2 / (a0 + g2) := by
  have e : ∀ g : ℝ, 0 < g → g - g ^ 2 / (a0 + g) = a0 * g / (a0 + g) := fun g hg => by
    have : a0 + g ≠ 0 := by positivity
    field_simp
    ring
  have h2 : 0 < g2 := h1.trans h12
  rw [e g1 h1, e g2 h2, div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos ha ha, mul_pos (mul_pos ha ha) (sub_pos.2 h12)]

/-- So no function `S` of the clock's rate and acceleration gives the law when these are `1` and `0` everywhere. -/
theorem no_clock_function_gives_law (S : ℝ → ℝ → ℝ) (a0 : ℝ) (ha : 0 < a0) (Q Y : ℝ → ℝ) (hQ : ∀ g, Q g = 1) (hY : ∀ g, Y g = 0) :
    ¬ ∀ g, 0 < g → S (Q g) (Y g) = g - g ^ 2 / (a0 + g) := by
  intro h
  have h1 := h 1 one_pos
  have h2 := h 2 two_pos
  have := extra_pull_varies a0 1 2 ha one_pos one_lt_two
  rw [hQ, hY] at h1 h2
  linarith

/-- Form B's clock at fixed charge `n`: `Q = 1 + n/(2μ²)`, squared sound speed `(Q-1)/Q`. It is positive at every stiffness ... -/
theorem formB_sound_pos (n μ : ℝ) (hn : 0 < n) (hμ : 0 < μ) : 0 < (n / (2 * μ ^ 2)) / (1 + n / (2 * μ ^ 2)) := by
  positivity

/-- ... and falls below any bound as the stiffness grows: the geometric leftover is the infinitely stiff limit. -/
theorem formB_sound_limit (n ε : ℝ) (hn : 0 < n) (hε : 0 < ε) :
    ∀ μ : ℝ, 0 < μ → n / (2 * ε) < μ ^ 2 → (n / (2 * μ ^ 2)) / (1 + n / (2 * μ ^ 2)) < ε := by
  intro μ hμ h
  have hx : 0 < n / (2 * μ ^ 2) := by positivity
  have hx2 : n / (2 * μ ^ 2) < ε := by
    rw [div_lt_iff₀ (by positivity)] at h ⊢
    linarith
  calc (n / (2 * μ ^ 2)) / (1 + n / (2 * μ ^ 2)) ≤ n / (2 * μ ^ 2) := div_le_self hx.le (by linarith)
    _ < ε := hx2

/-- The clock's first integral `(3/2) a a'² = m + M`: the leftover `M` adds to ordinary dust `m`, both as `a⁻³`. -/
theorem leftover_is_dust (a v m M : ℝ) (ha : 0 < a) (h : 3 / 2 * a * v ^ 2 = m + M) :
    3 * (v / a) ^ 2 = 2 * (m + M) / a ^ 3 := by
  rw [← h]
  field_simp

/-- With both hands of the curvature, `c_T = γ c` and `β/α = 1 - γ²`: the wave speed bounds the left-handed part. -/
theorem left_hand_is_wave_speed (p n : ℝ) (h1 : p + n ≠ 0) (h2 : p - n ≠ 0) :
    (-(4 * p * n) / (p + n)) / ((p - n) ^ 2 / (p + n)) = 1 - ((p + n) / (p - n)) ^ 2 := by
  field_simp
  ring

end NWT23

#print axioms NWT23.clock_rate_one
#print axioms NWT23.clock_falls_freely
#print axioms NWT23.no_clock_function_gives_law
#print axioms NWT23.formB_sound_limit
#print axioms NWT23.leftover_is_dust
#print axioms NWT23.left_hand_is_wave_speed
