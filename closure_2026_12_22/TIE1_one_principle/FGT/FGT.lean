import Mathlib
/-! # FGT: a body resists a pull only as far as it can keep count of it
`N` number of a body's quantum lengths along the pull, `th` = k T/hbar the rate of the vacuum's heat, `g` the pull, `b` ordinary matter's pull.
* `race`, `wave`: the size, the mass and hbar drop out of the kept share; `form_b`: the race version is the law g^2 = b (g + a0).
* `kappa_sq`: with the heat of the vacuum's horizon kappa^2 = 2/(3 pi), so kappa is not 1/2 (`not_half`).
* `size_free`: if every body shows the same a0, the count over a length d must be lost at the rate m a0 d/hbar, linear in the length and the mass.
* `own_count`, `own_count_wave`: bodies pulled at different strengths keep different shares, so they resist one and the same outside pull differently.
* `piece_length`: pieces of a medium at the edge, at the vacuum's heat, together no heavier than the dark energy, have quantum lengths of at least c/(3 pi H).
Lean certifies the algebra, not the premises, and nothing about pushes, the Sun or light. -/
open Real
noncomputable section
namespace FGT

def share (g a0 : ℝ) : ℝ := g / (g + a0)
def shareW (g a0 : ℝ) : ℝ := g / √(g ^ 2 + a0 ^ 2)

theorem race {N g c th : ℝ} (hN : 0 < N) (hg : 0 < g) (hc : 0 < c) (ht : 0 < th) :
    (N * g / c) / (N * g / c + N * th) = share g (c * th) := by
  unfold share; field_simp

theorem wave {N g c th : ℝ} (hN : 0 < N) (hc : 0 < c) :
    (N * g / c) / √((N * g / c) ^ 2 + (N * th) ^ 2) = shareW g (c * th) := by
  unfold shareW
  have h : (N * g / c) ^ 2 + (N * th) ^ 2 = (N / c) ^ 2 * (g ^ 2 + (c * th) ^ 2) := by field_simp
  rw [h, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
  have hk : N / c ≠ 0 := by positivity
  rw [show N * g / c = (N / c) * g by ring, mul_div_mul_left _ _ hk]

theorem form_b {g a0 b : ℝ} (hg : 0 < g) (ha : 0 < a0) : b = g * share g a0 ↔ g ^ 2 = b * (g + a0) := by
  have h : g + a0 ≠ 0 := by positivity
  unfold share; constructor
  · intro e; rw [e]; field_simp
  · intro e; field_simp; linarith

/-- `H^2 = 8 pi G rho/3`, `a0 = c H/(2 pi)`: the square of kappa -/
theorem kappa_sq {G rho c H a0 : ℝ} (hG : 0 < G) (hr : 0 < rho) (hc : 0 < c)
    (hH : H ^ 2 = 8 * π * G * rho / 3) (ha : a0 = c * (H / (2 * π))) : a0 ^ 2 / (c ^ 2 * (G * rho)) = 2 / (3 * π) := by
  have hp := Real.pi_pos
  have e : a0 ^ 2 = c ^ 2 * (H ^ 2) / (4 * π ^ 2) := by rw [ha]; field_simp; ring
  rw [e, hH]; field_simp; ring

theorem not_half : (2 : ℝ) / (3 * π) ≠ (1 / 2) ^ 2 := by
  have h3 := Real.pi_gt_three; have hp := Real.pi_pos
  intro h; rw [div_eq_iff (by positivity)] at h; nlinarith

/-- one a0 for every body fixes how forgetting grows with size and mass -/
theorem size_free {Γ : ℝ → ℝ → ℝ} {a0 hb : ℝ} (hb0 : 0 < hb) (ha : 0 < a0) (hΓ : ∀ m d, 0 < m → 0 < d → 0 < Γ m d)
    (h : ∀ m d g, 0 < m → 0 < d → 0 < g → (m * g * d / hb) / (m * g * d / hb + Γ m d) = share g a0) :
    ∀ m d, 0 < m → 0 < d → Γ m d = m * a0 * d / hb := by
  intro m d hm hd
  have e := h m d 1 hm hd one_pos
  have hG := hΓ m d hm hd
  have p : 0 < m * 1 * d / hb := by positivity
  unfold share at e
  rw [div_eq_div_iff (by positivity) (by positivity)] at e
  have e2 : m * 1 * d / hb * a0 = Γ m d := by linarith
  rw [← e2]; ring

theorem own_count {g₁ g₂ a0 : ℝ} (h1 : 0 < g₁) (h2 : 0 < g₂) (ha : 0 < a0) : share g₁ a0 = share g₂ a0 ↔ g₁ = g₂ := by
  unfold share; rw [div_eq_div_iff (by positivity) (by positivity)]
  constructor
  · intro e; have : a0 * (g₁ - g₂) = 0 := by linarith
    rcases mul_eq_zero.1 this with h | h
    · exact absurd h ha.ne'
    · linarith
  · rintro rfl; ring

theorem own_count_wave {g₁ g₂ a0 : ℝ} (h1 : 0 < g₁) (h2 : 0 < g₂) (ha : 0 < a0) : shareW g₁ a0 = shareW g₂ a0 ↔ g₁ = g₂ := by
  constructor
  · intro e
    have s : shareW g₁ a0 ^ 2 = shareW g₂ a0 ^ 2 := by rw [e]
    unfold shareW at s
    rw [div_pow, div_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity), div_eq_div_iff (by positivity) (by positivity)] at s
    have q : a0 ^ 2 * (g₁ ^ 2 - g₂ ^ 2) = 0 := by linarith
    have q2 : g₁ ^ 2 = g₂ ^ 2 := by
      rcases mul_eq_zero.1 q with h | h
      · exact absurd h (by positivity)
      · linarith
    exact (pow_left_inj₀ h1.le h2.le two_ne_zero).1 q2
  · rintro rfl; rfl

/-- a medium at MGE1's edge (`n k T = a0^2/(4 pi G)`), at the heat with `a0 = c k T/hbar = c H/(2 pi)`, not heavier than the dark energy -/
theorem piece_length {G rho c H a0 hb kT n m : ℝ} (hG : 0 < G) (hr : 0 < rho) (hc : 0 < c) (hH0 : 0 < H) (hb0 : 0 < hb) (hT : 0 < kT) (hm : 0 < m)
    (hH : H ^ 2 = 8 * π * G * rho / 3) (ha : a0 = c * kT / hb) (ha' : a0 = c * H / (2 * π)) (edge : n * kT = a0 ^ 2 / (4 * π * G)) (light : n * m ≤ rho) :
    c / (3 * π * H) ≤ hb / (m * c) := by
  have hp := Real.pi_pos
  have hrho : rho = 3 * H ^ 2 / (8 * π * G) := by rw [hH]; field_simp
  have hk : kT = hb * H / (2 * π) := by
    have : c * kT / hb = c * H / (2 * π) := by rw [← ha, ha']
    field_simp at this ⊢; linarith
  have hn : n = c ^ 2 * H / (8 * π ^ 2 * G * hb) := by
    have e : n = a0 ^ 2 / (4 * π * G) / kT := by rw [← edge]; field_simp
    rw [e, ha', hk]; field_simp; ring
  rw [hn, hrho, div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)] at light
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have key : 0 < 8 * π * G * H := by positivity
  have l2 : (8 * π * G * H) * (c * (m * c)) ≤ (8 * π * G * H) * (hb * (3 * π * H)) := by nlinarith [light]
  exact le_of_mul_le_mul_left l2 key

end FGT
#print axioms FGT.race
#print axioms FGT.wave
#print axioms FGT.form_b
#print axioms FGT.kappa_sq
#print axioms FGT.not_half
#print axioms FGT.size_free
#print axioms FGT.own_count
#print axioms FGT.own_count_wave
#print axioms FGT.piece_length
