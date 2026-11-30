/-
NEON08 certificate. Lane: is there ANY dropping stiffness key healthy on dust-filled backgrounds?
Folder neon_push/work/NEON08_all_keys_health. Written 2026-11-30 with the lane, by Claude (Opus) as a follow-up to
NEON07; not Neon's work. It certifies the steps of theorem T1 and the algebra the lane uses; not the physics, and no
number, label or verdict.
  f_m_form: with m = u^-2, psi' = chi u, NEON07's Kc_pp(key) on a dust-filled background equals
     f = chi^2 + n (3 chi u' - u chi') + n^2 (3 u'^2 - u u'').
  n2_coeff: the n^2 coefficient is m''/(2 m^2) (psi-free).
  f_total: f = (chi + 2 n u')^2 - [n (u' chi + u chi') + n^2 (u'^2 + u u'')]  (the constant-n total derivative).
  quad_lead_nonpos: alpha n^2 + beta n + gamma < F for every n >= 0 forces alpha <= 0.
  health_all_n_forces_m2_nonpos: health at every density at a point forces m'' <= 0 there, whatever psi is.
  T1_concave: m'' <= 0 on the interior of [a, e] (with the regularity Mathlib needs) makes m concave on [a, e].
  chord_bound: m concave on [a, e], m(e) > 0, a < g < e give m(g) > m(a) (e - g)/(e - a).
  T1: the three together: health at every n >= 0 on [a, e] gives m(g) > m(a) (e - g)/(e - a).
  T1_no_lift: if mu_lift^2 <= m(a) (e - g)/(e - a) then mu_eff(g)^2 = m(g) > mu_lift^2.
  bbn_key_healthy: the BBN-constant key with chi = 0.9 sqrt(F') has f = 0.81 F' < F' (F' > 0).
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

open Set

theorem f_m_form (u u1 u2 chi chi1 n : ℝ) (hu : u ≠ 0) :
    (6 * u1 ^ 2 / u ^ 4 - 2 * u2 / u ^ 3) * (n / (1 / u ^ 2)) ^ 2 / 2
      - 2 * (-2 * u1 / u ^ 3) * (n / (1 / u ^ 2)) * (chi * u)
      - (1 / u ^ 2) * (n / (1 / u ^ 2)) * (chi1 * u + chi * u1)
      + (1 / u ^ 2) * (chi * u) ^ 2
      = chi ^ 2 + n * (3 * chi * u1 - u * chi1) + n ^ 2 * (3 * u1 ^ 2 - u * u2) := by
  field_simp
  ring

theorem n2_coeff (u u1 u2 : ℝ) (hu : u ≠ 0) :
    (6 * u1 ^ 2 / u ^ 4 - 2 * u2 / u ^ 3) / (2 * (1 / u ^ 2) ^ 2) = 3 * u1 ^ 2 - u * u2 := by
  field_simp
  ring

theorem f_total (u u1 u2 chi chi1 n : ℝ) :
    (chi + 2 * n * u1) ^ 2 - (n * (u1 * chi + u * chi1) + n ^ 2 * (u1 ^ 2 + u * u2))
      = chi ^ 2 + n * (3 * chi * u1 - u * chi1) + n ^ 2 * (3 * u1 ^ 2 - u * u2) := by
  ring

theorem quad_lead_nonpos (α β γ F : ℝ) (h : ∀ n : ℝ, 0 ≤ n → α * n ^ 2 + β * n + γ < F) : α ≤ 0 := by
  by_contra hα
  rw [not_le] at hα
  set B : ℝ := |β| + |γ| + |F| + 1 with hB
  have hB1 : 1 ≤ B := by
    have := abs_nonneg β; have := abs_nonneg γ; have := abs_nonneg F; linarith
  set N : ℝ := B / α + 1 with hN
  have hN1 : 1 ≤ N := by
    have : 0 ≤ B / α := div_nonneg (by linarith) hα.le
    linarith
  have hαN : α * N = B + α := by
    rw [hN, mul_add, mul_div_cancel₀ B (ne_of_gt hα), mul_one]
  have key : α * N ^ 2 = (B + α) * N := by rw [sq, ← mul_assoc, hαN]
  have h1 := h N (by linarith)
  have hb : 0 ≤ (|β| + β) * N := mul_nonneg (by have := neg_abs_le β; linarith) (by linarith)
  have hc : (|γ| + |F| + 1) * 1 ≤ (|γ| + |F| + 1 + α) * N := by
    have h0 : 0 ≤ |γ| + |F| + 1 := by have := abs_nonneg γ; have := abs_nonneg F; linarith
    nlinarith
  have hg : 0 ≤ |γ| + γ := by have := neg_abs_le γ; linarith
  have hF : F ≤ |F| := le_abs_self F
  have expand : α * N ^ 2 + β * N + γ = (|β| + β) * N + (|γ| + |F| + 1 + α) * N + γ := by
    rw [key, hB]; ring
  linarith

theorem health_all_n_forces_m2_nonpos (m m2 β γ F : ℝ) (hm : 0 < m)
    (h : ∀ n : ℝ, 0 ≤ n → m2 / (2 * m ^ 2) * n ^ 2 + β * n + γ < F) : m2 ≤ 0 := by
  have hα := quad_lead_nonpos (m2 / (2 * m ^ 2)) β γ F h
  by_contra hpos
  rw [not_le] at hpos
  have : 0 < m2 / (2 * m ^ 2) := div_pos hpos (by positivity)
  linarith

theorem T1_concave (m : ℝ → ℝ) (a e : ℝ) (hc : ContinuousOn m (Icc a e))
    (hd : DifferentiableOn ℝ m (interior (Icc a e))) (hd2 : DifferentiableOn ℝ (deriv m) (interior (Icc a e)))
    (h2 : ∀ x ∈ interior (Icc a e), deriv^[2] m x ≤ 0) : ConcaveOn ℝ (Icc a e) m :=
  concaveOn_of_deriv2_nonpos (convex_Icc a e) hc hd hd2 h2

theorem chord_bound (m : ℝ → ℝ) (a g e : ℝ) (hag : a < g) (hge : g < e)
    (hconc : ConcaveOn ℝ (Icc a e) m) (hpos : 0 < m e) : m a * ((e - g) / (e - a)) < m g := by
  have hea : 0 < e - a := by linarith
  set wa : ℝ := (e - g) / (e - a) with hwa
  set wb : ℝ := (g - a) / (e - a) with hwb
  have hwa0 : 0 ≤ wa := div_nonneg (by linarith) hea.le
  have hwb0 : 0 < wb := div_pos (by linarith) hea
  have hsum : wa + wb = 1 := by rw [hwa, hwb, ← add_div]; field_simp; ring
  have hpt : wa • a + wb • e = g := by
    simp only [smul_eq_mul]; rw [hwa, hwb]; field_simp; ring
  have hineq := hconc.2 (left_mem_Icc.mpr (by linarith)) (right_mem_Icc.mpr (by linarith)) hwa0 hwb0.le hsum
  rw [hpt] at hineq
  simp only [smul_eq_mul] at hineq
  have : 0 < wb * m e := mul_pos hwb0 hpos
  linarith

theorem T1 (m : ℝ → ℝ) (β γ F : ℝ → ℝ) (a g e : ℝ) (hag : a < g) (hge : g < e)
    (hc : ContinuousOn m (Icc a e)) (hd : DifferentiableOn ℝ m (interior (Icc a e)))
    (hd2 : DifferentiableOn ℝ (deriv m) (interior (Icc a e)))
    (hm : ∀ x ∈ interior (Icc a e), 0 < m x) (hpos : 0 < m e)
    (health : ∀ x ∈ interior (Icc a e), ∀ n : ℝ, 0 ≤ n →
      deriv^[2] m x / (2 * m x ^ 2) * n ^ 2 + β x * n + γ x < F x) :
    m a * ((e - g) / (e - a)) < m g := by
  have h2 : ∀ x ∈ interior (Icc a e), deriv^[2] m x ≤ 0 := fun x hx =>
    health_all_n_forces_m2_nonpos (m x) (deriv^[2] m x) (β x) (γ x) (F x) (hm x hx) (health x hx)
  exact chord_bound m a g e hag hge (T1_concave m a e hc hd hd2 h2) hpos

theorem T1_no_lift (mK2 mg ratio mulift2 : ℝ) (hbound : mK2 * ratio < mg) (hlift : mulift2 ≤ mK2 * ratio) :
    mulift2 < mg := by linarith

theorem bbn_key_healthy (F : ℝ) (hF : 0 < F) : (81 / 100 : ℝ) * F < F := by linarith
