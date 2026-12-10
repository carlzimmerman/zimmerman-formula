import Mathlib

/-!
# MCM1 — can one microscopic clock medium fix both kappa and L*? (closure_2026_12_10/MCM1_microscopic_clock_medium)

The counting and algebra behind the lane's words, over Mathlib's reals. Lengths in pc unless stated. Numbers are the
frozen ones printed by `mcm1_derive.py` (both footings; the tighter footing is used where one bound serves both).

* `no_class_compresses`: for the five classes C0-C4, free micro inputs are never fewer than the outputs fixed in
  their windows (the lane word NO COMPRESSION).
* `classical_cannot_reach`: an hbar-free length is L_H times kappa^n times an O(1) prefactor; with kappa in
  [0.30, 0.70], n <= 4 and prefactor >= 1/(4 pi)^2 it stays above 5e-5 L_H, while 25 pc needs 1.94e-9 L_H (C0).
* `c1_static_match`, `c1_dynamic_match`: the GP condensate's k^4/k^2 ratio matched to action (A)'s L*^2/2 gives
  L* = hbar/(m c_s) (static) or hbar/(sqrt 2 m c_s) (dynamic): one combination m c_s (C1, a trade).
* `c3_coherence`: lambda v^4 = Lambda^4 and m_r^2 = 4 lambda v^2 give 1/m_r = v/(2 Lambda^2) (C3).
* `c4_healing`: c_s^2 = rho^2/(4 Lambda^2 m^6) gives 1/(m c_s) = 2 Lambda m^2/rho (C4, Path A, quarantined).
* `c4b_kappa_out`: alpha = 1 gives kappa = sqrt(8 pi) > 0.70 (C4b).
* forced members outside the L* window (band [1/2, 2] carried): `c3a_above`, `c2b_lock_above`, `c3b_below`,
  `c4a_below`.
* `grammar_hits`: in the vev grammar s = p/q the window [0.7316, 0.7850] (both footings' union of the band-carried
  windows is wider; this is their intersection) holds 3/4 and 7/9 and not 5/7: landings exist, as the null expects.
-/

namespace MCM1

/-- a class: free micro inputs and outputs fixed inside their windows (counts from `mcm1_derive.py`). -/
structure Cls where
  inputs : Nat
  fixedInWindow : Nat

def classes : List Cls :=
  [⟨0, 0⟩,   -- C0: forced lengths Hubble-scale, kappa not produced
   ⟨1, 0⟩,   -- C1: m c_s traded for L*, no law
   ⟨1, 0⟩,   -- C2: stiffness length / lattice spacing traded, lock forces Gpc
   ⟨1, 0⟩,   -- C3: v traded, forced members break, grammar numerology
   ⟨2, 0⟩]   -- C4: alpha <-> kappa, m fixed by K_min gives micro lengths

def compresses (c : Cls) : Bool := decide (c.inputs < c.fixedInWindow)

theorem no_class_compresses : ∀ c ∈ classes, compresses c = false := by decide

theorem classical_cannot_reach (κ A : ℝ) (hk : 0.3 ≤ κ) (hA : 1 / (4 * Real.pi) ^ 2 ≤ A) :
    (1.942e-9 : ℝ) < A * κ ^ 4 := by
  have hpi : Real.pi < 3.15 := Real.pi_lt_d2
  have hpi0 : 0 < Real.pi := Real.pi_pos
  have h1 : (1 : ℝ) / 159 < 1 / (4 * Real.pi) ^ 2 := by
    rw [div_lt_div_iff₀ (by norm_num) (by positivity)]; nlinarith
  have hk4 : (0.3 : ℝ) ^ 4 ≤ κ ^ 4 := by
    apply pow_le_pow_left₀ (by norm_num) hk
  have hA0 : 0 < A := lt_of_lt_of_le (by positivity) hA
  have : (1 : ℝ) / 159 * 0.3 ^ 4 ≤ A * κ ^ 4 := by
    apply mul_le_mul (by linarith) hk4 (by norm_num) hA0.le
  norm_num at this ⊢; linarith

theorem c1_static_match (hb m cs : ℝ) (hm : 0 < m) (hc : 0 < cs) :
    (hb / (m * cs)) ^ 2 / 2 = hb ^ 2 / (2 * m ^ 2 * cs ^ 2) := by
  field_simp

theorem c1_dynamic_match (hb m cs : ℝ) (hm : 0 < m) (hc : 0 < cs) :
    (hb / (Real.sqrt 2 * m * cs)) ^ 2 / 2 = hb ^ 2 / (4 * m ^ 2 * cs ^ 2) := by
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs : 0 < Real.sqrt 2 := by positivity
  rw [div_pow, mul_pow, mul_pow, h2]; field_simp; ring

theorem c3_coherence (lam v Λ mr : ℝ) (hv : 0 < v) (hΛ : 0 < Λ) (hmr : 0 < mr)
    (hcond : lam * v ^ 4 = Λ ^ 4) (hmass : mr ^ 2 = 4 * lam * v ^ 2) : 1 / mr = v / (2 * Λ ^ 2) := by
  have hl : lam = Λ ^ 4 / v ^ 4 := by field_simp; linarith
  have hmr2 : mr ^ 2 = (2 * Λ ^ 2 / v) ^ 2 := by rw [hmass, hl]; field_simp; ring
  have hpos : 0 < 2 * Λ ^ 2 / v := by positivity
  have : mr = 2 * Λ ^ 2 / v := by
    have := (sq_eq_sq₀ hmr.le hpos.le).mp hmr2; exact this
  rw [this]; field_simp

theorem c4_healing (Λ m ρ cs : ℝ) (hΛ : 0 < Λ) (hm : 0 < m) (hρ : 0 < ρ) (hc : 0 < cs)
    (hcs : cs ^ 2 = ρ ^ 2 / (4 * Λ ^ 2 * m ^ 6)) : 1 / (m * cs) = 2 * Λ * m ^ 2 / ρ := by
  have hpos : 0 < ρ / (2 * Λ * m ^ 3) := by positivity
  have h2 : cs ^ 2 = (ρ / (2 * Λ * m ^ 3)) ^ 2 := by rw [hcs]; field_simp; ring
  have : cs = ρ / (2 * Λ * m ^ 3) := (sq_eq_sq₀ hc.le hpos.le).mp h2
  rw [this]; field_simp

theorem c4b_kappa_out : (0.70 : ℝ) < Real.sqrt (8 * Real.pi) := by
  have hpi : 3 < Real.pi := Real.pi_gt_three
  rw [Real.lt_sqrt (by norm_num)]; nlinarith

/-- C3a (v = M_Pl): 1.284e9 pc (alt, the smaller footing) x 1/2 is above the window top 270.5 pc. -/
theorem c3a_above : (270.5 : ℝ) < 1.284e9 * (1 / 2) := by norm_num
/-- C2b-lock (a0 = 2 pi G sigma / c^2): 1.024e9 pc (alt) x 1/2 above 270.5 pc. -/
theorem c2b_lock_above : (270.5 : ℝ) < 1.024e9 * (1 / 2) := by norm_num
/-- C3b (v = Lambda): 4.404e-5 m = 1.428e-21 pc (canonical, the larger footing) x 2 below 21.8 pc. -/
theorem c3b_below : (4.404e-5 / 3.0857e16 : ℝ) * 2 < 21.8 := by norm_num
/-- C4a (Path A): the largest healing length, 4.782 m (alt, cosmic cold mean), x 2 below 21.8 pc. -/
theorem c4a_below : (4.782 / 3.0857e16 : ℝ) * 2 < 21.8 := by norm_num

theorem grammar_hits :
    ((0.7316 : ℝ) ≤ 3 / 4 ∧ (3 / 4 : ℝ) ≤ 0.7850) ∧ ((0.7316 : ℝ) ≤ 7 / 9 ∧ (7 / 9 : ℝ) ≤ 0.7850) ∧
    ¬ ((0.7316 : ℝ) ≤ 5 / 7) := by
  norm_num

end MCM1
