/-
REB1: Lean statements for the algebra of lane REB1_rge1_gas_lanes_row41
(closure_2026_11_30/REB1_rge1_gas_lanes_row41: reb1_gas.py, reb1_exr2.py, reb1_euclid.py, reb1_euc13.py,
reb1_collect.py, CRITERIA.md, AMENDMENTS.md). They certify the algebra the lane's rules use, not the physics, and no
number or label of the lane beyond the arithmetic of the printed margins (numbers rounded against the word).
TEST lane; adopts nothing.

  memb_nested        : the membership variants nest, S ⊆ P ⊆ F (fast iff a ∧ b, a, a ∨ b).
  s_identity         : at the stars' own mass the boost factor is 1, so s_boost = s_model (KA-M).
  s_monotone         : s_boost = s0 x^(1/3) is at least s0 when the form's baryon mass is at least the stars' (x ≥ 1).
  pressure_monotone  : the hydrostatic sum Σ ρ_i g_i w_i (ρ, w ≥ 0) does not fall when the field rises at every node,
                       and not rise when it falls (the adopted field term enters the pressure this way).
  fam_word_excl      : EXCLUDED (meas + 2σ < p, p ≥ 3σ) and ALLOWED (meas + 2σ ≥ p) exclude each other, and EXCLUDED
                       at p1 stays EXCLUDED at every p2 ≥ p1.
  no_power_down      : NO POWER (p < 3σ) at p1 stays NO POWER at every p2 ≤ p1.
  ratio_corrected    : c (a / l) = a (c / l) for l ≠ 0 (the ratio-corrected prediction of A2).
  g8_factor_bounds   : the ratio r lies in [1 - 2q, 1 + 2q] and so its square law lies in [(1 - 2q)^2, (1 + 2q)^2]
                       when 0 ≤ q < 1/2 and r ≥ 0 lies between them.
  margins_y_partA    : Compton-y, adopted layout (membership EUC20), m <= 3.8251, 1.4710 <= s <= 1.4711 (1e-6 arcmin^2):
                       every B30 / B100 least prediction (ESZ1 32.13, 137.5, 28.66, 118.8; EUC21 18.82, 80.23, 16.55,
                       68.69) exceeds m + 2s and 3s (EXCLUDED); every G2 one (1.8657, 1.7535, 1.0987, 1.0077) is below
                       3s (NO POWER): ONLY A CUSP IS LEFT on both lanes and footings.
  margins_y_partC    : membership P: ESZ1 canonical B30 3.6351 < 3s (NO POWER), B100 4.7236 to 4.7238 between 3s and
                       m + 2s (ALLOWED); ESZ1 alt B30 4.6608 to 4.6610 ALLOWED; EUC21 B30 / B100 2.4773, 3.0721 /
                       3.2727, 3.7246 below 3s (NO POWER): HOT GAS NOT EXCLUDED and NO VERDICT. Bracket S: every B30 /
                       B100 (24.36, 82.47, 25.20, 92.00, 13.44, 41.81, 13.24, 42.44) EXCLUDED (the flip that makes
                       Part C FRAGILE).
  margins_xray       : EXR1 A1 (m <= 4.1868, s <= 0.8524; 1e-15): 131.9, 114.5, 108.1, 110.5 exceed m + 2s and 3s;
                       EXR2 A1 (m <= 2.4850, s <= 2.2305): Z = 0 predictions 23.78, 20.69, 19.28, 20.08 exceed m + 2s and
                       3s (CUSP EXCLUDED).
  margins_g8         : RGE1's G8 factors hold the re-run ratios: y 0.817 to 0.941 and X-ray 0.915 to 0.944 lie in
                       [1 - 2q, 1 + 2q] and [(1 - 2q)^2, (1 + 2q)^2] at q = 0.183 (canonical) and 0.143 (alt).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace REB1

theorem memb_nested (a b : Bool) : ((a && b) = true → a = true) ∧ (a = true → (a || b) = true) := by
  constructor
  · intro h; simp_all
  · intro h; simp [h]

theorem s_identity (s0 : ℝ) : s0 * (1 : ℝ) ^ ((1 : ℝ) / 3) = s0 := by
  rw [Real.one_rpow, mul_one]

theorem s_monotone (s0 x : ℝ) (hs : 0 ≤ s0) (hx : 1 ≤ x) : s0 ≤ s0 * x ^ ((1 : ℝ) / 3) := by
  have h1 : (1 : ℝ) ≤ x ^ ((1 : ℝ) / 3) := Real.one_le_rpow hx (by norm_num)
  nlinarith

theorem pressure_monotone {n : ℕ} (rho w g1 g2 : Fin n → ℝ) (hr : ∀ i, 0 ≤ rho i) (hw : ∀ i, 0 ≤ w i)
    (hg : ∀ i, g1 i ≤ g2 i) : ∑ i, rho i * g1 i * w i ≤ ∑ i, rho i * g2 i * w i := by
  apply Finset.sum_le_sum
  intro i _
  have := mul_le_mul_of_nonneg_left (hg i) (hr i)
  exact mul_le_mul_of_nonneg_right this (hw i)

theorem fam_word_excl (meas sig p1 p2 : ℝ) (hx : meas + 2 * sig < p1) (h12 : p1 ≤ p2) (hp : 3 * sig ≤ p1) :
    ¬ (p1 ≤ meas + 2 * sig) ∧ meas + 2 * sig < p2 ∧ 3 * sig ≤ p2 := by
  refine ⟨by linarith, by linarith, by linarith⟩

theorem no_power_down (sig p1 p2 : ℝ) (h : p1 < 3 * sig) (h21 : p2 ≤ p1) : p2 < 3 * sig := by linarith

theorem ratio_corrected (a c l : ℝ) (hl : l ≠ 0) : c * (a / l) = a * (c / l) := by
  field_simp

theorem g8_factor_bounds (q r : ℝ) (hq : q < 1 / 2) (hlo : 1 - 2 * q ≤ r) (hhi : r ≤ 1 + 2 * q) :
    (1 - 2 * q) ^ 2 ≤ r ^ 2 ∧ r ^ 2 ≤ (1 + 2 * q) ^ 2 := by
  have h0 : 0 ≤ 1 - 2 * q := by linarith
  constructor
  · exact pow_le_pow_left₀ h0 hlo 2
  · exact pow_le_pow_left₀ (by linarith) hhi 2


theorem margins_y_partA (m s : ℝ) (hm : m ≤ 3.8251) (hs1 : 1.4710 ≤ s) (hs2 : s ≤ 1.4711) :
    (∀ p ∈ ({32.13, 137.5, 28.66, 118.8, 18.82, 80.23, 16.55, 68.69} : Finset ℝ), m + 2 * s < p ∧ 3 * s ≤ p) ∧
    (∀ p ∈ ({1.8657, 1.7535, 1.0987, 1.0077} : Finset ℝ), p < 3 * s) := by
  constructor
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h | h | h | h | h <;> subst h <;> constructor <;> linarith
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h <;> subst h <;> linarith

theorem margins_y_partC (m s : ℝ) (hm1 : 3.8250 ≤ m) (hm : m ≤ 3.8251) (hs1 : 1.4710 ≤ s) (hs2 : s ≤ 1.4711) :
    (3.6351 < 3 * s) ∧ (3 * s ≤ 4.7236 ∧ 4.7238 ≤ m + 2 * s) ∧ (3 * s ≤ 4.6608 ∧ 4.6610 ≤ m + 2 * s) ∧
    (∀ p ∈ ({2.4773, 3.0721, 3.2727, 3.7246} : Finset ℝ), p < 3 * s) ∧
    (∀ p ∈ ({24.36, 82.47, 25.20, 92.00, 13.44, 41.81, 13.24, 42.44} : Finset ℝ), m + 2 * s < p ∧ 3 * s ≤ p) := by
  refine ⟨by linarith, ⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩, ?_, ?_⟩
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h <;> subst h <;> linarith
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h | h | h | h | h <;> subst h <;> constructor <;> linarith

theorem margins_xray (m1 s1 m2 s2 : ℝ) (h1 : m1 ≤ 4.1868) (h2 : s1 ≤ 0.8524) (h3 : m2 ≤ 2.4850) (h4 : s2 ≤ 2.2305)
    (h5 : 0 ≤ s1) (h6 : 0 ≤ s2) :
    (∀ p ∈ ({131.9, 114.5, 108.1, 110.5} : Finset ℝ), m1 + 2 * s1 < p ∧ 3 * s1 ≤ p) ∧
    (∀ p ∈ ({23.78, 20.69, 19.28, 20.08} : Finset ℝ), m2 + 2 * s2 < p ∧ 3 * s2 ≤ p) := by
  constructor
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h <;> subst h <;> constructor <;> linarith
  · intro p hp; simp only [Finset.mem_insert, Finset.mem_singleton] at hp
    rcases hp with h | h | h | h <;> subst h <;> constructor <;> linarith

theorem margins_g8 :
    (1 - 2 * (0.183 : ℝ) ≤ 0.817 ∧ (0.941 : ℝ) ≤ 1 + 2 * 0.183 ∧ (1 - 2 * (0.183 : ℝ)) ^ 2 ≤ 0.915 ∧ (0.944 : ℝ) ≤ (1 + 2 * 0.183) ^ 2) ∧
    (1 - 2 * (0.143 : ℝ) ≤ 0.836 ∧ (0.941 : ℝ) ≤ 1 + 2 * 0.143 ∧ (1 - 2 * (0.143 : ℝ)) ^ 2 ≤ 0.927 ∧ (0.944 : ℝ) ≤ (1 + 2 * 0.143) ^ 2) := by
  norm_num

end REB1
