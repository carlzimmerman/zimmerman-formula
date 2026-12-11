/-
DCS1 (FROZEN_CRITERIA.md section 2): the decoupled cold sector, algebra certified.
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
T1  window at mu_K = 0 holds on every box (DRV1 A13's condition mu_K^2 < mu pi^2 sum 1/L_i^2).
T1b for mu_K > 0 some cube violates it.
T2  the law's g -> g/2 + sqrt(g^2/4 + a0 g) is strictly increasing on [0, inf).
T3  deep lift: f((1+X) g) >= sqrt(1+X) sqrt(a0 g); f(g) <= g + sqrt(a0 g).
T4  dust: stiff fraction 0 <= 0.067 (BBN line), sound speed 0 <= 13 km/s (forest line).
T5  the held-clock source 2 k m v A vanishes at m = 0.
T6  dust share carried: rho0 / a^3 * a^3 = rho0.
-/
import Mathlib

namespace DCS1

open Real Finset

/-- DRV1 A13's box window condition. -/
def Window (μK μ : ℝ) {d : ℕ} (L : Fin d → ℝ) : Prop :=
  μK ^ 2 < μ * π ^ 2 * ∑ i, 1 / (L i) ^ 2

theorem window_open_muK_zero {d : ℕ} (hd : 0 < d) (μ : ℝ) (hμ : 0 < μ)
    (L : Fin d → ℝ) (hL : ∀ i, 0 < L i) : Window 0 μ L := by
  unfold Window
  have hs : 0 < ∑ i, 1 / (L i) ^ 2 := by
    have : Nonempty (Fin d) := ⟨⟨0, hd⟩⟩
    apply Finset.sum_pos
    · intro i _; have := hL i; positivity
    · exact Finset.univ_nonempty
  have : 0 < μ * π ^ 2 * ∑ i, 1 / (L i) ^ 2 := by positivity
  simpa using this

theorem window_closes_muK_pos {d : ℕ} (μK μ : ℝ) (hK : 0 < μK) (hμ : 0 < μ) :
    ∃ L : ℝ, 0 < L ∧ ¬ Window μK μ (fun _ : Fin d => L) := by
  -- take L^2 = (d + 1) μ π^2 / μK^2
  refine ⟨Real.sqrt ((d + 1) * μ * π ^ 2 / μK ^ 2), ?_, ?_⟩
  · apply Real.sqrt_pos.mpr; positivity
  · unfold Window
    have hpos : 0 < (d + 1 : ℝ) * μ * π ^ 2 / μK ^ 2 := by positivity
    have hsq : (Real.sqrt ((d + 1) * μ * π ^ 2 / μK ^ 2)) ^ 2 = (d + 1) * μ * π ^ 2 / μK ^ 2 :=
      Real.sq_sqrt hpos.le
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hsq]
    rw [not_lt]
    have hK2 : 0 < μK ^ 2 := by positivity
    have hpi : 0 < π ^ 2 := by positivity
    rw [show μ * π ^ 2 * ((d : ℝ) * (1 / ((d + 1) * μ * π ^ 2 / μK ^ 2)))
        = μK ^ 2 * ((d : ℝ) / (d + 1)) by field_simp]
    have hd1 : (d : ℝ) / (d + 1) ≤ 1 := by
      exact (div_le_one (by positivity)).mpr (by linarith)
    nlinarith

/-- The record's algebraic law, as an acceleration map. -/
noncomputable def f (a0 g : ℝ) : ℝ := g / 2 + Real.sqrt (g ^ 2 / 4 + a0 * g)

theorem law_strict_mono (a0 : ℝ) (ha : 0 < a0) : StrictMonoOn (f a0) (Set.Ici 0) := by
  intro x hx y hy hxy
  simp only [Set.mem_Ici] at hx hy
  unfold f
  have h1 : x ^ 2 / 4 + a0 * x < y ^ 2 / 4 + a0 * y := by nlinarith
  have h2 : Real.sqrt (x ^ 2 / 4 + a0 * x) < Real.sqrt (y ^ 2 / 4 + a0 * y) :=
    Real.sqrt_lt_sqrt (by positivity) h1
  linarith

theorem f_ge_sqrt (a0 g : ℝ) (_ha : 0 ≤ a0) (hg : 0 ≤ g) : Real.sqrt (a0 * g) ≤ f a0 g := by
  unfold f
  have : Real.sqrt (a0 * g) ≤ Real.sqrt (g ^ 2 / 4 + a0 * g) :=
    Real.sqrt_le_sqrt (by nlinarith)
  linarith

theorem f_le (a0 g : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ g) : f a0 g ≤ g + Real.sqrt (a0 * g) := by
  unfold f
  have hsub : Real.sqrt (g ^ 2 / 4 + a0 * g) ≤ Real.sqrt (g ^ 2 / 4) + Real.sqrt (a0 * g) := by
    rw [Real.sqrt_le_left (by positivity)]
    have h4 : 0 ≤ Real.sqrt (g ^ 2 / 4) * Real.sqrt (a0 * g) := by positivity
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ g ^ 2 / 4 by positivity),
               Real.sq_sqrt (show (0:ℝ) ≤ a0 * g by positivity)]
  have hg2 : Real.sqrt (g ^ 2 / 4) = g / 2 := by
    rw [show g ^ 2 / 4 = (g / 2) ^ 2 by ring]; exact Real.sqrt_sq (by linarith)
  linarith

theorem deep_lift (a0 g X : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ g) (hX : 0 ≤ X) :
    Real.sqrt (1 + X) * Real.sqrt (a0 * g) ≤ f a0 ((1 + X) * g) := by
  have := f_ge_sqrt a0 ((1 + X) * g) ha (by positivity)
  calc Real.sqrt (1 + X) * Real.sqrt (a0 * g) = Real.sqrt ((1 + X) * (a0 * g)) :=
        (Real.sqrt_mul (by linarith) _).symm
    _ = Real.sqrt (a0 * ((1 + X) * g)) := by congr 1; ring
    _ ≤ _ := this

/-- Adding any positive dust field strictly raises the L-all prediction. -/
theorem dust_raises_Lall (a0 gb gd : ℝ) (ha : 0 < a0) (hb : 0 ≤ gb) (hd : 0 < gd) :
    f a0 gb < f a0 (gb + gd) :=
  law_strict_mono a0 ha (Set.mem_Ici.mpr hb) (Set.mem_Ici.mpr (by linarith)) (by linarith)

/-- ... and the L-bar prediction. -/
theorem dust_raises_Lbar (a0 gb gd : ℝ) (hd : 0 < gd) : f a0 gb < f a0 gb + gd := by linarith

/-- Dust: no pressure, so no stiff part and no sound speed. -/
def dustStiffFraction : ℝ := 0
def dustSoundSpeed_kms : ℝ := 0
theorem bbn_dust : dustStiffFraction ≤ 0.067 := by unfold dustStiffFraction; norm_num
theorem forest_dust : dustSoundSpeed_kms ≤ 13 := by unfold dustSoundSpeed_kms; norm_num

/-- HCK1's held-clock source (real amplitude) vanishes with the mass term. -/
theorem held_charge_zero (k v A : ℝ) : 2 * k * (0 : ℝ) * v * A = 0 := by ring

theorem dust_share_const (ρ0 a : ℝ) (ha : 0 < a) : ρ0 / a ^ 3 * a ^ 3 = ρ0 := by
  field_simp

end DCS1

#print axioms DCS1.window_open_muK_zero
#print axioms DCS1.window_closes_muK_pos
#print axioms DCS1.law_strict_mono
#print axioms DCS1.f_ge_sqrt
#print axioms DCS1.f_le
#print axioms DCS1.deep_lift
#print axioms DCS1.dust_raises_Lall
#print axioms DCS1.dust_raises_Lbar
#print axioms DCS1.bbn_dust
#print axioms DCS1.forest_dust
#print axioms DCS1.held_charge_zero
#print axioms DCS1.dust_share_const
