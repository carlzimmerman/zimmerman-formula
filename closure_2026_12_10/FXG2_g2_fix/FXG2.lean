/-
FXG2: a route for G2 (wide binaries). Lean certificate for the algebra.
Criteria: FROZEN_CRITERIA.md section 2 (Lean). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Compile from fable_independent_2026/lean_2026:  lake env lean ../../closure_2026_12_10/FXG2_g2_fix/FXG2.lean
The pooled wide-binary numbers are numerics (fxg2.py); this file certifies the algebraic statements around them.
-/
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

namespace FXG2

open Real

/-! ## C1a. P18H is neutral for a moving binary.
HCK1 D2: the K(Q) term sources h00 with m_K2 A_h00 and the holder with sigma / 2; P18H's holder has
sigma = -2 m_K2 A_h00 for every source velocity v (j = 0). Whatever velocity-dependent linear response kernel K(v)
carries that source to the binary's field, the added field is zero. -/

theorem p18h_neutral (m A σ : ℝ) (hσ : σ = -2 * m * A) (K : ℝ → ℝ) (v : ℝ) :
    K v * (m * A + σ / 2) = 0 := by
  subst hσ; ring

/-! ## C1b. No mu_K route to G2: below Mars's ceiling the literal static held-clock excess at a binary is tiny.
f(x) = cos x + x sin x - 1 is the fractional excess (HCK1 D3), x = mu_K r. Upper bound copied from HCK1
(`excess_upper`, same proof). -/

theorem excess_upper (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1 / 10) :
    Real.cos x + x * Real.sin x - 1 ≤ x ^ 2 / 2 := by
  have hx : |x| ≤ 1 := by rw [abs_of_nonneg h0]; linarith
  have hc := Real.cos_bound hx
  have hs := Real.sin_bound hx
  rw [abs_of_nonneg h0] at hc hs
  have hc' := (abs_le.mp hc).2
  have hs' := (abs_le.mp hs).2
  have hxs : x * Real.sin x ≤ x * (x - x ^ 3 / 6 + x ^ 5 / 100) :=
    mul_le_mul_of_nonneg_left (by linarith) h0
  have hx2 : x ^ 2 ≤ 1 / 100 := by nlinarith
  have hx6 : x ^ 6 ≤ x ^ 4 / 100 := by nlinarith [sq_nonneg x, pow_nonneg h0 4]
  nlinarith [sq_nonneg x, pow_nonneg h0 4, pow_nonneg h0 6]

noncomputable def Mpc : ℝ := 30857 * 10 ^ 18
noncomputable def AU : ℝ := 149597870700
noncomputable def muCeil : ℝ := 141 * 10 ^ 3 / Mpc          -- HCK1 `mars_passes_below_ceiling`
noncomputable def r30 : ℝ := 30 * 10 ^ 3 * AU                 -- outer edge of the binaries' band

lemma x_small (μ r : ℝ) (h0 : 0 ≤ μ) (hμ : μ ≤ muCeil) (hr0 : 0 ≤ r) (hr : r ≤ r30) :
    μ * r ≤ 21 / 1000 := by
  have h1 : μ * r ≤ muCeil * r := mul_le_mul_of_nonneg_right hμ hr0
  have hc : 0 ≤ muCeil := by unfold muCeil Mpc; norm_num
  have h2 : muCeil * r ≤ muCeil * r30 := mul_le_mul_of_nonneg_left hr hc
  have h3 : muCeil * r30 ≤ 21 / 1000 := by unfold muCeil r30 Mpc AU; norm_num
  linarith

/-- At any mu_K Mars allows and any separation up to 30 kAU, the held-clock boost is below 2.3e-4: far under
Arm A's band floor (gamma - 1 >= 0.1614 canonical, 0.1917 alt). -/
theorem binary_boost_cap (μ r : ℝ) (h0 : 0 ≤ μ) (hμ : μ ≤ muCeil) (hr0 : 0 ≤ r) (hr : r ≤ r30) :
    Real.cos (μ * r) + μ * r * Real.sin (μ * r) - 1 ≤ 23 / 100000 ∧
    (23 : ℝ) / 100000 < 1614 / 10000 ∧ (23 : ℝ) / 100000 < 1917 / 10000 := by
  have hx0 : 0 ≤ μ * r := mul_nonneg h0 hr0
  have hx := x_small μ r h0 hμ hr0 hr
  have he := excess_upper (μ * r) hx0 (by linarith)
  refine ⟨?_, by norm_num, by norm_num⟩
  have : (μ * r) ^ 2 ≤ (21 / 1000) ^ 2 := by nlinarith
  nlinarith

/-! ## C2. The switch at g* = a0 sends every class to the intended branch (both footings).
External fields as the grader passes them (mut1_core GE, GE_SUN, GE_WB) and the dwarfs' maximum from fxg2.out. -/

noncomputable def a0c : ℝ := 93603 / 10 ^ 15
noncomputable def a0a : ℝ := 11312 / 10 ^ 14
noncomputable def geSun : ℝ := 232 / 10 ^ 12
noncomputable def geWB : ℝ := 19 / 10 ^ 11
noncomputable def geP4c : ℝ := 6902 / 10 ^ 14       -- 6.9018e-11 rounded up
noncomputable def geP4a : ℝ := 7297 / 10 ^ 14       -- 7.2968e-11 rounded up
noncomputable def geSP : ℝ := 159 / 10 ^ 14         -- 1.5837e-12 rounded up (alt; canonical 1.3104e-12)
noncomputable def geDw : ℝ := 185 / 10 ^ 13          -- 1.8410e-11 (alt; canonical 1.7460e-11) rounded up: the 24 dwarfs' largest MW field (fxg2.out)

theorem branches_canonical :
    a0c ≤ geSun ∧ a0c ≤ geWB ∧ geP4c < a0c ∧ geSP < a0c ∧ geDw < a0c := by
  unfold a0c geSun geWB geP4c geSP geDw; norm_num

theorem branches_alt :
    a0a ≤ geSun ∧ a0a ≤ geWB ∧ geP4a < a0a ∧ geSP < a0a ∧ geDw < a0a := by
  unfold a0a geSun geWB geP4a geSP geDw; norm_num

/-! Step members screen the planets exactly: Saturn's 9.58 AU lies inside r_M(1 Msun) = sqrt(G Msun / a0) on both
footings (the larger alt a0 gives the smaller r_M), so S = 0 at every planet and the phantom there is exactly zero.
GM_sun >= 1.327e20 m^3 s^-2. -/
theorem planets_inside_rM (GM a0 r : ℝ) (hGM : 1327 * 10 ^ 17 ≤ GM) (ha : 0 < a0) (ha' : a0 ≤ a0a)
    (hr0 : 0 ≤ r) (hr : r ≤ 958 / 100 * AU) : r ^ 2 * a0 < GM := by
  have h1 : r ^ 2 ≤ (958 / 100 * AU) ^ 2 := by nlinarith
  have h2 : r ^ 2 * a0 ≤ (958 / 100 * AU) ^ 2 * a0a := by
    have := mul_le_mul h1 ha' ha.le (sq_nonneg _); linarith
  have h3 : (958 / 100 * AU) ^ 2 * a0a < 1327 * 10 ^ 17 := by unfold AU a0a; norm_num
  linarith

/-! ## C3. Any screen antitone in the tide T (V4K2's W(T) among them) cannot screen Pal 4 to Newton (S <= 0.02)
while leaving any binary pair at S > 0.02, because Pal 4's tide is below every binary's (ALT1's band edges,
canonical: Pal 4 T <= 10^-27.78 = 1.66e-28, binaries T >= 10^-26.83 = 1.479e-27 s^-2). -/

theorem antitone_exclusive (S : ℝ → ℝ) (hS : Antitone S) (Tp Tb : ℝ) (h : Tp ≤ Tb) :
    ¬ (S Tp ≤ 2 / 100 ∧ 2 / 100 < S Tb) := by
  rintro ⟨h1, h2⟩; have := hS h; linarith

theorem pal4_tide_below_binaries (Tp Tb : ℝ) (hp : Tp ≤ 166 / 10 ^ 30) (hb : 147 / 10 ^ 29 ≤ Tb) : Tp ≤ Tb := by
  have : (166 : ℝ) / 10 ^ 30 ≤ 147 / 10 ^ 29 := by norm_num
  linarith

/-- V4K2's gate W(T) = 1 / (1 + T / T_V^2) is antitone on T >= 0. -/
theorem W_antitone (TV : ℝ) (hTV : 0 < TV) :
    AntitoneOn (fun T : ℝ => 1 / (1 + T / TV ^ 2)) (Set.Ici 0) := by
  intro a ha b hb hab
  simp only [Set.mem_Ici] at ha hb
  have hT2 : 0 < TV ^ 2 := by positivity
  have hA : 0 < 1 + a / TV ^ 2 := by positivity
  apply one_div_le_one_div_of_le hA
  have : a / TV ^ 2 ≤ b / TV ^ 2 := div_le_div_of_nonneg_right hab hT2.le
  linarith

theorem W_exclusive (TV : ℝ) (hTV : 0 < TV) (Tp Tb : ℝ) (hp0 : 0 ≤ Tp)
    (hp : Tp ≤ 166 / 10 ^ 30) (hb : 147 / 10 ^ 29 ≤ Tb) :
    ¬ (1 / (1 + Tp / TV ^ 2) ≤ 2 / 100 ∧ 2 / 100 < 1 / (1 + Tb / TV ^ 2)) := by
  rintro ⟨h1, h2⟩
  have hpb := pal4_tide_below_binaries Tp Tb hp hb
  have := W_antitone TV hTV (Set.mem_Ici.mpr hp0) (Set.mem_Ici.mpr (le_trans hp0 hpb)) hpb
  simp only at this; linarith

end FXG2

#print axioms FXG2.p18h_neutral
#print axioms FXG2.excess_upper
#print axioms FXG2.x_small
#print axioms FXG2.binary_boost_cap
#print axioms FXG2.branches_canonical
#print axioms FXG2.branches_alt
#print axioms FXG2.planets_inside_rM
#print axioms FXG2.antitone_exclusive
#print axioms FXG2.pal4_tide_below_binaries
#print axioms FXG2.W_antitone
#print axioms FXG2.W_exclusive
