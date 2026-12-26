/-
CIRN_Normal: how often two satellites seem to move the same way, seen from a big galaxy that moves itself, when all three motions are drawn from the bell curve (paper CIRN, sections 1 and 5).
Certifies the mathematics only: no measurement, no simulated sky, no fit and no verdict. The 2024 authors' simple model has this form; their number for a motion of 0.27 is 52 per cent.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
import CIRN_Disc
open Real MeasureTheory Set ProbabilityTheory
open scoped RealInnerProductSpace
namespace CIRN
noncomputable section

section laws
variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
  [NormedAddCommGroup F] [InnerProductSpace ℝ F] [FiniteDimensional ℝ F] [MeasurableSpace F] [BorelSpace F]

/-- two numbers read off a vector: its parts along a and along b -/
def twoParts (a b : E) : E →L[ℝ] ℝ × ℝ := (innerSL ℝ a).prod (innerSL ℝ b)

omit [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
theorem norm_seen (a b : E) (L : StrongDual ℝ (ℝ × ℝ)) : ‖L.comp (twoParts a b)‖ ^ 2 = L (1, 0) ^ 2 * ‖a‖ ^ 2 + 2 * L (1, 0) * L (0, 1) * ⟪a, b⟫ + L (0, 1) ^ 2 * ‖b‖ ^ 2 := by
  have e : L.comp (twoParts a b) = innerSL ℝ (L (1, 0) • a + L (0, 1) • b) := by
    ext g
    have : (⟪a, g⟫, ⟪b, g⟫) = ⟪a, g⟫ • ((1 : ℝ), (0 : ℝ)) + ⟪b, g⟫ • ((0 : ℝ), (1 : ℝ)) := by simp
    simp only [ContinuousLinearMap.comp_apply, twoParts, ContinuousLinearMap.prod_apply, innerSL_apply_apply]
    rw [this, map_add, map_smul, map_smul, inner_add_left, real_inner_smul_left, real_inner_smul_left, smul_eq_mul, smul_eq_mul]; ring
  rw [e, innerSL_apply_norm, ← real_inner_self_eq_norm_sq, inner_add_left, inner_add_right, inner_add_right, real_inner_smul_left, real_inner_smul_left, real_inner_smul_left, real_inner_smul_left,
    real_inner_smul_right, real_inner_smul_right, real_inner_smul_right, real_inner_smul_right, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm a b]
  ring

/-- For bell-curve numbers only the lengths of a and b and the angle between them count. -/
theorem same_law {a b : E} {c d : F} (h1 : ‖a‖ = ‖c‖) (h2 : ‖b‖ = ‖d‖) (h : ⟪a, b⟫ = ⟪c, d⟫) : (stdGaussian E).map (twoParts a b) = (stdGaussian F).map (twoParts c d) := by
  apply Measure.ext_of_charFunDual
  ext L
  rw [charFunDual_map, charFunDual_map, charFunDual_stdGaussian, charFunDual_stdGaussian]
  have k : ‖L.comp (twoParts a b)‖ ^ 2 = ‖L.comp (twoParts c d)‖ ^ 2 := by rw [norm_seen, norm_seen, h1, h2, h]
  rw [← Complex.ofReal_pow, ← Complex.ofReal_pow, k]
end laws

/-! ### In the plane: an average over all turns -/
theorem chance_measure {P : ℝ → Prop} (h : MeasurableSet {psi | P psi}) : (volume.restrict (Ioc 0 (2 * π))) {psi | P psi} = ENNReal.ofReal (2 * π * chance P) := by
  have two : (0 : ℝ) < 2 * π := by positivity
  unfold chance
  rw [mul_div_cancel₀ _ two.ne', intervalIntegral.integral_of_le two.le, integral_indicator h, setIntegral_const, smul_eq_mul, mul_one, ofReal_measureReal]

theorem inner_turned (a : ℂ) {z : ℂ} (psi : ℝ) : ⟪a, Circle.exp psi * z⟫ = ‖z‖ * side a (psi + z.arg) := by
  have h1 := Complex.norm_mul_cos_arg z; have h2 := Complex.norm_mul_sin_arg z
  rw [Complex.inner, Circle.coe_exp]
  simp only [Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
  unfold side
  rw [cos_add, sin_add, ← h1, ← h2]
  ring

theorem no_weight_at_zero : stdGaussian ℂ {0} = 0 := by
  rw [stdGaussian_eq_map_pi_orthonormalBasis Complex.orthonormalBasisOneI, Measure.map_apply (by fun_prop) (measurableSet_singleton 0)]
  refine measure_mono_null (t := {x : Fin 2 → ℝ | x 0 = 0}) ?_ ?_
  · intro x hx
    have : (∑ i, x i • Complex.orthonormalBasisOneI i) = 0 := hx
    have := congrArg Complex.re this
    simpa [Fin.sum_univ_two] using this
  · have : NullSingletonClass (gaussianReal 0 1) := nullSingletonClass_gaussianReal one_ne_zero
    exact Measure.pi_hyperplane (fun _ : Fin 2 => gaussianReal 0 1) 0 0

theorem normal_pair_plane {a b : ℂ} (ha : a ≠ 0) (hb : b ≠ 0) : stdGaussian ℂ {z | ⟪a, z⟫ * ⟪b, z⟫ < 0} = ENNReal.ofReal (InnerProductGeometry.angle a b / π) := by
  have hpi := pi_pos
  set A : Set ℂ := {z | ⟪a, z⟫ * ⟪b, z⟫ < 0} with hA
  have mA : MeasurableSet A := measurableSet_lt (by fun_prop) (by fun_prop)
  set M : Set (ℝ × ℂ) := {p | (Circle.exp p.1 : ℂ) * p.2 ∈ A} with hM
  have mM : MeasurableSet M := by
    refine measurableSet_preimage (f := fun p : ℝ × ℂ => (Circle.exp p.1 : ℂ) * p.2) ?_ mA
    have : Continuous fun p : ℝ × ℂ => (Circle.exp p.1 : ℂ) * p.2 := by fun_prop
    exact this.measurable
  have one : ((volume.restrict (Ioc 0 (2 * π))).prod (stdGaussian ℂ)) M = stdGaussian ℂ A * ENNReal.ofReal (2 * π) := by
    rw [Measure.prod_apply mM]
    have : ∀ psi : ℝ, stdGaussian ℂ (Prod.mk psi ⁻¹' M) = stdGaussian ℂ A := fun psi => by
      conv_rhs => rw [← stdGaussian_map (rotation (Circle.exp psi)), Measure.map_apply (by fun_prop) mA]
      rfl
    simp_rw [this]
    rw [lintegral_const, Measure.restrict_apply_univ, Real.volume_Ioc, sub_zero]
  have two : ((volume.restrict (Ioc 0 (2 * π))).prod (stdGaussian ℂ)) M = ENNReal.ofReal (2 * π * (InnerProductGeometry.angle a b / π)) := by
    rw [Measure.prod_apply_symm mM]
    have : ∀ᵐ z ∂(stdGaussian ℂ), (volume.restrict (Ioc 0 (2 * π))) ((fun psi => (psi, z)) ⁻¹' M) = ENNReal.ofReal (2 * π * (InnerProductGeometry.angle a b / π)) := by
      have nz : ∀ᵐ z ∂(stdGaussian ℂ), z ≠ 0 := by rw [ae_iff]; simpa using no_weight_at_zero
      filter_upwards [nz] with z hz
      have nz : 0 < ‖z‖ := norm_pos_iff.2 hz
      have e : (fun psi : ℝ => (psi, z)) ⁻¹' M = {psi | side a (psi + z.arg) * side b (psi + z.arg) < 0} := by
        ext psi
        change ⟪a, Circle.exp psi * z⟫ * ⟪b, Circle.exp psi * z⟫ < 0 ↔ side a (psi + z.arg) * side b (psi + z.arg) < 0
        rw [inner_turned, inner_turned, show ‖z‖ * side a (psi + z.arg) * (‖z‖ * side b (psi + z.arg)) = (‖z‖ * ‖z‖) * (side a (psi + z.arg) * side b (psi + z.arg)) by ring]
        exact neg_scale (by positivity)
      rw [e, chance_measure (measurableSet_lt (by unfold side; fun_prop) (by fun_prop)), ← turned_pair ha hb]
      congr 2
      exact (turn_shift (P := fun psi => side a psi * side b psi < 0) (fun t => by simp [side]) z.arg (fun s => Iff.rfl)).symm
    rw [lintegral_congr_ae this, lintegral_const, measure_univ, mul_one]
  have k : ENNReal.ofReal (2 * π) ≠ 0 := by rw [Ne, ENNReal.ofReal_eq_zero, not_le]; positivity
  rw [one, ENNReal.ofReal_mul (p := 2 * π) (by positivity), mul_comm] at two
  exact (ENNReal.mul_right_inj k ENNReal.ofReal_ne_top).1 two

/-! ### In space -/
/-- Two parts of a vector of bell-curve numbers, along any two directions, have different signs with the chance (angle between the directions)/pi. -/
theorem normal_pair {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] {a b : E} (ha : a ≠ 0) (hb : b ≠ 0) :
    stdGaussian E {g | ⟪a, g⟫ * ⟪b, g⟫ < 0} = ENNReal.ofReal (InnerProductGeometry.angle a b / π) := by
  set th := InnerProductGeometry.angle a b with hth
  set c : ℂ := (‖a‖ : ℂ) with cdef
  set d : ℂ := (‖b‖ : ℂ) * Complex.exp (th * Complex.I) with ddef
  have hc : ‖c‖ = ‖a‖ := by simp [cdef]
  have hd : ‖d‖ = ‖b‖ := by simp [ddef, Complex.norm_exp_ofReal_mul_I]
  have hi : ⟪a, b⟫ = ⟪c, d⟫ := by
    rw [← InnerProductGeometry.cos_angle_mul_norm_mul_norm a b, Complex.inner, cdef, ddef, ← hth]
    rw [Complex.conj_ofReal, Complex.re_mul_ofReal, Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
    ring
  have S : MeasurableSet {p : ℝ × ℝ | p.1 * p.2 < 0} := measurableSet_lt (by fun_prop) (by fun_prop)
  have e1 : stdGaussian E {g | ⟪a, g⟫ * ⟪b, g⟫ < 0} = (stdGaussian E).map (twoParts a b) {p | p.1 * p.2 < 0} := by rw [Measure.map_apply (by fun_prop) S]; rfl
  have e2 : stdGaussian ℂ {g | ⟪c, g⟫ * ⟪d, g⟫ < 0} = (stdGaussian ℂ).map (twoParts c d) {p | p.1 * p.2 < 0} := by rw [Measure.map_apply (by fun_prop) S]; rfl
  have c0 : c ≠ 0 := norm_ne_zero_iff.1 (by rw [hc]; exact norm_ne_zero_iff.2 ha)
  have d0 : d ≠ 0 := norm_ne_zero_iff.1 (by rw [hd]; exact norm_ne_zero_iff.2 hb)
  rw [e1, same_law hc.symm hd.symm hi, ← e2, normal_pair_plane c0 d0]
  congr 2
  rw [InnerProductGeometry.angle, hc, hd, ← hi]; rfl

/-- Three independent bell-curve numbers: g 0 and g 1 for the two satellites, g 2 for the big galaxy. If the satellites' speeds have the spread s and the big galaxy's own motion the spread f s, then the two satellites, seen from the big galaxy, move the same way in the share 1/2 + arcsin(f^2/(1+f^2))/pi of all cases. -/
theorem moving_galaxy {s : ℝ} (hs : 0 < s) (f : ℝ) : (Measure.pi fun _ : Fin 3 => gaussianReal 0 1).real {g | 0 < (s * g 0 - f * s * g 2) * (s * g 1 - f * s * g 2)} = 1 / 2 + arcsin (f ^ 2 / (1 + f ^ 2)) / π := by
  have hpi := pi_pos
  set a : EuclideanSpace ℝ (Fin 3) := WithLp.toLp 2 ![1, 0, -f] with adef
  set b : EuclideanSpace ℝ (Fin 3) := WithLp.toLp 2 ![0, -1, f] with bdef
  have ia : ∀ g : Fin 3 → ℝ, ⟪a, WithLp.toLp 2 g⟫ = g 0 - f * g 2 := fun g => by simp [adef, PiLp.inner_apply, Fin.sum_univ_three]; ring
  have ib : ∀ g : Fin 3 → ℝ, ⟪b, WithLp.toLp 2 g⟫ = -(g 1 - f * g 2) := fun g => by simp [bdef, PiLp.inner_apply, Fin.sum_univ_three]; ring
  have aa : ⟪a, a⟫ = 1 + f ^ 2 := by rw [show ⟪a, a⟫ = ⟪a, WithLp.toLp 2 ![1, 0, -f]⟫ from rfl, ia]; simp; ring
  have bb : ⟪b, b⟫ = 1 + f ^ 2 := by rw [show ⟪b, b⟫ = ⟪b, WithLp.toLp 2 ![0, -1, f]⟫ from rfl, ib]; simp; ring
  have ab : ⟪a, b⟫ = -f ^ 2 := by rw [show ⟪a, b⟫ = ⟪a, WithLp.toLp 2 ![0, -1, f]⟫ from rfl, ia]; simp; ring
  have pf : 0 < 1 + f ^ 2 := by positivity
  have a0 : a ≠ 0 := fun h => by rw [h, inner_zero_left] at aa; linarith
  have b0 : b ≠ 0 := fun h => by rw [h, inner_zero_left] at bb; linarith
  have nn : ‖a‖ * ‖b‖ = 1 + f ^ 2 := by
    rw [real_inner_self_eq_norm_sq] at aa bb
    have : ‖a‖ = ‖b‖ := by rw [← Real.sqrt_sq (norm_nonneg a), ← Real.sqrt_sq (norm_nonneg b), aa, bb]
    rw [this, ← sq, bb]
  have m : (Measure.pi fun _ : Fin 3 => gaussianReal 0 1) {g | 0 < (s * g 0 - f * s * g 2) * (s * g 1 - f * s * g 2)} = stdGaussian (EuclideanSpace ℝ (Fin 3)) {v | ⟪a, v⟫ * ⟪b, v⟫ < 0} := by
    rw [← map_pi_eq_stdGaussian, Measure.map_apply (by fun_prop) (measurableSet_lt (by fun_prop) (by fun_prop))]
    congr 1
    ext g
    change 0 < (s * g 0 - f * s * g 2) * (s * g 1 - f * s * g 2) ↔ ⟪a, WithLp.toLp 2 g⟫ * ⟪b, WithLp.toLp 2 g⟫ < 0
    rw [ia, ib, show (s * g 0 - f * s * g 2) * (s * g 1 - f * s * g 2) = (s * s) * ((g 0 - f * g 2) * (g 1 - f * g 2)) by ring, mul_neg, neg_lt_zero]
    exact mul_pos_iff_of_pos_left (by positivity)
  rw [measureReal_def, m, normal_pair a0 b0, ENNReal.toReal_ofReal (div_nonneg (InnerProductGeometry.angle_nonneg a b) hpi.le), InnerProductGeometry.angle, nn, ab, neg_div, arccos_neg, arccos]
  field_simp; ring

/-- "In a simple model a motion of 0.27 of the satellites' spread of speeds gives 52 per cent." -/
theorem moving_galaxy_27 : 0.5216 < 1 / 2 + arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) / π ∧ 1 / 2 + arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) / π < 0.5217 := by
  have p1 := pi_gt_d4; have p2 := pi_lt_d4; have hpi := pi_pos
  have lo : (0.0679 : ℝ) < arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) := by
    rw [lt_arcsin_iff_sin_lt ⟨by linarith, by linarith⟩ ⟨by norm_num, by norm_num⟩]
    exact lt_trans (sin_lt (by norm_num)) (by norm_num)
  have up : arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) < (0.0681 : ℝ) := by
    rw [arcsin_lt_iff_lt_sin ⟨by norm_num, by norm_num⟩ ⟨by linarith, by linarith⟩]
    exact lt_trans (by norm_num) (sin_gt_sub_cube (x := 0.0681) (by norm_num))
  constructor
  · have : 0.0216 < arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) / π := by rw [lt_div_iff₀ hpi]; nlinarith
    linarith
  · have : arcsin (0.27 ^ 2 / (1 + 0.27 ^ 2)) / π < 0.0217 := by rw [div_lt_iff₀ hpi]; nlinarith
    linarith

end
end CIRN
