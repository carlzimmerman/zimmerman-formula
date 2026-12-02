import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic

open Set
namespace EpochClock

/-- The dot product and the oriented scalar charge are independent projections. -/
theorem chargeIdentity (x y u v : ℝ) :
    (x*v-y*u)^2+(x*u+y*v)^2=(x^2+y^2)*(u^2+v^2) := by ring

/-- A lower bound on the perpendicular field component from a charge and energy cap. -/
theorem earlyCharge {q f v m e : ℝ} (hm : 0 < m) (hq : q*m=f*v)
    (hv : v^2 ≤ 2*e*m^2) : q^2 ≤ 2*e*f^2 := by
  have h := mul_le_mul_of_nonneg_left hv (sq_nonneg f)
  have he : q^2*m^2 = f^2*v^2 := by rw [← mul_pow, ← mul_pow, hq]
  apply (le_of_mul_le_mul_right (a := m^2) _ (sq_pos_of_pos hm))
  nlinarith only [h,he]

/-- The correction to the dust-like comoving energy is bounded by the oscillator energy. -/
theorem energyControlsVirial {E B s : ℝ} (hs : 0 ≤ s) (ht : s ≤ 1)
    (hB : |B| ≤ E) : (1-s)^2*E ≤ (1-s)*(E+s*B) ∧ (1-s)*(E+s*B) ≤ E := by
  have h1 := (abs_le.mp hB).1
  have h2 := (abs_le.mp hB).2
  have hE : 0 ≤ E := (abs_nonneg B).trans hB
  constructor
  · nlinarith [mul_nonneg (mul_nonneg hs (sub_nonneg.mpr ht)) (show 0 ≤ E+B by linarith)]
  · nlinarith [mul_nonneg (mul_nonneg hs (sub_nonneg.mpr ht)) (sub_nonneg.mpr h2), mul_nonneg (sq_nonneg s) hE]

/-- The corrected virial has nonnegative derivative along an expanding solution with decreasing H. -/
theorem virialSign {E B s g k kmax : ℝ} (hs : 0 ≤ s) (ht : s ≤ 1) (hB : |B| ≤ E)
    (hk : 0 ≤ k) (hK : k ≤ kmax) (hg : 0 ≤ g) :
    0 ≤ g*(E+(2*s-1)*B) ∧ 0 ≤ kmax-(1-s)*k := by
  have h1 := (abs_le.mp hB).1
  have h2 := (abs_le.mp hB).2
  constructor
  · apply mul_nonneg hg
    nlinarith [mul_nonneg hs (show 0 ≤ E+B by linarith),mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr h2)]
  · nlinarith [mul_nonneg hs hk]

/-- The derivative identity for the corrected energy W=(1-s)J+kmax u, u=a³, s=3H/(2m).
    The input equations are the virial equation and u'=3 H u. -/
theorem correctedDerivative {u s J : ℝ → ℝ} {t g H E B k kmax : ℝ}
    (hu : HasDerivAt u (3*H*u t) t) (hs : HasDerivAt s (-g) t)
    (hJ : HasDerivAt J (u t*(-g*B-3*H*k)) t) (hj : J t=u t*(E+s t*B)) :
    HasDerivAt (fun x => (1-s x)*J x + kmax*u x)
      (u t*(g*(E+(2*s t-1)*B)+3*H*(kmax-(1-s t)*k))) t := by
  have hh := (((hasDerivAt_const t (1:ℝ)).sub hs).mul hJ).add ((hasDerivAt_const t kmax).mul hu)
  convert hh using 1
  all_goals first | rfl | (simp [hj]; ring)

/-- Integrate a nonnegative derivative on a closed epoch interval. -/
theorem epochMonotone {W d : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hd : ∀ t ∈ Icc a b, HasDerivAt W (d t) t) (hpos : ∀ t ∈ Icc a b, 0 ≤ d t) : W a ≤ W b := by
  have mono : MonotoneOn W (Icc a b) := monotoneOn_of_deriv_nonneg (convex_Icc a b)
    (fun t ht => (hd t ht).continuousAt.continuousWithinAt)
    (fun t ht => (hd t (interior_subset ht)).differentiableAt.differentiableWithinAt)
    (fun t ht => by rw [(hd t (interior_subset ht)).deriv]; exact hpos t (interior_subset ht))
  exact mono ⟨le_rfl,hab⟩ ⟨hab,le_rfl⟩ hab

/-- Assemble the envelope at early and late endpoints without assuming an adiabatic phase. -/
theorem virialEnvelope {U V E F s t B C cap : ℝ} (hU : 0 ≤ U) (hV : 0 ≤ V) (hc : 0 ≤ cap)
    (hs0 : 0 ≤ s) (hs1 : s ≤ 1) (ht0 : 0 ≤ t) (ht1 : t ≤ 1)
    (hB : |B| ≤ E) (hC : |C| ≤ F)
    (hmono : U*((1-s)*(E+s*B)) + cap*U ≤ V*((1-t)*(F+t*C)) + cap*V) :
    U*((1-s)^2*E) ≤ V*(F+cap) := by
  have h1 := mul_le_mul_of_nonneg_left (energyControlsVirial hs0 hs1 hB).1 hU
  have h2 := mul_le_mul_of_nonneg_left (energyControlsVirial ht0 ht1 hC).2 hV
  nlinarith only [h1,h2,hmono,mul_nonneg hc hU]

/-- The radiation integral up to scale-factor ratio U differs from U⁴/20 by a negative term. -/
theorem radiationKernel {U : ℝ} (hU : 1 ≤ U) :
    0 ≤ U^4/20-1/4+1/(5*U) ∧ U^4/20-1/4+1/(5*U) ≤ U^4/20 := by
  have hp : 0 < U := by linarith
  constructor
  · field_simp [hp.ne']
    nlinarith [mul_nonneg (sq_nonneg (U-1)) (show 0 ≤ U^3+2*U^2+3*U+4 by positivity)]
  · have hi : 1/(5*U) ≤ (1:ℝ)/5 := by apply one_div_le_one_div_of_le <;> nlinarith
    linarith

/-- An early positive Volterra transfer and a late energy envelope constrain the BBN energy. -/
theorem chargeRequiresPotential {q F V peak retain : ℝ} (hR : 0 ≤ retain)
    (hV : 0 ≤ V) (hc : q ≤ F*V) (hphase : retain*F ≤ peak) : retain*q ≤ peak*V := by
  calc
    retain*q ≤ retain*(F*V) := mul_le_mul_of_nonneg_left hc hR
    _ = (retain*F)*V := by ring
    _ ≤ peak*V := mul_le_mul_of_nonneg_right hphase hV

/-- The entrained Hamiltonian, at fixed positive phase charge, retains a lower
    quadratic amplitude cost whenever the dimensionless coupling b is capped. -/
theorem cappedEnergy {I Y b q E K R : ℝ} (hi : 0 ≤ I) (hY : 0 < Y) (hq : 1 ≤ q)
    (hb : 0 ≤ b) (hb1 : b ≤ 1) (hR : 0 ≤ R)
    (hE : E+K = R + I^2/(2*Y*(1+b)) + b*q*I/(1+b) + Y*q^2/(2*(1+b))) : Y ≤ 4*(E+K) := by
  have hp : 0 < 1+b := by linarith
  have hA : 0 ≤ I^2/(2*Y*(1+b)) := by positivity
  have hB : 0 ≤ b*q*I/(1+b) := by positivity
  have hq2 : 1 ≤ q^2 := by nlinarith [sq_nonneg (q-1)]
  have hC : Y/4 ≤ Y*q^2/(2*(1+b)) := by
    apply (le_div_iff₀ (by positivity)).2
    nlinarith [mul_nonneg hY.le (sub_nonneg.mpr hb1),mul_nonneg hY.le (sub_nonneg.mpr hq2)]
  linarith

/-- After factoring out the mass, fixed positive charge and healthy time kinetic
    bound the initial amplitude of the capped interaction. -/
theorem cappedCharge {I Y b q qstar E : ℝ} (hi : 0 ≤ I) (hY : 0 < Y) (hb : 0 ≤ b)
    (hb1 : b ≤ 1) (hs : 0 ≤ qstar) (hI : I=(1+b)*Y*q-b*Y*qstar)
    (he : (1+b)*Y*q^2 ≤ 2*E) : I^2 ≤ 4*Y*E := by
  have hq : I ≤ (1+b)*Y*q := by nlinarith [mul_nonneg (mul_nonneg hb hY.le) hs]
  have hsq : I^2 ≤ ((1+b)*Y*q)^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hq) (show 0 ≤ (1+b)*Y*q+I by linarith)]
  have hx : 0 ≤ E := by nlinarith [mul_nonneg (mul_nonneg (by linarith : 0 ≤ 1+b) hY.le) (sq_nonneg q)]
  have ha := mul_le_mul_of_nonneg_left he (show 0 ≤ (1+b)*Y by positivity)
  nlinarith only [hsq,ha,mul_nonneg (mul_nonneg (sub_nonneg.mpr hb1) hY.le) hx]

#print axioms cappedEnergy
#print axioms cappedCharge
#print axioms chargeIdentity
#print axioms earlyCharge
#print axioms energyControlsVirial
#print axioms virialSign
#print axioms correctedDerivative
#print axioms epochMonotone
#print axioms virialEnvelope
#print axioms radiationKernel
#print axioms chargeRequiresPotential
end EpochClock
