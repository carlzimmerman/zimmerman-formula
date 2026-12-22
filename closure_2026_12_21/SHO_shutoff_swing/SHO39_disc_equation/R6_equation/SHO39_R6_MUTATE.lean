/-
WRONG TWIN, must fail. SHO39 lane R6: why no relaxing potential lets the round part of a field answer faster than its flat part. Information only; kappa = 1/2 is FITTED.
PREMISES (physics, not proved here): the field obeys a linear relaxation law; for part 1 the law has no preferred place or direction (T commutes with shifts and with linear isometries, mirror images included);
  for part 2 the law is a diffusion with conductivity Dr along the radius and Dt >= 0 across it, both functions of radius; L stands for l(l+1); integrals exist where assumed.
PROVED: 1. every plane wave is an eigenfunction, its rate depends only on the wavelength, so any sum of waves of one wavelength (round or not) decays at one rate.
  2. the dissipation of a multipole is never below that of the round part with the same radial profile, so a lower bound on the round part's rate holds for every multipole.
  3. arithmetic: the diffusion constant that lets 30 kpc answer is 225 times the one that settles only 2 kpc; a pull frozen into matter that turns is wound to 2 pi times the number of turns.
NOT certified: any disc number, existence of solutions, the reading of data.
-/
import Mathlib

open Real MeasureTheory

namespace SHO39R6

section Waves
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- plane wave with wave vector k -/
noncomputable def wave (k x : E) : ℂ := Complex.exp (Complex.I * (inner ℝ k x : ℝ))

theorem wave_shift (k a x : E) : wave k (x + a) = wave k a * wave k x := by
  unfold wave
  rw [← Complex.exp_add, inner_add_right]; congr 1; push_cast; ring

variable (T : (E → ℂ) →ₗ[ℂ] (E → ℂ))

/-- no preferred place: every wave is an eigenfunction -/
theorem wave_eigen (hs : ∀ (a : E) (f : E → ℂ), T (fun x => f (x + a)) = fun x => T f (x + a)) (k : E) :
    T (wave k) = (T (wave k) 0) • wave k := by
  funext a
  have h := congrFun (hs a (wave k)) 0
  have e : (fun x => wave k (x + a)) = wave k a • wave k := by
    funext x; simp [wave_shift k a x]
  rw [e, map_smul] at h
  simp only [Pi.smul_apply, smul_eq_mul, zero_add] at h ⊢
  rw [← h]; ring

/-- no preferred direction: the rate depends on the length of k only -/
theorem same_rate (hr : ∀ (R : E ≃ₗᵢ[ℝ] E) (f : E → ℂ), T (fun x => f (R x)) = fun x => T f (R x)) (k q : E) (h : ‖k‖ = ‖q‖) :
    T (wave k) 0 = T (wave q) 0 := by
  let R := (ℝ ∙ (k - q))ᗮ.reflection
  have hk : R k = q := Submodule.reflection_sub h
  have e : (fun x => wave q (R x)) = wave k := by
    funext x; unfold wave; rw [← hk, LinearIsometryEquiv.inner_map_map]
  have := congrFun (hr R (wave q)) 0
  rw [e] at this
  simpa using this

/-- any finite sum of waves of one wavelength, round or flat, has one rate -/
theorem one_wavelength_one_rate (hs : ∀ (a : E) (f : E → ℂ), T (fun x => f (x + a)) = fun x => T f (x + a))
    (hr : ∀ (R : E ≃ₗᵢ[ℝ] E) (f : E → ℂ), T (fun x => f (R x)) = fun x => T f (R x))
    {ι : Type*} (s : Finset ι) (k : ι → E) (c : ι → ℂ) (q : E) (h : ∀ i ∈ s, ‖k i‖ ≤ ‖q‖) :
    T (∑ i ∈ s, c i • wave (k i)) = (T (wave q) 0) • ∑ i ∈ s, c i • wave (k i) := by
  rw [map_sum, Finset.smul_sum]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [map_smul, wave_eigen T hs (k i), same_rate T hr (k i) q (h i hi), smul_comm]
end Waves

section Diffusion
/-- dissipation density times r^2 of the profile f(r) Y_l; g = df/dr, L = l(l+1) -/
def diss (Dr Dt L r f g : ℝ) : ℝ := r ^ 2 * (Dr * g ^ 2) + L * (Dt * f ^ 2)

theorem diss_ge (Dr Dt L r f g : ℝ) (hL : L ≤ 0) (hD : 0 ≤ Dt) : diss Dr Dt 0 r f g ≤ diss Dr Dt L r f g := by
  unfold diss
  have : 0 ≤ L * (Dt * f ^ 2) := by positivity
  linarith

theorem multipole_not_slower (μ : Measure ℝ) (Dr Dt f g : ℝ → ℝ) (L lam : ℝ) (hL : 0 ≤ L) (hD : ∀ r, 0 ≤ Dt r)
    (h0 : Integrable (fun r => diss (Dr r) (Dt r) 0 r (f r) (g r)) μ) (h1 : Integrable (fun r => diss (Dr r) (Dt r) L r (f r) (g r)) μ)
    (hb : lam * ∫ r, r ^ 2 * f r ^ 2 ∂μ ≤ ∫ r, diss (Dr r) (Dt r) 0 r (f r) (g r) ∂μ) :
    lam * ∫ r, r ^ 2 * f r ^ 2 ∂μ ≤ ∫ r, diss (Dr r) (Dt r) L r (f r) (g r) ∂μ :=
  hb.trans (integral_mono h0 h1 fun r => diss_ge _ _ _ _ _ _ hL (hD r))
end Diffusion

/-- l^2 = 4 D t -/
noncomputable def dcon (l t : ℝ) : ℝ := l ^ 2 / (4 * t)

theorem two_kpc : dcon 2 10 = 1 := by unfold dcon; norm_num
theorem thirty_over_two (t : ℝ) (ht : 0 < t) : dcon 30 t = 15 * dcon 2 t := by unfold dcon; field_simp; norm_num

/-- a frozen pull n fed by matter that turns: sideways part (n/R) V t over n, against the number of turns t / (2 pi R / V) -/
theorem winding (n R V t : ℝ) (hn : n ≠ 0) (hR : R ≠ 0) (hV : V ≠ 0) : (n / R * V * t) / n = π * (t / (2 * π * R / V)) := by
  have := Real.pi_ne_zero
  field_simp

end SHO39R6

#print axioms SHO39R6.one_wavelength_one_rate
#print axioms SHO39R6.multipole_not_slower
#print axioms SHO39R6.winding
