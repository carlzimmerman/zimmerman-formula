import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic

open Set Filter Topology
namespace WaveClock

/-- A regular nonnegative radial charge density separates distinct mass quantiles
    even if it vanishes at isolated nodes. C bounds mass per unit radius. -/
theorem quantileSeparation {C m₁ m₂ r₁ r₂ : ℝ} (hC : 0 < C) (hm : m₁ < m₂)
    (hband : m₂-m₁ ≤ C*(r₂-r₁)) : 0 < r₂-r₁ ∧ (m₂-m₁)/C ≤ r₂-r₁ := by
  constructor
  · by_contra! h; nlinarith [mul_nonpos_of_nonneg_of_nonpos hC.le h]
  · apply (div_le_iff₀ hC).2; linarith

/-- Where both the cumulative and its quantile are differentiable their
    derivatives multiply to one. A classical positive-density material fold is excluded. -/
theorem quantileJacobian {M r : ℝ → ℝ} {a rho dr : ℝ}
    (hm : HasDerivAt M rho (r a)) (hr : HasDerivAt r dr a)
    (hl : ∀ x, M (r x)=x) : rho*dr=1 := by
  have hc := hm.comp a hr
  have he : M ∘ r = id := funext hl
  rw [he] at hc
  exact hc.unique (hasDerivAt_id a)

theorem noQuantileFold {rho dr : ℝ} (hpos : 0 ≤ rho)
    (hj : rho*dr=1) : 0 < dr := by
  by_contra! h
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hpos h]

/-- The current at a complex wave node vanishes for a bounded wave derivative. -/
theorem nodeFlux (psi dpsi : ℂ) (hn : psi=0) :
    (starRingEnd ℂ psi * dpsi).im=0 := by simp [hn]

/-- A positive moving-boundary term can increase enclosed charge even during outflow. -/
theorem movingAperture {rho v flux gain : ℝ} (h : gain=rho*v-flux)
    (hout : 0 ≤ flux) (hgain : 0 < gain) : flux < rho*v ∧ 0 < rho*v := by
  constructor <;> linarith

/-- Nonzero amplitude is stable throughout the three-wave counterexample. -/
theorem threeWaveAmplitude {z : ℂ} (hz : ‖z‖ ≤ 9/10) : 1/10 ≤ ‖1+z‖ := by
  have h := norm_sub_le (1+z) z
  simp at h
  linarith

/-- At the orthogonal-beat launch the KG charge is uniformly future timelike.
    x=0.9 cos(k x_spatial), the spatial component has magnitude at most 27/40. -/
theorem threeWaveInitial {x j : ℝ} (hj : |j| ≤ 27/40) :
    |j| < 1+(5/4)*x^2 := by nlinarith [sq_nonneg x]

/-- A half beat later at the antinode, the temporal density reverses. -/
theorem threeWaveLater :
    (1-(9/10:ℝ))*(1-(5/4)*(9/10)) = -1/80 ∧
    0 < (1-(9/10:ℝ))^2 := by norm_num

/-- Positivity of the derivative numerator for the auxiliary map Y=I/Q. -/
theorem densityMapFactor {x w lam : ℝ} (hx : 0 ≤ x) (hw : 0 < w) (hl : 0 ≤ lam)
    (h : w^2=1+lam*x^2) :
    1+x/w-x/w^3 = 1+lam*x^3/w^3 ∧ 0 < 1+lam*x^3/w^3 := by
  constructor
  · field_simp [ne_of_gt hw]
    nlinarith [congrArg (fun z : ℝ => x*z) h]
  · positivity

/-- A continuous scalar at the vacuum of a real normed jet space that agrees
    everywhere off zero with a scale-invariant observable must agree on each ray.
    Two unequal acceleration components on different rays preclude the extension. -/
theorem vacuumRay {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {F : E → ℝ} (hf : ContinuousAt F 0) (x : E)
    (hscale : ∀ t : ℝ, 0 < t → F (t • x)=F x) : F x = F 0 := by
  have hpath : ContinuousAt (fun t : ℝ => F (t • x)) 0 := by
    apply ContinuousAt.comp (g := F) (f := fun t : ℝ => t • x) (by simpa using hf)
    fun_prop
  have ht : Tendsto (fun t : ℝ => F (t • x)) (𝓝[>] 0) (𝓝 (F 0)) := by
    simpa [ContinuousWithinAt] using hpath.continuousWithinAt (s := Ioi 0)
  have hconst : (fun t : ℝ => F (t • x)) =ᶠ[𝓝[>] 0] fun _ => F x :=
    eventually_nhdsWithin_of_forall fun t ht => hscale t ht
  exact tendsto_nhds_unique tendsto_const_nhds (ht.congr' hconst)

/-- A nontrivial boost in the (t,z) plane fixes two independent spatial
    gradients at the counterexample event. No future unit vector is fixed. -/
theorem noInvariantNormal {t z : ℝ} (ht : 0 < t)
    (h0 : (5/4)*t+(3/4)*z=t) (hz : (3/4)*t+(5/4)*z=z) : False := by linarith

/-- Uniform launch margins for the 2+1-dimensional positive-frequency example,
    using the conservative rectangular bounds on the spatial current. -/
theorem twoDirectionInitial {t jx jy : ℝ} (ht : 71/80 ≤ t)
    (hx : |jx| ≤ 17/25) (hy : |jy| ≤ 1/24) : 0 < t ∧ jx^2+jy^2 < t^2 := by
  have gx := (sq_le_sq₀ (abs_nonneg jx) (by norm_num : (0:ℝ) ≤ 17/25)).2 hx
  have gy := (sq_le_sq₀ (abs_nonneg jy) (by norm_num : (0:ℝ) ≤ 1/24)).2 hy
  rw [sq_abs] at gx gy
  constructor
  · linarith
  · nlinarith [mul_nonneg (sub_nonneg.mpr ht) (by linarith : 0 ≤ t+71/80)]

/-- C and B denote enclosed masses divided by r³. A = a0/G. If the cold
    mass supplies at least the MOND-law demand and stays bounded per r³,
    bounded-below positive ordinary mass per r³ gives a finite radius floor. -/
theorem coreRadiusFloor {A K b B C r : ℝ} (hb : 0 < b) (hK : 0 < K)
    (hB : b ≤ B) (hC : 0 ≤ C) (hc : C ≤ K) (hr : 0 ≤ r)
    (henough : A*B ≤ r*C*(C+B)) : A/(K+K^2/b) ≤ r := by
  have hBp := hb.trans_le hB
  have h1 : A ≤ r*(C+C^2/B) := by
    calc A ≤ r*C*(C+B)/B := (le_div_iff₀ hBp).2 henough
         _ = r*(C+C^2/B) := by field_simp; ring
  have h2 : C^2/B ≤ K^2/b := by
    calc C^2/B ≤ K^2/B := div_le_div_of_nonneg_right ((sq_le_sq₀ hC hK.le).2 hc) hBp.le
         _ ≤ K^2/b := div_le_div_of_nonneg_left (sq_nonneg _) hb hB
  apply (div_le_iff₀ (show 0 < K+K^2/b by positivity)).2
  linarith [mul_le_mul_of_nonneg_left (add_le_add hc h2) hr]

/-- A newly born boundary tending to zero cannot meet a uniform positive floor. -/
theorem birthRadiusConflict {R : ℝ → ℝ} {floor : ℝ}
    (hf : 0 < floor) (hbirth : ∀ e : ℝ, 0 < e → ∃ t, 0 < R t ∧ R t < e)
    (hgate : ∀ t, 0 < R t → floor ≤ R t) : False := by
  obtain ⟨t,hr,hs⟩ := hbirth floor hf
  exact (not_lt_of_ge (hgate t hr)) hs

/-- Average of the two exact endpoint decompositions of a moving-aperture mass change. -/
theorem apertureEndpointSplit (aa ab ba bb : ℝ) :
    bb-aa = ((ab-aa)+(bb-ba))/2 + ((ba-aa)+(bb-ab))/2 := by ring

/-- The response fraction increases with positive susceptibility and decreases
    strictly with squared momentum. Arguments p and q already denote p². -/
theorem responseOrdering {a b p q : ℝ} (ha : 0 < a) (hab : a ≤ b)
    (hp : 0 < p) (hpq : p < q) :
    a/(a+2*q) < b/(b+2*p) := by
  have hb : 0 < b := ha.trans_le hab
  have hq : 0 < q := hp.trans hpq
  apply (div_lt_div_iff₀ (by positivity) (by positivity)).2
  nlinarith [mul_pos ha (sub_pos.mpr hpq), mul_nonneg (sub_nonneg.mpr hab) hq.le]

/-- If the turnaround response dominates the cosmological one at the same
    trial u, the decreasing turnaround fixed point must be higher. -/
theorem responseFixedPoints {turn cosm : ℝ → ℝ} {ut uc : ℝ}
    (ht : ut=turn ut) (hc : uc=cosm uc) (hanti : ut ≤ uc → turn uc ≤ turn ut)
    (horder : cosm uc < turn uc) : uc < ut := by
  by_contra! h
  linarith [hanti h]

#print axioms responseOrdering
#print axioms responseFixedPoints
#print axioms coreRadiusFloor
#print axioms birthRadiusConflict
#print axioms apertureEndpointSplit
#print axioms noInvariantNormal
#print axioms twoDirectionInitial
#print axioms quantileSeparation
#print axioms quantileJacobian
#print axioms noQuantileFold
#print axioms nodeFlux
#print axioms movingAperture
#print axioms threeWaveAmplitude
#print axioms threeWaveInitial
#print axioms threeWaveLater
#print axioms densityMapFactor
#print axioms vacuumRay
end WaveClock
