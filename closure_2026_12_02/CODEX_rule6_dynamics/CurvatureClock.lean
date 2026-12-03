import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.Tactic

open Set
namespace CurvatureClock

/-- An unbounded flat ray with a convex DBI energy has a linear upper bound. -/
theorem dbiFlatBound {s m r j : ℝ} (hs : 0 ≤ s) (hm : 0 ≤ m)
    (hr : r^2 = 1+s^2) : j + m*(r-1) ≤ j + m*s := by
  have h : r ≤ 1+s := by nlinarith [sq_nonneg (r-(1+s))]
  nlinarith [mul_nonneg hm (sub_nonneg.mpr h)]

/-- The directional derivative on a segment to the flat ray gives a supporting plane. -/
theorem segmentSupport {f : ℝ → ℝ} {q j i p r : ℝ}
    (hc : ConvexOn ℝ (Icc 0 1) f)
    (hd : HasDerivAt f (q*(j-i)-r*p) 0) :
    f 0 + q*(j-i)-r*p ≤ f 1 := by
  have h := hc.le_slope_of_hasDerivAt (x := 0) (y := 1)
      (by norm_num) (by norm_num) (by norm_num) hd
  simp [slope_def_field] at h
  linarith

/-- Valid at any curved point whose supporting plane meets the whole positive flat ray. -/
theorem convexChemicalCap {flat : ℝ → ℝ} {cap q i r p energy offset : ℝ}
    (hflat : ∀ j, 0 < j → flat j ≤ cap*j + offset)
    (hsupport : ∀ j, 0 < j → energy + q*(j-i)-r*p ≤ flat j) : q ≤ cap := by
  by_contra! h
  have hgap : 0 < q-cap := sub_pos.mpr h
  let t := (offset-energy+q*i+r*p)/(q-cap)
  let j := max 0 t + 1
  have hj : 0 < j := by dsimp [j]; linarith [le_max_left (0:ℝ) t]
  have ht : t < j := by dsimp [j]; linarith [le_max_right (0:ℝ) t]
  have hlarge := (div_lt_iff₀ hgap).mp (show (offset-energy+q*i+r*p)/(q-cap) < j from ht)
  nlinarith [hflat j hj, hsupport j hj]

/-- Joint Hessian on a direction (a,h), with concave-scale correction l >= 0. -/
theorem perspectiveHessian {d k l v a h : ℝ} (hd : 0 ≤ d) (hk : 0 ≤ k)
    (hl : 0 ≤ l) : 0 ≤ (d+l)*a^2+k*(v*a-h)^2 := by positivity

theorem positiveDensity {d k l v : ℝ} (hd : 0 < d) (hk : 0 ≤ k)
    (hl : 0 ≤ l) : 0 < d+l+k*v^2 := by positivity

theorem schurIdentity {d k l v : ℝ} (hd : 0 < d) (hk : 0 ≤ k)
    (hl : 0 ≤ l) : k - (k*v)^2/(d+l+k*v^2) = k*(d+l)/(d+l+k*v^2) := by
  field_simp [ne_of_gt (positiveDensity (v := v) hd hk hl)]
  ring

theorem chemicalShiftIdentity {u w : ℝ} (hw : 0 < w) (hfour : w^4=1+u^4) :
    w-1-u*(u^3/w^3) = 1/w^3-1 := by
  field_simp [ne_of_gt hw]
  nlinarith only [hfour]

theorem perspectiveChemicalRange {w c b : ℝ} (hw : 1 ≤ w)
    (hc : 0 ≤ c) (hb : 0 ≤ b) :
    -(c*b) ≤ c*b*(1/w^3-1) ∧ c*b*(1/w^3-1) ≤ 0 := by
  have hw3 : 1 ≤ w^3 := one_le_pow₀ hw
  have hi : 0 ≤ 1/w^3 := by positivity
  have hi' : 1/w^3 ≤ 1 := (div_le_one (by linarith)).2 hw3
  constructor <;> nlinarith [mul_nonneg (mul_nonneg hc hb) hi,
    mul_nonneg (mul_nonneg hc hb) (sub_nonneg.mpr hi')]

/-- Γ factors cancel for a continuous normal. dw and dk are the spatial acceleration
    contracted with the respective velocities of the boundary and the Killing orbit. -/
theorem movingTraceLaw {nrate dw dk flrw : ℝ} (hstationary : nrate-dk=0)
    (htrace : nrate-dw = -flrw) : dw-dk=flrw := by linarith

theorem noRegularFace {nrate dw dk flrw : ℝ} (hstationary : nrate-dk=0)
    (htrace : nrate-dw = -flrw) (hzero : dw=dk) (hdrift : 0 < flrw) :
    False := by linarith

/-- The swept segment of a fixed radial profile has constant boundary values when
    its spatial derivative vanishes throughout the open segment. -/
theorem sweptTrace {f : ℝ → ℝ} {a b : ℝ} (hab : a < b)
    (hc : ContinuousOn f (Icc a b))
    (hd : ∀ x ∈ Ioo a b, HasDerivAt f 0 x) : f b = f a := by
  obtain ⟨_, _, he⟩ := exists_hasDerivAt_eq_slope f (fun _ => 0) hab hc hd
  have h := (eq_div_iff (ne_of_gt (sub_pos.mpr hab))).mp he
  linarith

/-- In comoving orthonormal frames the homogeneous flow scales each proper length by a. -/
theorem homogeneousNoFold {a : ℝ} (ha : 0 < a) :
    0 < (a • (1 : Matrix (Fin 3) (Fin 3) ℝ)).det := by
  rw [Matrix.det_smul, Matrix.det_one]
  positivity

/-- Each distinct unit of initial charge counts at most once in a positively
    conserved homogeneous catchment of volume v. The retention fraction is at most one. -/
theorem catchmentFloor {rho v eta target : ℝ} (hr : 0 < rho) (hv : 0 ≤ v)
    (he : eta ≤ 1) (hd : target ≤ eta*(rho*v)) : target/rho ≤ v := by
  apply (div_le_iff₀ hr).2
  nlinarith [mul_nonneg (sub_nonneg.mpr he) (mul_nonneg hr.le hv)]

/-- The linearized Hamiltonian constraint expressed in total, rather than kinetic, charge. -/
theorem chargeConstraint {t dr h theta src q di k2 alpha total : ℝ}
    (hham : t*dr+4*h*theta-2*q*di+4*k2*alpha=src)
    (hcharge : q*total=q*di-2*k2*alpha) :
    t*dr+4*h*theta=src+2*q*total := by linarith

/-- The prepared lapse is uniquely determined by the desired total charge. -/
theorem totalSeedLapse {q a b dr di k2 alpha total : ℝ}
    (hq : 0 < q) (ha : 0 < a) (hk : 0 ≤ k2)
    (hleg : q*alpha= -(a*di+b*dr))
    (hcharge : q*total=q*di-2*k2*alpha) :
    alpha = -q*(a*total+b*dr)/(q^2+2*k2*a) := by
  apply (eq_div_iff (ne_of_gt (show 0 < q^2+2*k2*a by positivity))).2
  linear_combination q*hleg+a*hcharge

/-- One positive-measure branch of a radial fold is already enough. Other
    positive streams increase the mass of its image band. -/
theorem foldBandMass {μ : MeasureTheory.Measure ℝ} {r : ℝ → ℝ}
    (hr : Measurable r) {a s edge width lower : ℝ}
    (hbranch : ∀ x ∈ Icc a (a+s), r x ∈ Icc edge (edge+width))
    (hmass : ENNReal.ofReal lower ≤ μ (Icc a (a+s))) :
    ENNReal.ofReal lower ≤ μ.map r (Icc edge (edge+width)) := by
  rw [MeasureTheory.Measure.map_apply hr measurableSet_Icc]
  exact hmass.trans (MeasureTheory.measure_mono hbranch)

/-- In a band of width K*s², the mass m*s of one branch exceeds every finite
    profile-slope bound L for sufficiently small positive s. -/
theorem noLipschitzFold {m K L radius : ℝ} (hm : 0 < m) (hK : 0 ≤ K)
    (hL : 0 ≤ L) (hr : 0 < radius)
    (hcompatible : ∀ s, 0 < s → s ≤ radius → m*s ≤ L*(K*s^2)) : False := by
  have hp : 0 < 2*(1+L*K) := by positivity
  let s := min radius (m/(2*(1+L*K)))
  have hs : 0 < s := lt_min hr (div_pos hm hp)
  have hb : s ≤ radius := min_le_left _ _
  have hshort := (le_div_iff₀ hp).mp (show s ≤ m/(2*(1+L*K)) from min_le_right _ _)
  have hv : L*K*s < m := by nlinarith [mul_nonneg (mul_nonneg hL hK) hs.le]
  nlinarith [mul_lt_mul_of_pos_right hv hs, hcompatible s hs hb]

private theorem normSquareBall {n : ℕ} {h : ℝ} (hh : 0 ≤ h) :
    {x : EuclideanSpace ℝ (Fin n) | ‖x‖^2 ≤ h} = Metric.closedBall 0 (Real.sqrt h) := by
  ext x
  simp only [Set.mem_ofPred_eq, Metric.mem_closedBall, dist_zero_right,
    ← sq_le_sq₀ (norm_nonneg x) (Real.sqrt_nonneg h), Real.sq_sqrt hh]

/-- Two transverse label directions at a ridge give mass linear in band width. -/
theorem angularRidgeBand {h : ℝ} (hh : 0 ≤ h) :
    MeasureTheory.volume {x : EuclideanSpace ℝ (Fin 2) | ‖x‖^2 ≤ h} =
      ENNReal.ofReal (h*Real.pi) := by
  rw [normSquareBall hh, EuclideanSpace.volume_closedBall_fin_two,
    ← ENNReal.ofReal_pow (Real.sqrt_nonneg h), Real.sq_sqrt hh, ENNReal.ofReal_mul hh]

/-- Three transverse label directions at an isolated quadratic maximum instead
    give mass O(h^(3/2)), whose ratio to h vanishes at the outer edge. -/
theorem isolatedMaximumBand {h : ℝ} (hh : 0 ≤ h) :
    MeasureTheory.volume {x : EuclideanSpace ℝ (Fin 3) | ‖x‖^2 ≤ h} =
      ENNReal.ofReal (h*Real.sqrt h*(Real.pi*4/3)) := by
  rw [normSquareBall hh, EuclideanSpace.volume_closedBall_fin_three,
    ← ENNReal.ofReal_pow (Real.sqrt_nonneg h), pow_succ, Real.sq_sqrt hh,
    ENNReal.ofReal_mul (mul_nonneg hh (Real.sqrt_nonneg h))]

/-- The speed-momentum relation from the massive relativistic particle action. -/
theorem relativisticMomentumSlope {p : ℝ → ℝ} {dp x : ℝ} (hp : HasDerivAt p dp x) :
    HasDerivAt (fun y => p y / Real.sqrt (1+(p y)^2))
      (dp / (Real.sqrt (1+(p x)^2))^3) x := by
  have hu : 0 < 1+(p x)^2 := by positivity
  have hs := ((hp.pow 2).const_add 1).sqrt (ne_of_gt hu)
  apply (hp.div hs (ne_of_gt (Real.sqrt_pos.mpr hu))).congr_deriv
  simp only [Pi.pow_apply, Nat.reduceSub, pow_one, Nat.cast_ofNat]
  have hh := Real.sq_sqrt hu.le
  field_simp [ne_of_gt (Real.sqrt_pos.mpr hu)]
  nlinarith [congrArg (fun z : ℝ => dp*z) hh]

/-- For the smooth launch and fixed observation time used in the relativistic
    geodesic example there is a real radial critical label in a narrow interval. -/
theorem observedFoldRoot : ∃ x ∈ Icc (1/2 : ℝ) (50001/100000),
    2*x = (Real.sqrt (1+(x^4)/10000))^3 := by
  let f : ℝ → ℝ := fun t => (2*t)^2-(1+t^4/10000)^3
  have hc : Continuous f := by dsimp [f]; fun_prop
  have he : (0:ℝ) ∈ Icc (f (1/2)) (f (50001/100000)) := by norm_num [f]
  obtain ⟨x,hx,hzero⟩ := intermediate_value_Icc (by norm_num : (1/2:ℝ) ≤ 50001/100000)
    hc.continuousOn he
  have hp : 0 < 1+x^4/10000 := by positivity
  have hs := Real.sq_sqrt hp.le
  have hsq : (2*x)^2 = ((Real.sqrt (1+x^4/10000))^3)^2 := by
    rw [show ((Real.sqrt (1+x^4/10000))^3)^2 = ((Real.sqrt (1+x^4/10000))^2)^3 by ring, hs]
    exact sub_eq_zero.mp hzero
  exact ⟨x,hx, (sq_eq_sq₀ (by linarith [hx.1]) (by positivity)).1 hsq⟩

/-- Signs of both transverse Hessian entries and the independent vertical derivative. -/
theorem geodesicRidgeSigns {q s : ℝ} (hq : 0 < q) (hs : 0 ≤ s) (hc : s < 1/5) :
    -(1-5*s)/(q*(1+s)) < 0 ∧
    (2*(3/4)-1)*((3/4)*(1+3*s)-2)/(q*(1-s)) < 0 ∧
    0 < 1-(3/4)*(1+s) := by
  constructor
  · exact div_neg_of_neg_of_pos (by linarith) (by positivity)
  constructor
  · exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by norm_num) (by linarith))
      (mul_pos hq (by linarith))
  · linarith

#print axioms relativisticMomentumSlope
#print axioms observedFoldRoot
#print axioms geodesicRidgeSigns
#print axioms isolatedMaximumBand
#print axioms angularRidgeBand
#print axioms foldBandMass
#print axioms noLipschitzFold
#print axioms chargeConstraint
#print axioms totalSeedLapse
#print axioms homogeneousNoFold
#print axioms catchmentFloor
#print axioms dbiFlatBound
#print axioms segmentSupport
#print axioms convexChemicalCap
#print axioms perspectiveHessian
#print axioms positiveDensity
#print axioms schurIdentity
#print axioms chemicalShiftIdentity
#print axioms perspectiveChemicalRange
#print axioms movingTraceLaw
#print axioms noRegularFace
#print axioms sweptTrace
end CurvatureClock
