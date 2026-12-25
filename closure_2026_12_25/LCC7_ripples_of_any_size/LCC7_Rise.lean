import LCC7_Tools
import LCC7_Law
/-! S3 and S4: the quantity that can only rise, and what follows for a ripple that comes back. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1

/-- what the proofs need of a ripple that obeys the equations: slopes of N and theta exist and are continuous, and the push's rule in one dimension -/
structure Set3 (J : Set ℝ) (F : Plane) : Prop where
  N : ContDiffOn ℝ 2 (Function.uncurry (dt F.T)) (J ×ˢ univ)
  th : ContDiffOn ℝ 1 (Function.uncurry (theta F)) (J ×ˢ univ)
  s : ContinuousOn (Function.uncurry (dz F.y)) (J ×ˢ univ)
  yt : ContinuousOn (Function.uncurry (dt F.y)) (J ×ˢ univ)

section
variable {c : Par} {lam : ℝ} {b : Space} {J : Set ℝ} {F : Plane} {L : ℝ} {t : ℝ}

lemma fine (hJ : IsOpen J) (h : Smooth J F) : Set3 J F where
  N := dt_cd hJ h.T (by norm_num)
  th := dz_cd hJ (dz_cd hJ h.T (m := 2) (by norm_num)) (by norm_num)
  s := (dz_cd hJ h.y (m := 0) (by simp)).continuousOn
  yt := (dt_cd hJ h.y (m := 0) (by simp)).continuousOn

lemma theta_rate (hJ : IsOpen J) (h : Smooth J F) (ht : t ∈ J) (z : ℝ) : dt (theta F) t z = dz (dz (dt F.T)) t z := by
  have h2 : ContDiffOn ℝ 2 (Function.uncurry (dz F.T)) (J ×ˢ univ) := dz_cd hJ h.T (by norm_num)
  unfold theta
  rw [swap hJ h2 ht z]
  have e : dt (dz F.T) t = dz (dt F.T) t := funext fun z => swap hJ (h.T.of_le (by norm_num)) ht z
  show deriv (dt (dz F.T) t) z = deriv (dz (dt F.T) t) z
  rw [e]

lemma flux_is (hR : Ripple b J F) (hO : Obeys c lam b J F) (ht : t ∈ J) (z : ℝ) : (F.P t z) 2 = along c b (dz F.y t z) :=
  along_eq c hR.across (hR.pulls t ht z) (hO.push t ht z)

lemma flux_up (hR : Ripple b J F) (hO : Obeys c lam b J F) (ht : t ∈ J) (z : ℝ) : 0 < (F.P t z) 2 := by
  rw [flux_is hR hO ht]; exact (rule_along c b).pos _ (hR.pulls t ht z)

/-- where the push is steeper the clock is slower -/
lemma ordered (hR : Ripple b J F) (hO : Obeys c lam b J F) (ht : t ∈ J) (z z' : ℝ) : (dt F.T t z - dt F.T t z') * (dz F.y t z - dz F.y t z') ≤ 0 := by
  have q := hO.flux t ht z z'
  have p := flux_up hR hO ht z
  have p' := flux_up hR hO ht z'
  have n := hR.runs t ht z
  have n' := hR.runs t ht z'
  have e := flux_is hR hO ht z
  have e' := flux_is hR hO ht z'
  have u := (rule_along c b).up
  rcases le_total (dz F.y t z) (dz F.y t z') with h | h
  · have : (F.P t z) 2 ≤ (F.P t z') 2 := by rw [e, e']; exact u.monotoneOn (hR.pulls t ht z) (hR.pulls t ht z') h
    have : dt F.T t z' ≤ dt F.T t z := by
      by_contra k; nlinarith [mul_lt_mul_of_pos_right (not_le.1 k) p, mul_le_mul_of_nonneg_left this n'.le]
    nlinarith
  · have : (F.P t z') 2 ≤ (F.P t z) 2 := by rw [e, e']; exact u.monotoneOn (hR.pulls t ht z') (hR.pulls t ht z) h
    have : dt F.T t z ≤ dt F.T t z' := by
      by_contra k; nlinarith [mul_lt_mul_of_pos_right (not_le.1 k) p', mul_le_mul_of_nonneg_left this n.le]
    nlinarith

lemma per_z {f : ℝ → ℝ → ℝ} (p : ∀ z, f t (z + L) = f t z) (z : ℝ) : dz f t (z + L) = dz f t z := by
  unfold dz
  rw [← deriv_comp_add_const]
  congr 1; exact funext p

lemma mean_mul (hL : 0 < L) (f : ℝ → ℝ) : L * mean L f = ∫ z in (0 : ℝ)..L, f z := by unfold mean; field_simp

/-- the quantity, with the means taken out -/
lemma lift_eq (hJ : IsOpen J) (h : Smooth J F) (hL : 0 < L) (ht : t ∈ J) :
    lift L F t = (∫ z in (0 : ℝ)..L, theta F t z * dz F.y t z) - L * (mean L (theta F t) * mean L (dz F.y t)) := by
  have f := fine hJ h
  have c1 := cont_z f.th.continuousOn ht
  have c2 := cont_z f.s ht
  set m := mean L (theta F t) with hm
  set k := mean L (dz F.y t) with hk
  have e : ∀ z, (theta F t z - m) * (dz F.y t z - k) = (theta F t z * dz F.y t z - (m * dz F.y t z + k * theta F t z)) + m * k := fun z => by ring
  unfold lift
  simp only [← hm, ← hk, e]
  rw [iadd (f := fun z => theta F t z * dz F.y t z - (m * dz F.y t z + k * theta F t z)) (g := fun _ => m * k) (by fun_prop) (by fun_prop),
    isub (f := fun z => theta F t z * dz F.y t z) (g := fun z => m * dz F.y t z + k * theta F t z) (by fun_prop) (by fun_prop),
    iadd (f := fun z => m * dz F.y t z) (g := fun z => k * theta F t z) (by fun_prop) (by fun_prop),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, ← mean_mul hL (dz F.y t), ← mean_mul hL (theta F t), ← hm, ← hk, intervalIntegral.integral_const]
  simp only [sub_zero, smul_eq_mul]; ring

/-- the rate of y, from the clock's equation -/
lemma y_rate (hR : Ripple b J F) (hO : Obeys c lam b J F) (ht : t ∈ J) : ∃ A : ℝ, ∀ z,
    dt F.y t z = A - lam / (8 * Real.pi * c.G) * (dt F.T t z / (F.P t z) 2) * dz (theta F) t z := by
  have q0 : 0 < dt F.T t 0 * (F.P t 0) 2 := mul_pos (hR.runs t ht 0) (flux_up hR hO ht 0)
  refine ⟨(dt F.T t 0 * (F.P t 0) 2 * dt F.y t 0 + lam / (8 * Real.pi * c.G) * dt F.T t 0 ^ 2 * dz (theta F) t 0) / (dt F.T t 0 * (F.P t 0) 2), fun z => ?_⟩
  have e := hO.clock t ht z 0
  have q := hO.flux t ht z 0
  have p := flux_up hR hO ht z
  have n := hR.runs t ht z
  rw [← e, ← q]; field_simp; ring

theorem s3 : S3 := by
  intro c lam b J F L hJ hl hR hO hP t ht
  have f := fine hJ hR.toSmooth
  have hL := hP.pos
  have cN'' : ContinuousOn (Function.uncurry (dz (dz (dt F.T)))) (J ×ˢ univ) := (dz_cd hJ (dz_cd hJ f.N (m := 1) (by norm_num)) (m := 0) (by simp)).continuousOn
  have cth' : ContinuousOn (Function.uncurry (dz (theta F))) (J ×ˢ univ) := (dz_cd hJ f.th (m := 0) (by simp)).continuousOn
  have cN := f.N.continuousOn
  have cP2 : Continuous fun z => (F.P t z) 2 := by have := cont_z hR.P ht; fun_prop
  have p2 : ∀ z, (F.P t z) 2 ≠ 0 := fun z => (flux_up hR hO ht z).ne'
  have cr : Continuous fun z => dt F.T t z / (F.P t z) 2 := (cont_z cN ht).div cP2 p2
  have Nz : ContDiff ℝ 2 (dt F.T t) := contDiff_iff_contDiffAt.2 fun z => (at_pt hJ f.N ht z).comp z (f := fun z => (t, z)) (by fun_prop)
  have k0 : 0 ≤ lam / (8 * Real.pi * c.G) := by have := c.hG; have := Real.pi_pos; positivity
  have Pth : ∀ z, theta F t (z + L) = theta F t z := hP.spread t ht
  have Pth' : ∀ z, dz (theta F) t (z + L) = dz (theta F) t z := per_z Pth
  have PN : ∀ z, dt F.T t (z + L) = dt F.T t z := hP.rate t ht
  have PN' : ∀ z, dz (dt F.T) t (z + L) = dz (dt F.T) t z := per_z PN
  -- theta' and N'' sum to nothing
  have z1 : ∫ z in (0 : ℝ)..L, dz (theta F) t z = 0 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => has_dz' ((at_pt hJ f.th ht z).differentiableAt (by simp))) ((cont_z cth' ht).intervalIntegrable _ _)]
    have := Pth 0; rw [zero_add] at this; rw [this, sub_self]
  have z2 : ∫ z in (0 : ℝ)..L, dz (dz (dt F.T)) t z = 0 := by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => has_dz' ((at_pt hJ (dz_cd hJ f.N (m := 1) (by norm_num)) ht z).differentiableAt (by simp))) ((cont_z cN'' ht).intervalIntegrable _ _)]
    have := PN' 0; rw [zero_add] at this; rw [this, sub_self]
  obtain ⟨A, hA⟩ := y_rate hR hO ht
  have Pyt : dt F.y t L = dt F.y t 0 := by
    have a := hA L; have a0 := hA 0
    have e1 := PN 0; have e2 := Pth' 0; have e3 : (F.P t L) 2 = (F.P t 0) 2 := by
      have := hP.slope t ht 0; rw [zero_add] at this
      rw [flux_is hR hO ht, flux_is hR hO ht, this]
    rw [zero_add] at e1 e2
    rw [a, a0, e1, e2, e3]
  have Pth0 : theta F t L = theta F t 0 := by have := Pth 0; rwa [zero_add] at this
  -- means
  have ms : HasDerivAt (fun t => mean L (dz F.y t)) 0 t := by
    have e : (fun t => mean L (dz F.y t)) =ᶠ[𝓝 t] fun t => (F.y t L - F.y t 0) / L := by
      filter_upwards [hJ.mem_nhds ht] with u hu
      unfold mean
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => has_dz' ((at_pt hJ hR.y hu z).differentiableAt (by simp))) ((cont_z f.s hu).intervalIntegrable _ _)]
    refine HasDerivAt.congr_of_eventuallyEq ?_ e
    have := ((has_dt' ((at_pt hJ hR.y ht L).differentiableAt (by simp))).sub (has_dt' ((at_pt hJ hR.y ht 0).differentiableAt (by simp)))).div_const L
    rw [Pyt, sub_self, zero_div] at this; exact this
  have mt : HasDerivAt (fun t => mean L (theta F t)) 0 t := by
    have := (ring_deriv hJ f.th.continuousOn cN'' (fun u hu z => by
      rw [← theta_rate hJ hR.toSmooth hu z]; exact has_dt' ((at_pt hJ f.th hu z).differentiableAt (by simp))) ht 0 L).div_const L
    rw [z2, zero_div] at this; exact this
  -- the quantity
  have key : HasDerivAt (lift L F) (bow L F t + shear c lam L F t) t := by
    have e : lift L F =ᶠ[𝓝 t] fun t => (∫ z in (0 : ℝ)..L, theta F t z * dz F.y t z) - L * (mean L (theta F t) * mean L (dz F.y t)) := by
      filter_upwards [hJ.mem_nhds ht] with u hu using lift_eq hJ hR.toSmooth hL hu
    refine HasDerivAt.congr_of_eventuallyEq ?_ e
    have h1 := rate_of_pair hJ f.th hR.y ht L
    have h2 := (mt.mul ms).const_mul L
    refine (h1.sub h2).congr_deriv ?_
    have e1 : ∫ z in (0 : ℝ)..L, dt (theta F) t z * dz F.y t z = bow L F t := by
      unfold bow; exact intervalIntegral.integral_congr fun z _ => by simp only [theta_rate hJ hR.toSmooth ht z]
    have e2 : ∫ z in (0 : ℝ)..L, dz (theta F) t z * dt F.y t z = -shear c lam L F t := by
      have c1 := cont_z cth' ht
      have : ∀ z, dz (theta F) t z * dt F.y t z = A * dz (theta F) t z - lam / (8 * Real.pi * c.G) * (dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2) := fun z => by rw [hA z]; ring
      simp only [this]
      rw [isub (f := fun z => A * dz (theta F) t z) (g := fun z => lam / (8 * Real.pi * c.G) * (dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2)) (continuous_const.mul c1) (continuous_const.mul (cr.mul (c1.pow 2))),
        intervalIntegral.integral_const_mul, z1, intervalIntegral.integral_const_mul]
      unfold shear; ring
    rw [e1, e2, Pth0, Pyt]; ring
  refine ⟨key, ?_, ?_, ms, mt⟩
  · exact bent_nonneg (N := dt F.T t) (s := dz F.y t) Nz (cont_z f.s ht) PN (hP.slope t ht) hL (ordered hR hO ht)
  · exact mul_nonneg k0 (intervalIntegral.integral_nonneg hL.le fun z _ => mul_nonneg (div_pos (hR.runs t ht z) (flux_up hR hO ht z)).le (sq_nonneg _))

end
end LCC7
