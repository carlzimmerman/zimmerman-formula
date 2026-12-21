import Mathlib

/-!
# SHO11 MUTATE (wrong twins at the end; must not compile): does a principle fix the vector strength c and the level at which both pulls stop?

Units: accelerations in a0, y = gN (Newtonian pull), x = total pull.  Scalar pull minus vector push = extra pull p.
c = vector push / Newtonian pull at weak vector field, A = common level of both pulls in units of a0.
Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Set MeasureTheory Filter Topology

noncomputable section

namespace SHO11

/-! ## A. The case A = 1 (definitions and lemmas of SHO10, repeated because lanes do not import each other) -/

/-- Pull of the scalar: sqrt(gN) at low field, level at 1 a0. -/
def ps (y : ℝ) : ℝ := (y ^ (3/2 : ℝ) / (1 + y ^ (3/2 : ℝ))) ^ (1/3 : ℝ)

/-- Push of a Born-Infeld vector of strength c relative to gravity, level at the same 1 a0
(PREMISE: equal levels). -/
def pv (c y : ℝ) : ℝ := c * y / √(1 + c ^ 2 * y ^ 2)

/-- Sector Lagrangian measured from zero field, as a function of gN = y. -/
def Lam (c y : ℝ) : ℝ :=
  2 * ((1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) - 1 - (√(1 + c ^ 2 * y ^ 2) - 1) / c) + (ps y - pv c y) ^ 2

lemma ps_strictMono : StrictMonoOn ps (Ici 0) := by
  intro a ha b hb hab
  have ha' : (0:ℝ) ≤ a := ha
  have h1 : a ^ (3/2 : ℝ) < b ^ (3/2 : ℝ) := Real.rpow_lt_rpow ha' hab (by norm_num)
  have h0 : 0 ≤ a ^ (3/2 : ℝ) := Real.rpow_nonneg ha' _
  unfold ps
  apply Real.rpow_lt_rpow (by positivity) _ (by norm_num)
  rw [div_lt_div_iff₀ (by positivity) (by linarith)]
  nlinarith

lemma pv_hasDeriv (c y : ℝ) :
    HasDerivAt (pv c) (c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y := by
  have hpos : 0 < 1 + c ^ 2 * y ^ 2 := by positivity
  have hs : 0 < √(1 + c ^ 2 * y ^ 2) := Real.sqrt_pos.mpr hpos
  have hsq := Real.sq_sqrt hpos.le
  have hi : HasDerivAt (fun y : ℝ => 1 + c ^ 2 * y ^ 2) (c ^ 2 * (2 * y)) y := by
    simpa using ((hasDerivAt_pow 2 y).const_mul (c ^ 2)).const_add 1
  have h : HasDerivAt (pv c) _ y := ((hasDerivAt_id y).const_mul c).div (hi.sqrt hpos.ne') hs.ne'
  refine h.congr_deriv ?_
  simp only [id]
  generalize √(1 + c ^ 2 * y ^ 2) = S at *
  field_simp
  linear_combination c * hsq

lemma pv_strictMono {c : ℝ} (hc : 0 < c) : StrictMono (pv c) := by
  apply strictMono_of_deriv_pos
  intro y
  rw [(pv_hasDeriv c y).deriv]; positivity

lemma scalar_energy_hasDeriv {y : ℝ} (hy : 0 < y) :
    HasDerivAt (fun y : ℝ => (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ)) (ps y) y := by
  have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
  have hi : HasDerivAt (fun y : ℝ => 1 + y ^ (3/2 : ℝ)) ((3/2 : ℝ) * y ^ ((3/2 : ℝ) - 1)) y :=
    (Real.hasDerivAt_rpow_const (Or.inl hy.ne')).const_add 1
  have h := hi.rpow_const (p := (2/3 : ℝ)) (Or.inl (by positivity))
  convert h using 1
  have e1 : ((3/2 : ℝ) - 1) = 3/2 * (1/3) := by norm_num
  have e2 : ((2/3 : ℝ) - 1) = -(1/3) := by norm_num
  unfold ps
  rw [e1, e2, Real.rpow_mul hy.le, Real.div_rpow hu.le (by positivity),
    Real.rpow_neg (by positivity)]
  field_simp

lemma ps_differentiableAt {y : ℝ} (hy : 0 < y) : DifferentiableAt ℝ ps y := by
  have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
  have h1 : DifferentiableAt ℝ (fun y : ℝ => y ^ (3/2 : ℝ)) y :=
    (Real.hasDerivAt_rpow_const (Or.inl hy.ne')).differentiableAt
  unfold ps
  exact (h1.div (h1.const_add 1) (by positivity : (1:ℝ) + y ^ (3/2 : ℝ) ≠ 0)).rpow_const
    (Or.inl (by positivity : y ^ (3/2 : ℝ) / (1 + y ^ (3/2 : ℝ)) ≠ 0))

/-- dLam = 2 p dx with p = ps - pv and x = y + p: `Lam` really is the running value of
2 Int x(1-mu) dx along the law. -/
theorem Lam_is_running_delta {c y : ℝ} (hc : 0 < c) (hy : 0 < y) :
    HasDerivAt (Lam c)
      (2 * (ps y - pv c y) * deriv (fun t => t + (ps t - pv c t)) y) y := by
  have hpos : 0 < 1 + c ^ 2 * y ^ 2 := by positivity
  have hi : HasDerivAt (fun y : ℝ => 1 + c ^ 2 * y ^ 2) (c ^ 2 * (2 * y)) y := by
    simpa using ((hasDerivAt_pow 2 y).const_mul (c ^ 2)).const_add 1
  have hv : HasDerivAt (fun y : ℝ => (√(1 + c ^ 2 * y ^ 2) - 1) / c) (pv c y) y := by
    have h := ((hi.sqrt hpos.ne').sub_const 1).div_const c
    have e : pv c y = c ^ 2 * (2 * y) / (2 * √(1 + c ^ 2 * y ^ 2)) / c := by unfold pv; field_simp
    rw [e]; exact h
  have hp : HasDerivAt (fun t => ps t - pv c t) (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y :=
    (ps_differentiableAt hy).hasDerivAt.sub (pv_hasDeriv c y)
  have hx := (hasDerivAt_id y).add hp
  have hx' : deriv (fun t => t + (ps t - pv c t)) y
      = 1 + (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) := hx.deriv
  rw [hx']
  have h : HasDerivAt (Lam c) _ y :=
    (((((scalar_energy_hasDeriv hy).sub_const 1).sub hv).const_mul 2).add (hp.pow 2))
  refine h.congr_deriv ?_
  push_cast
  ring

lemma ps_tendsto : Tendsto ps atTop (𝓝 1) := by
  have h1 : Tendsto (fun y : ℝ => y ^ (3/2 : ℝ)) atTop atTop := tendsto_rpow_atTop (by norm_num)
  have h2 : Tendsto (fun u : ℝ => u / (1 + u)) atTop (𝓝 1) := by
    have h3 : Tendsto (fun u : ℝ => 1 - (1 + u)⁻¹) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub (tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_left _ 1 tendsto_id))
    rw [sub_zero] at h3
    refine h3.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with u hu
    have : 1 + u ≠ 0 := by positivity
    field_simp; ring
  have h4 := (h2.comp h1).rpow_const (p := (1/3 : ℝ)) (Or.inl one_ne_zero)
  rw [Real.one_rpow] at h4
  exact h4

/-- √(1+z²) - z → 0. -/
lemma sqrt_gap : Tendsto (fun z : ℝ => √(1 + z ^ 2) - z) atTop (𝓝 0) := by
  refine squeeze_zero' (g := fun z : ℝ => z⁻¹) ?_ ?_ tendsto_inv_atTop_zero
  · filter_upwards [eventually_gt_atTop 0] with z hz
    have : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
    linarith
  · filter_upwards [eventually_gt_atTop 0] with z hz
    have h : √(1 + z ^ 2) ≤ z + z⁻¹ := by
      rw [Real.sqrt_le_left (by positivity)]
      have e : (z + z⁻¹) ^ 2 = z ^ 2 + 2 + (z⁻¹) ^ 2 := by field_simp; ring
      rw [e]; nlinarith [sq_nonneg (z⁻¹)]
    linarith

lemma pv_tendsto {c : ℝ} (hc : 0 < c) : Tendsto (pv c) atTop (𝓝 1) := by
  have hz : Tendsto (fun y : ℝ => c * y) atTop atTop := tendsto_id.const_mul_atTop hc
  have h : Tendsto (fun z : ℝ => z / √(1 + z ^ 2)) atTop (𝓝 1) := by
    have h1 : Tendsto (fun z : ℝ => 1 - (√(1 + z ^ 2) - z)) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub sqrt_gap
    rw [sub_zero] at h1
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' h1 tendsto_const_nhds ?_ ?_
    · filter_upwards [eventually_gt_atTop 0] with z hz
      have hs : 1 ≤ √(1 + z ^ 2) := by rw [Real.one_le_sqrt]; nlinarith
      have hs2 : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
      rw [le_div_iff₀ (by linarith)]
      nlinarith
    · filter_upwards [eventually_gt_atTop 0] with z hz
      have hs2 : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
      rw [div_le_one (by linarith)]; exact hs2
  refine (h.comp hz).congr fun y => ?_
  simp only [Function.comp, pv, mul_pow]

/-- (1 + y^(3/2))^(2/3) - y → 0. -/
lemma scalar_energy_gap : Tendsto (fun y : ℝ => (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) - y) atTop (𝓝 0) := by
  have hlim : Tendsto (fun y : ℝ => y ^ (-(1/2) : ℝ)) atTop (𝓝 0) :=
    tendsto_rpow_neg_atTop (by norm_num)
  refine squeeze_zero' ?_ ?_ hlim
  · filter_upwards [eventually_gt_atTop 0] with y hy
    have h : (y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) ≤ (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) :=
      Real.rpow_le_rpow (by positivity) (by linarith) (by norm_num)
    rw [← Real.rpow_mul hy.le, show (3/2 : ℝ) * (2/3) = 1 by norm_num, Real.rpow_one] at h
    linarith
  · filter_upwards [eventually_gt_atTop 0] with y hy
    -- 1 + y^(3/2) = y^(3/2) (1 + t), t = y^(-3/2), and (1+t)^(2/3) ≤ 1 + (2/3) t
    have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
    have ht : 0 < y ^ (-(3/2) : ℝ) := Real.rpow_pos_of_pos hy _
    have e1 : 1 + y ^ (3/2 : ℝ) = y ^ (3/2 : ℝ) * (1 + y ^ (-(3/2) : ℝ)) := by
      rw [mul_add, mul_one, ← Real.rpow_add hy]; norm_num; ring
    have e2 : (y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) = y := by
      rw [← Real.rpow_mul hy.le, show (3/2 : ℝ) * (2/3) = 1 by norm_num, Real.rpow_one]
    have hB : (1 + y ^ (-(3/2) : ℝ)) ^ (2/3 : ℝ) ≤ 1 + 2/3 * y ^ (-(3/2) : ℝ) :=
      rpow_one_add_le_one_add_mul_self (by linarith) (by norm_num) (by norm_num)
    have e3 : y * y ^ (-(3/2) : ℝ) = y ^ (-(1/2) : ℝ) := by
      nth_rewrite 1 [← Real.rpow_one y]
      rw [← Real.rpow_add hy]; norm_num
    rw [e1, Real.mul_rpow hu.le (by positivity), e2]
    have h5 := mul_le_mul_of_nonneg_left hB hy.le
    have h6 : 0 < y ^ (-(1/2) : ℝ) := Real.rpow_pos_of_pos hy _
    nlinarith

theorem Lam_limit {c : ℝ} (hc : 0 < c) : Tendsto (Lam c) atTop (𝓝 (2 * (1 / c - 1))) := by
  have hz : Tendsto (fun y : ℝ => c * y) atTop atTop := tendsto_id.const_mul_atTop hc
  have h1 := (sqrt_gap.comp hz).div_const c
  have h2 := ps_tendsto.sub (pv_tendsto hc)
  have h := ((((scalar_energy_gap.sub h1).add_const (1 / c - 1)).const_mul 2).add (h2.pow 2))
  have e : (2 * (0 - 0 / c + (1 / c - 1)) + (1 - 1) ^ 2 : ℝ) = 2 * (1 / c - 1) := by ring
  rw [e] at h
  refine h.congr fun y => ?_
  simp only [Lam, Function.comp, mul_pow]
  field_simp
  ring

/-! ## B. The same model with the level A kept visible, end to end -/

/-- Scalar pull: sqrt(gN) at low field, level A. -/
def psL (A y : ℝ) : ℝ := A * ((y / A ^ 2) ^ (3/2 : ℝ) / (1 + (y / A ^ 2) ^ (3/2 : ℝ))) ^ (1/3 : ℝ)

/-- Born-Infeld vector push of strength c, level A.  PREMISE: same level A as the scalar. -/
def pvL (A c y : ℝ) : ℝ := c * y / √(1 + (c * y / A) ^ 2)

/-- Sector Lagrangian measured from zero field, as a function of gN = y. -/
def LamL (A c y : ℝ) : ℝ :=
  2 * (A ^ 3 * ((1 + (y / A ^ 2) ^ (3/2 : ℝ)) ^ (2/3 : ℝ) - 1)
      - A ^ 2 / c * (√(1 + (c * y / A) ^ 2) - 1)) + (psL A y - pvL A c y) ^ 2

/-- PREMISES P1 and P2 (not proved here): the sector Lagrangian runs from the vacuum value to zero, so its total change is
8 pi / kappa^2 in units a0^2/(8 pi G). -/
def P1P2 (kappa : ℝ) (L : ℝ → ℝ) : Prop := Tendsto L atTop (𝓝 (8 * Real.pi / kappa ^ 2))

lemma psL_eq (A y : ℝ) : psL A y = A * ps (y / A ^ 2) := rfl

lemma arg_eq {A : ℝ} (hA : 0 < A) (c y : ℝ) : c * y / A = c * A * (y / A ^ 2) := by field_simp

lemma pvL_eq {A : ℝ} (hA : 0 < A) (c y : ℝ) : pvL A c y = A * pv (c * A) (y / A ^ 2) := by
  have h : (c * y / A) ^ 2 = (c * A) ^ 2 * (y / A ^ 2) ^ 2 := by rw [arg_eq hA]; ring
  unfold pvL pv
  rw [h]; field_simp

lemma LamL_eq {A c : ℝ} (hA : 0 < A) (hc : 0 < c) (y : ℝ) :
    LamL A c y = A ^ 3 * Lam (c * A) (y / A ^ 2)
      + (A ^ 2 - A ^ 3) * (ps (y / A ^ 2) - pv (c * A) (y / A ^ 2)) ^ 2 := by
  have h : (c * y / A) ^ 2 = (c * A) ^ 2 * (y / A ^ 2) ^ 2 := by rw [arg_eq hA]; ring
  unfold LamL Lam
  rw [psL_eq, pvL_eq hA, h]; field_simp; ring

/-- dLam = 2 p dx with p = psL - pvL and x = y + p, for any level A. -/
theorem LamL_is_running_delta {A c y : ℝ} (hA : 0 < A) (hc : 0 < c) (hy : 0 < y) :
    HasDerivAt (LamL A c)
      (2 * (psL A y - pvL A c y) * deriv (fun t => t + (psL A t - pvL A c t)) y) y := by
  have hz : 0 < y / A ^ 2 := by positivity
  have hs : HasDerivAt (fun t : ℝ => t / A ^ 2) (1 / A ^ 2) y := (hasDerivAt_id y).div_const _
  have hE1 : HasDerivAt (fun t : ℝ => (1 + (t / A ^ 2) ^ (3/2 : ℝ)) ^ (2/3 : ℝ))
      (ps (y / A ^ 2) * (1 / A ^ 2)) y := 
    HasDerivAt.comp (h₂ := fun z : ℝ => (1 + z ^ (3/2 : ℝ)) ^ (2/3 : ℝ)) y (scalar_energy_hasDeriv hz) hs
  have hpos : 0 < 1 + (c * y / A) ^ 2 := by positivity
  have hi : HasDerivAt (fun t : ℝ => 1 + (c * t / A) ^ 2) (2 * (c * y / A) * (c / A)) y := by
    have h := (((hasDerivAt_id y).const_mul c).div_const A).pow 2 |>.const_add 1
    refine h.congr_deriv ?_
    simp
  have hE2 : HasDerivAt (fun t : ℝ => √(1 + (c * t / A) ^ 2)) (c / A ^ 2 * pvL A c y) y := by
    refine (hi.sqrt hpos.ne').congr_deriv ?_
    unfold pvL; field_simp
  have hd1 : HasDerivAt (psL A) (A * (deriv ps (y / A ^ 2) * (1 / A ^ 2))) y :=
    (HasDerivAt.comp (h₂ := ps) y (ps_differentiableAt hz).hasDerivAt hs).const_mul A
  have hd2 : DifferentiableAt ℝ (pvL A c) y := by
    unfold pvL
    exact ((differentiableAt_id.const_mul c)).div (hi.sqrt hpos.ne').differentiableAt
      (Real.sqrt_pos.mpr hpos).ne'
  have hp := hd1.differentiableAt.hasDerivAt.sub hd2.hasDerivAt
  have hx : deriv (fun t => t + (psL A t - pvL A c t)) y
      = 1 + (deriv (psL A) y - deriv (pvL A c) y) := ((hasDerivAt_id y).add hp).deriv
  rw [hx]
  have h : HasDerivAt (LamL A c) _ y :=
    ((((hE1.sub_const 1).const_mul (A ^ 3)).sub ((hE2.sub_const 1).const_mul (A ^ 2 / c))).const_mul 2).add
      (hp.pow 2)
  refine h.congr_deriv ?_
  have e : A ^ 3 * (ps (y / A ^ 2) * (1 / A ^ 2)) = psL A y := by rw [psL_eq]; field_simp
  have e2 : A ^ 2 / c * (c / A ^ 2 * pvL A c y) = pvL A c y := by field_simp
  rw [e, e2]
  simp only [Pi.sub_apply]
  push_cast
  ring

/-- Total change of the sector Lagrangian: Delta = 2 (A^2/c - A^3). -/
theorem LamL_limit {A c : ℝ} (hA : 0 < A) (hc : 0 < c) :
    Tendsto (LamL A c) atTop (𝓝 (2 * (A ^ 2 / c - A ^ 3))) := by
  have hz : Tendsto (fun y : ℝ => y / A ^ 2) atTop atTop := tendsto_id.atTop_div_const (by positivity)
  have hcA : 0 < c * A := by positivity
  have h1 := ((Lam_limit hcA).comp hz).const_mul (A ^ 3)
  have h2 := (((ps_tendsto.sub (pv_tendsto hcA)).pow 2).comp hz).const_mul (A ^ 2 - A ^ 3)
  have h := h1.add h2
  have e : A ^ 3 * (2 * (1 / (c * A) - 1)) + (A ^ 2 - A ^ 3) * (1 - 1) ^ 2 = 2 * (A ^ 2 / c - A ^ 3) := by
    field_simp; ring
  rw [e] at h
  exact h.congr fun y => (LamL_eq hA hc y).symm

/-- The low-field law sqrt(gN a0) holds for every level A: psL / sqrt y tends to 1. -/
theorem psL_deep_field {A : ℝ} (hA : 0 < A) : Tendsto (fun y => psL A y / √y) (𝓝[>] 0) (𝓝 1) := by
  have hz : Tendsto (fun y : ℝ => (1 / (1 + (y / A ^ 2) ^ (3/2 : ℝ))) ^ (1/3 : ℝ)) (𝓝[>] 0) (𝓝 1) := by
    have hc : ContinuousAt (fun y : ℝ => (1 / (1 + (y / A ^ 2) ^ (3/2 : ℝ))) ^ (1/3 : ℝ)) 0 := by
      have h1 : ContinuousAt (fun y : ℝ => (y / A ^ 2) ^ (3/2 : ℝ)) 0 :=
        (continuousAt_id.div_const _).rpow_const (Or.inr (by norm_num))
      refine (continuousAt_const.div (continuousAt_const.add h1) ?_).rpow_const (Or.inr (by norm_num))
      show (1:ℝ) + (0 / A ^ 2) ^ (3/2 : ℝ) ≠ 0
      rw [zero_div, Real.zero_rpow (by norm_num)]; norm_num
    have h := hc.tendsto
    rw [zero_div, Real.zero_rpow (by norm_num), add_zero, div_one, Real.one_rpow] at h
    exact h.mono_left nhdsWithin_le_nhds
  refine hz.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have hu : 0 < y / A ^ 2 := by positivity
  have hs : 0 < √y := Real.sqrt_pos.mpr hy'
  have hA2 : √(A ^ 2) = A := Real.sqrt_sq hA.le
  have e : ((y / A ^ 2) ^ (3/2 : ℝ)) ^ (1/3 : ℝ) = √y / A := by
    rw [← Real.rpow_mul hu.le, show (3/2 : ℝ) * (1/3) = 1/2 by norm_num, ← Real.sqrt_eq_rpow,
      Real.sqrt_div' _ (by positivity), hA2]
  have hp : 0 < (y / A ^ 2) ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hu _
  unfold psL
  rw [Real.div_rpow hp.le (by positivity), Real.div_rpow zero_le_one (by positivity), Real.one_rpow, e]
  field_simp

/-- **kappa from c and A**: under P1 and P2, kappa^2 A^2 (1 - c A) = 4 pi c. -/
theorem kappa_of_c_and_level {A c kappa : ℝ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : kappa ^ 2 * (A ^ 2 * (1 - c * A)) = 4 * Real.pi * c := by
  have h := tendsto_nhds_unique hP (LamL_limit hA hc)
  field_simp at h
  nlinarith [h]

/-- Converse: the algebraic relation gives P1 and P2. -/
lemma P1P2_of_relation {A c kappa : ℝ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < kappa)
    (h : kappa ^ 2 * (A ^ 2 * (1 - c * A)) = 4 * Real.pi * c) : P1P2 kappa (LamL A c) := by
  have e : 2 * (A ^ 2 / c - A ^ 3) = 8 * Real.pi / kappa ^ 2 := by
    field_simp
    nlinarith [h]
  unfold P1P2
  rw [← e]; exact LamL_limit hA hc

/-! ## C. Can kappa be exactly 1/2? -/

/-- **Rational couplings never give a rational kappa.**  c and A rational, P1 and P2: kappa is not rational. -/
theorem rational_c_no_rational_kappa {A c k : ℚ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < k) :
    ¬ P1P2 (k : ℝ) (LamL (A : ℝ) (c : ℝ)) := by
  intro hP
  have h := kappa_of_c_and_level (by exact_mod_cast hA) (by exact_mod_cast hc) (by exact_mod_cast hk) hP
  have hc' : (c : ℝ) ≠ 0 := by exact_mod_cast hc.ne'
  refine irrational_pi ⟨k ^ 2 * (A ^ 2 * (1 - c * A)) / (4 * c), ?_⟩
  push_cast
  rw [h]; field_simp

/-- The requested case: level 1, c rational, kappa^2 = 4 pi c/(1 - c).  kappa = 1/2 is impossible. -/
theorem rational_c_kappa_ne_half {c : ℚ} {kappa : ℝ}
    (h : kappa ^ 2 = 4 * Real.pi * c / (1 - c)) : kappa ≠ 1 / 2 := by
  intro hk
  rw [hk] at h
  have h1 : (1 - (c : ℝ)) ≠ 0 := by intro h0; rw [h0] at h; norm_num at h
  have h2 : (c : ℝ) ≠ 0 := by intro h0; rw [h0] at h; norm_num at h
  rw [eq_div_iff h1] at h
  refine irrational_pi ⟨(1 - c) / (16 * c), ?_⟩
  push_cast
  rw [div_eq_iff (by positivity)]
  linarith

/-- Charge quantisation in canonical units, c = r/(4 pi) with r rational (r = 1: C6, r = 1/4: M4): never 1/2. -/
theorem charge_c_kappa_ne_half {r : ℚ} {kappa : ℝ}
    (h : kappa ^ 2 * (1 - r / (4 * Real.pi)) = 4 * Real.pi * (r / (4 * Real.pi))) : kappa ≠ 1 / 2 := by
  intro hk
  have hpi := Real.pi_pos
  rw [hk] at h
  field_simp at h
  have h4 : (1 - 4 * (r : ℝ)) * (4 * Real.pi) = r := by linarith
  have h1 : (1 - 4 * (r : ℝ)) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h4; rw [← h4] at h0; norm_num at h0
  refine irrational_pi ⟨r / (4 * (1 - 4 * r)), ?_⟩
  push_cast
  rw [div_eq_iff (by simpa using h1)]
  linarith

/-- 1/c = r + q pi with r, q rational (level 1): kappa = 1/2 exactly for r = 1 and q = 16, and for nothing else. -/
theorem affine_pi_half_iff {r q : ℚ} :
    (1 / 2 : ℝ) ^ 2 * ((r + q * Real.pi) - 1) = 4 * Real.pi ↔ r = 1 ∧ q = 16 := by
  constructor
  · intro h
    have h1 : ((q : ℝ) - 16) * Real.pi = 1 - r := by linarith
    by_cases hq : q = 16
    · refine ⟨?_, hq⟩
      rw [hq] at h1; push_cast at h1
      have : (r : ℝ) = 1 := by linarith
      exact_mod_cast this
    · exfalso
      have hq' : (q : ℝ) - 16 ≠ 0 := by
        intro h0; apply hq; have : (q : ℝ) = 16 := by linarith
        exact_mod_cast this
      refine irrational_pi ⟨(1 - r) / (q - 16), ?_⟩
      push_cast
      rw [div_eq_iff hq']; linarith
  · rintro ⟨rfl, rfl⟩
    push_cast; ring

/-- Algebraic c and A (for example c = 4 - 2 sqrt 3) and an algebraic kappa.
PREMISE `hT`: pi is transcendental (Lindemann 1882, a proved theorem, not in the pinned Mathlib). -/
theorem algebraic_c_no_algebraic_kappa (hT : Transcendental ℚ Real.pi) {A c k : ℝ}
    (hAa : IsAlgebraic ℚ A) (hca : IsAlgebraic ℚ c) (hka : IsAlgebraic ℚ k)
    (hA : 0 < A) (hc : 0 < c) (hk : 0 < k) : ¬ P1P2 k (LamL A c) := by
  intro hP
  have h := kappa_of_c_and_level hA hc hk hP
  apply hT
  have e : Real.pi = k ^ 2 * (A ^ 2 * (1 - c * A)) * (4 * c)⁻¹ := by
    rw [h]; field_simp
  rw [e]
  have h4 : IsAlgebraic ℚ (4 : ℝ) := by
    have := isAlgebraic_algebraMap (R := ℚ) (A := ℝ) (4 : ℚ)
    simpa using this
  exact ((hka.pow 2).mul ((hAa.pow 2).mul (isAlgebraic_one.sub (hca.mul hAa)))).mul (h4.mul hca).inv

/-! ## D. The level A is a second free number -/

lemma cubic_bound {t : ℝ} (ht : 0 < t) : t ^ 2 * (1 - t) ≤ 4 / 27 := by
  nlinarith [mul_nonneg (sq_nonneg (t - 2/3)) (by linarith : (0:ℝ) ≤ t + 1/3)]

/-- **Floor**: whatever the level, kappa^2 >= 27 pi c^3. -/
theorem level_floor {A c kappa : ℝ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : 27 * Real.pi * c ^ 3 ≤ kappa ^ 2 := by
  have h := kappa_of_c_and_level hA hc hk hP
  have hb := cubic_bound (t := c * A) (by positivity)
  have e : kappa ^ 2 * ((c * A) ^ 2 * (1 - c * A)) = 4 * Real.pi * c ^ 3 := by
    linear_combination c ^ 2 * h
  nlinarith [mul_le_mul_of_nonneg_left hb (sq_nonneg kappa)]

/-- No level rescues a vector with c >= 0.182: kappa stays above the window 0.47 to 0.71.  This covers the no-force,
supergravity and circle values, all of which are above 0.5. -/
theorem strong_vector_misses {A c kappa : ℝ} (hA : 0 < A) (hc : 0.182 ≤ c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : 0.71 < kappa := by
  have hc0 : 0 < c := by linarith
  have h := level_floor hA hc0 hk hP
  have h3 : (0.182 : ℝ) ^ 3 ≤ c ^ 3 := pow_le_pow_left₀ (by norm_num) hc 3
  by_contra hn
  push Not at hn
  have : kappa ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.le hn 2
  nlinarith [Real.pi_gt_d2]

/-- **No selection**: for every kappa > 0 and EVERY strength c below the floor there is a level A that gives this kappa.
So fixing c alone fixes nothing. -/
theorem level_no_selection {c kappa : ℝ} (hc : 0 < c) (hk : 0 < kappa)
    (h : 27 * Real.pi * c ^ 3 ≤ kappa ^ 2) : ∃ A, 0 < A ∧ c * A < 1 ∧ P1P2 kappa (LamL A c) := by
  have hpi := Real.pi_pos
  have hcont : ContinuousOn (fun t : ℝ => t ^ 2 * (1 - t)) (Icc 0 (2/3)) := by fun_prop
  have hv : 4 * Real.pi * c ^ 3 / kappa ^ 2 ∈
      Icc ((fun t : ℝ => t ^ 2 * (1 - t)) 0) ((fun t : ℝ => t ^ 2 * (1 - t)) (2/3)) := by
    constructor
    · simp only; norm_num; positivity
    · simp only; rw [div_le_iff₀ (by positivity)]; nlinarith
  obtain ⟨t, ht, hte⟩ := intermediate_value_Icc (by norm_num : (0:ℝ) ≤ 2/3) hcont hv
  simp only at hte
  have hpos : 0 < 4 * Real.pi * c ^ 3 / kappa ^ 2 := by positivity
  have ht0 : 0 < t := by
    rcases ht.1.lt_or_eq with h0 | h0
    · exact h0
    · rw [← hte, ← h0] at hpos; norm_num at hpos
  have ec : c * (t / c) = t := by field_simp
  refine ⟨t / c, by positivity, by rw [ec]; linarith [ht.2], ?_⟩
  refine P1P2_of_relation (by positivity) hc hk ?_
  rw [ec]
  rw [eq_div_iff (by positivity)] at hte
  field_simp
  linarith

/-! ## E. What can fix the equal level -/

/-- **P1 itself forces equal levels.**  If the scalar pull tends to a, the vector push to b, and the vacuum integral of the
extra pull p = p_s - p_v over the total pull x is finite, then a = b. -/
theorem finite_vacuum_forces_equal_level {p_s p_v : ℝ → ℝ} {a b : ℝ}
    (hs : Tendsto p_s atTop (𝓝 a)) (hv : Tendsto p_v atTop (𝓝 b))
    (hI : IntegrableOn (fun x => p_s x - p_v x) (Ioi 0)) : a = b := by
  have hAt : IntegrableAtFilter (fun x => p_s x - p_v x) atTop volume :=
    ⟨Ioi 0, Ioi_mem_atTop 0, hI⟩
  have h0 := hAt.eq_zero_of_tendsto (fun s hs' => by
    obtain ⟨m, hm⟩ := mem_atTop_sets.mp hs'
    refine top_unique ?_
    calc (⊤ : ENNReal) = volume (Ici m) := by simp
      _ ≤ volume s := measure_mono hm) (hs.sub hv)
  linarith

/-- **A symmetry that maps one field's law into the other's cannot do it.**  If the scalar pull is the vector push up to
rescaling (p_s(y) = a p_v(b y)) and the vector is linear at low field, then p_s / sqrt y goes to 0: the law sqrt(gN a0) is lost. -/
theorem same_law_no_deep_field {p_s p_v : ℝ → ℝ} {a b c : ℝ} (hb : 0 < b)
    (hv : Tendsto (fun y => p_v y / y) (𝓝[>] 0) (𝓝 c)) (hrel : ∀ y, 0 < y → p_s y = a * p_v (b * y)) :
    Tendsto (fun y => p_s y / √y) (𝓝[>] 0) (𝓝 0) := by
  have hsc : Tendsto (fun y : ℝ => b * y) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun y : ℝ => b * y) (𝓝 0) (𝓝 (b * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with y hy
      exact mul_pos hb hy
  have hq : Tendsto (fun y : ℝ => √y) (𝓝[>] 0) (𝓝 0) := by
    have := (Real.continuous_sqrt.tendsto 0); rw [Real.sqrt_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  have h := ((hv.comp hsc).const_mul (a * b)).mul hq
  rw [mul_zero] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have hs : 0 < √y := Real.sqrt_pos.mpr hy'
  have e : y = √y * √y := (Real.mul_self_sqrt hy'.le).symm
  rw [hrel y hy']
  simp only [Function.comp]
  rw [eq_div_iff hs.ne', mul_assoc, ← e]
  field_simp

/-- **One brane (C2).**  PREMISES: L = -T R with R^2 = 1 + f^2 - v^2 (parallel gradients f of the scalar, v of the
potential), so the flux laws are f = q_s y R, v = q_v y R.  Then the net pull is (q_s^2 - q_v^2) y / sqrt(1 + (q_v^2 - q_s^2) y^2):
linear at low field, and zero when the strengths are equal. -/
theorem one_brane {qs qv y f v R : ℝ} (hR : 0 < R) (hR2 : R ^ 2 = 1 + f ^ 2 - v ^ 2)
    (hf : f = qs * y * R) (hv : v = qv * y * R) :
    0 < 1 + (qv ^ 2 - qs ^ 2) * y ^ 2 ∧
      qs * f - qv * v = (qs ^ 2 - qv ^ 2) * y / √(1 + (qv ^ 2 - qs ^ 2) * y ^ 2) := by
  have h : R ^ 2 * (1 + (qv ^ 2 - qs ^ 2) * y ^ 2) = 1 := by
    rw [hf, hv] at hR2; linear_combination hR2
  have hpos : 0 < 1 + (qv ^ 2 - qs ^ 2) * y ^ 2 := by
    by_contra hn; push Not at hn
    nlinarith [mul_nonneg (sq_nonneg R) (neg_nonneg.mpr hn)]
  refine ⟨hpos, ?_⟩
  have hs : R * √(1 + (qv ^ 2 - qs ^ 2) * y ^ 2) = 1 := by
    rw [← Real.sqrt_sq hR.le, ← Real.sqrt_mul (sq_nonneg R), h, Real.sqrt_one]
  rw [eq_div_iff (Real.sqrt_pos.mpr hpos).ne', hf, hv]
  linear_combination (qs ^ 2 - qv ^ 2) * y * hs

/-- **One critical field for two separate fields (C9).**  Levels sqrt(c_s) b and sqrt(c_v) b: equal only when c_s = c_v,
and then the two pulls cancel at every field. -/
theorem common_critical_field {cs cv b : ℝ} (hs : 0 < cs) (hv : 0 < cv) (hb : 0 < b)
    (h : √cs * b = √cv * b) (y : ℝ) :
    cs * y / √(1 + cs * y ^ 2 / b ^ 2) - cv * y / √(1 + cv * y ^ 2 / b ^ 2) = 0 := by
  have h1 : √cs = √cv := mul_right_cancel₀ hb.ne' h
  have h2 : cs = cv := (Real.sqrt_inj hs.le hv.le).mp h1
  rw [h2, sub_self]

/-! ## F. Fixed couplings -/

/-- No force between equal bodies (C1): 1 + alpha^2 = c.  At level 1 no kappa > 0 satisfies P1 and P2. -/
theorem no_force_no_kappa {alpha c kappa : ℝ} (hk : 0 < kappa) (hnf : 1 + alpha ^ 2 - c = 0) :
    ¬ P1P2 kappa (LamL 1 c) := by
  intro hP
  have hc : 0 < c := by nlinarith [sq_nonneg alpha]
  have h := kappa_of_c_and_level one_pos hc hk hP
  have h1 : 1 - c ≤ 0 := by nlinarith [sq_nonneg alpha]
  have h2 : 0 < 4 * Real.pi * c := by positivity
  nlinarith [mul_nonneg (sq_nonneg kappa) (neg_nonneg.mpr h1)]

/-- Momentum per rest energy of a body on a circle: (1, s) along (time, circle).  Signature (-, +). -/
def mom (s : ℝ) : Fin 2 → ℝ := ![1, s]
def sig : Fin 2 → ℝ := ![-1, 1]

/-- PREMISE: static one-graviton exchange in D = 5 between equal bodies, T.T - (tr T)^2/(D-2), T_MN = p_M p_N, divided by the value
1/2 of four-dimensional Einstein gravity alone. -/
def exch5 (s : ℝ) : ℝ :=
  2 * ((∑ i, ∑ j, sig i * sig j * (mom s i * mom s j) ^ 2) - (∑ i, sig i * (mom s i) ^ 2) ^ 2 / 3)

/-- **Kaluza-Klein (C7).**  Gravity 1, scalar (1 + 2 s^2)^2/3, vector 4 s^2; the sum vanishes at s = 1, where c = 4. -/
theorem circle_split (s : ℝ) :
    exch5 s = 1 + (1 + 2 * s ^ 2) ^ 2 / 3 - 4 * s ^ 2 ∧ exch5 s = 4 / 3 * (1 - s ^ 2) ^ 2 := by
  constructor <;> (simp [exch5, mom, sig, Fin.sum_univ_two]; ring)

/-- **M1.**  A common tilt for which scalar and vector cancel: c = 4 s^2 = 4 - 2 sqrt 3. -/
theorem circle_common_tilt {s : ℝ} (hs : s ^ 2 ≤ 1) (h : (1 + 2 * s ^ 2) ^ 2 / 3 = 4 * s ^ 2) :
    4 * s ^ 2 = 4 - 2 * √3 := by
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h0 : 0 < √3 := Real.sqrt_pos.mpr (by norm_num)
  have h1 : (2 * (1 - s ^ 2)) ^ 2 = √3 ^ 2 := by rw [h3]; nlinarith
  have h2 : 2 * (1 - s ^ 2) = √3 := by
    exact (pow_left_inj₀ (by linarith) h0.le (by norm_num)).mp h1
  linarith

/-- M1 misses for every level A. -/
theorem circle_common_tilt_misses {s A kappa : ℝ} (hs : s ^ 2 ≤ 1)
    (h : (1 + 2 * s ^ 2) ^ 2 / 3 = 4 * s ^ 2) (hA : 0 < A) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A (4 * s ^ 2))) : 0.71 < kappa := by
  refine strong_vector_misses hA ?_ hk hP
  rw [circle_common_tilt hs h]
  have : √3 ≤ 1.75 := by rw [Real.sqrt_le_left (by norm_num)]; norm_num
  linarith

/-! ## Wrong twins: one per main theorem.  Each must fail; everything above is the true file. -/

theorem LamL_is_running_delta_MUT {A c y : ℝ} (hA : 0 < A) (hc : 0 < c) (hy : 0 < y) :
    HasDerivAt (LamL A c)
      (3 * (psL A y - pvL A c y) * deriv (fun t => t + (psL A t - pvL A c t)) y) y := by
  have hz : 0 < y / A ^ 2 := by positivity
  have hs : HasDerivAt (fun t : ℝ => t / A ^ 2) (1 / A ^ 2) y := (hasDerivAt_id y).div_const _
  have hE1 : HasDerivAt (fun t : ℝ => (1 + (t / A ^ 2) ^ (3/2 : ℝ)) ^ (2/3 : ℝ))
      (ps (y / A ^ 2) * (1 / A ^ 2)) y := 
    HasDerivAt.comp (h₂ := fun z : ℝ => (1 + z ^ (3/2 : ℝ)) ^ (2/3 : ℝ)) y (scalar_energy_hasDeriv hz) hs
  have hpos : 0 < 1 + (c * y / A) ^ 2 := by positivity
  have hi : HasDerivAt (fun t : ℝ => 1 + (c * t / A) ^ 2) (2 * (c * y / A) * (c / A)) y := by
    have h := (((hasDerivAt_id y).const_mul c).div_const A).pow 2 |>.const_add 1
    refine h.congr_deriv ?_
    simp
  have hE2 : HasDerivAt (fun t : ℝ => √(1 + (c * t / A) ^ 2)) (c / A ^ 2 * pvL A c y) y := by
    refine (hi.sqrt hpos.ne').congr_deriv ?_
    unfold pvL; field_simp
  have hd1 : HasDerivAt (psL A) (A * (deriv ps (y / A ^ 2) * (1 / A ^ 2))) y :=
    (HasDerivAt.comp (h₂ := ps) y (ps_differentiableAt hz).hasDerivAt hs).const_mul A
  have hd2 : DifferentiableAt ℝ (pvL A c) y := by
    unfold pvL
    exact ((differentiableAt_id.const_mul c)).div (hi.sqrt hpos.ne').differentiableAt
      (Real.sqrt_pos.mpr hpos).ne'
  have hp := hd1.differentiableAt.hasDerivAt.sub hd2.hasDerivAt
  have hx : deriv (fun t => t + (psL A t - pvL A c t)) y
      = 1 + (deriv (psL A) y - deriv (pvL A c) y) := ((hasDerivAt_id y).add hp).deriv
  rw [hx]
  have h : HasDerivAt (LamL A c) _ y :=
    ((((hE1.sub_const 1).const_mul (A ^ 3)).sub ((hE2.sub_const 1).const_mul (A ^ 2 / c))).const_mul 2).add
      (hp.pow 2)
  refine h.congr_deriv ?_
  have e : A ^ 3 * (ps (y / A ^ 2) * (1 / A ^ 2)) = psL A y := by rw [psL_eq]; field_simp
  have e2 : A ^ 2 / c * (c / A ^ 2 * pvL A c y) = pvL A c y := by field_simp
  rw [e, e2]
  simp only [Pi.sub_apply]
  push_cast
  ring

theorem LamL_limit_MUT {A c : ℝ} (hA : 0 < A) (hc : 0 < c) :
    Tendsto (LamL A c) atTop (𝓝 (2 * (A ^ 2 / c - A ^ 2))) := by
  have hz : Tendsto (fun y : ℝ => y / A ^ 2) atTop atTop := tendsto_id.atTop_div_const (by positivity)
  have hcA : 0 < c * A := by positivity
  have h1 := ((Lam_limit hcA).comp hz).const_mul (A ^ 3)
  have h2 := (((ps_tendsto.sub (pv_tendsto hcA)).pow 2).comp hz).const_mul (A ^ 2 - A ^ 3)
  have h := h1.add h2
  have e : A ^ 3 * (2 * (1 / (c * A) - 1)) + (A ^ 2 - A ^ 3) * (1 - 1) ^ 2 = 2 * (A ^ 2 / c - A ^ 3) := by
    field_simp; ring
  rw [e] at h
  exact h.congr fun y => (LamL_eq hA hc y).symm

theorem psL_deep_field_MUT {A : ℝ} (hA : 0 < A) : Tendsto (fun y => psL A y / √y) (𝓝[>] 0) (𝓝 2) := by
  have hz : Tendsto (fun y : ℝ => (1 / (1 + (y / A ^ 2) ^ (3/2 : ℝ))) ^ (1/3 : ℝ)) (𝓝[>] 0) (𝓝 1) := by
    have hc : ContinuousAt (fun y : ℝ => (1 / (1 + (y / A ^ 2) ^ (3/2 : ℝ))) ^ (1/3 : ℝ)) 0 := by
      have h1 : ContinuousAt (fun y : ℝ => (y / A ^ 2) ^ (3/2 : ℝ)) 0 :=
        (continuousAt_id.div_const _).rpow_const (Or.inr (by norm_num))
      refine (continuousAt_const.div (continuousAt_const.add h1) ?_).rpow_const (Or.inr (by norm_num))
      show (1:ℝ) + (0 / A ^ 2) ^ (3/2 : ℝ) ≠ 0
      rw [zero_div, Real.zero_rpow (by norm_num)]; norm_num
    have h := hc.tendsto
    rw [zero_div, Real.zero_rpow (by norm_num), add_zero, div_one, Real.one_rpow] at h
    exact h.mono_left nhdsWithin_le_nhds
  refine hz.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have hu : 0 < y / A ^ 2 := by positivity
  have hs : 0 < √y := Real.sqrt_pos.mpr hy'
  have hA2 : √(A ^ 2) = A := Real.sqrt_sq hA.le
  have e : ((y / A ^ 2) ^ (3/2 : ℝ)) ^ (1/3 : ℝ) = √y / A := by
    rw [← Real.rpow_mul hu.le, show (3/2 : ℝ) * (1/3) = 1/2 by norm_num, ← Real.sqrt_eq_rpow,
      Real.sqrt_div' _ (by positivity), hA2]
  have hp : 0 < (y / A ^ 2) ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hu _
  unfold psL
  rw [Real.div_rpow hp.le (by positivity), Real.div_rpow zero_le_one (by positivity), Real.one_rpow, e]
  field_simp

theorem kappa_of_c_and_level_MUT {A c kappa : ℝ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : kappa ^ 2 * (A ^ 2 * (1 - c * A)) = 2 * Real.pi * c := by
  have h := tendsto_nhds_unique hP (LamL_limit hA hc)
  field_simp at h
  nlinarith [h]

theorem rational_c_no_rational_kappa_MUT {A c k : ℚ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < k) :
    ¬ P1P2 (√((k : ℝ) * Real.pi)) (LamL (A : ℝ) (c : ℝ)) := by
  intro hP
  have h := kappa_of_c_and_level (by exact_mod_cast hA) (by exact_mod_cast hc) (by exact_mod_cast hk) hP
  have hc' : (c : ℝ) ≠ 0 := by exact_mod_cast hc.ne'
  refine irrational_pi ⟨k ^ 2 * (A ^ 2 * (1 - c * A)) / (4 * c), ?_⟩
  push_cast
  rw [h]; field_simp

theorem rational_c_kappa_ne_half_MUT {c : ℚ} {kappa : ℝ}
    (h : kappa ^ 2 = 4 * c / (1 - c)) : kappa ≠ 1 / 2 := by
  intro hk
  rw [hk] at h
  have h1 : (1 - (c : ℝ)) ≠ 0 := by intro h0; rw [h0] at h; norm_num at h
  have h2 : (c : ℝ) ≠ 0 := by intro h0; rw [h0] at h; norm_num at h
  rw [eq_div_iff h1] at h
  refine irrational_pi ⟨(1 - c) / (16 * c), ?_⟩
  push_cast
  rw [div_eq_iff (by positivity)]
  linarith

theorem charge_c_kappa_ne_half_MUT {r : ℚ} {kappa : ℝ}
    (h : kappa ^ 2 * (1 - r) = 4 * (r : ℝ)) : kappa ≠ 1 / 2 := by
  intro hk
  have hpi := Real.pi_pos
  rw [hk] at h
  field_simp at h
  have h4 : (1 - 4 * (r : ℝ)) * (4 * Real.pi) = r := by linarith
  have h1 : (1 - 4 * (r : ℝ)) ≠ 0 := by
    intro h0; rw [h0, zero_mul] at h4; rw [← h4] at h0; norm_num at h0
  refine irrational_pi ⟨r / (4 * (1 - 4 * r)), ?_⟩
  push_cast
  rw [div_eq_iff (by simpa using h1)]
  linarith

theorem affine_pi_half_iff_MUT {r q : ℚ} :
    (1 / 2 : ℝ) ^ 2 * ((r + q * Real.pi) - 1) = 4 * Real.pi ↔ r = 1 ∧ q = 15 := by
  constructor
  · intro h
    have h1 : ((q : ℝ) - 16) * Real.pi = 1 - r := by linarith
    by_cases hq : q = 16
    · refine ⟨?_, hq⟩
      rw [hq] at h1; push_cast at h1
      have : (r : ℝ) = 1 := by linarith
      exact_mod_cast this
    · exfalso
      have hq' : (q : ℝ) - 16 ≠ 0 := by
        intro h0; apply hq; have : (q : ℝ) = 16 := by linarith
        exact_mod_cast this
      refine irrational_pi ⟨(1 - r) / (q - 16), ?_⟩
      push_cast
      rw [div_eq_iff hq']; linarith
  · rintro ⟨rfl, rfl⟩
    push_cast; ring

theorem algebraic_c_no_algebraic_kappa_MUT (hT : Transcendental ℚ Real.pi) {A c k : ℝ}
    (hAa : IsAlgebraic ℚ A) (hca : IsAlgebraic ℚ c) (hka : IsAlgebraic ℚ (k ^ 2 / Real.pi))
    (hA : 0 < A) (hc : 0 < c) (hk : 0 < k) : ¬ P1P2 k (LamL A c) := by
  intro hP
  have h := kappa_of_c_and_level hA hc hk hP
  apply hT
  have e : Real.pi = k ^ 2 * (A ^ 2 * (1 - c * A)) * (4 * c)⁻¹ := by
    rw [h]; field_simp
  rw [e]
  have h4 : IsAlgebraic ℚ (4 : ℝ) := by
    have := isAlgebraic_algebraMap (R := ℚ) (A := ℝ) (4 : ℚ)
    simpa using this
  exact ((hka.pow 2).mul ((hAa.pow 2).mul (isAlgebraic_one.sub (hca.mul hAa)))).mul (h4.mul hca).inv

theorem level_floor_MUT {A c kappa : ℝ} (hA : 0 < A) (hc : 0 < c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : 28 * Real.pi * c ^ 3 ≤ kappa ^ 2 := by
  have h := kappa_of_c_and_level hA hc hk hP
  have hb := cubic_bound (t := c * A) (by positivity)
  have e : kappa ^ 2 * ((c * A) ^ 2 * (1 - c * A)) = 4 * Real.pi * c ^ 3 := by
    linear_combination c ^ 2 * h
  nlinarith [mul_le_mul_of_nonneg_left hb (sq_nonneg kappa)]

theorem strong_vector_misses_MUT {A c kappa : ℝ} (hA : 0 < A) (hc : 0.17 ≤ c) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A c)) : 0.71 < kappa := by
  have hc0 : 0 < c := by linarith
  have h := level_floor hA hc0 hk hP
  have h3 : (0.182 : ℝ) ^ 3 ≤ c ^ 3 := pow_le_pow_left₀ (by norm_num) hc 3
  by_contra hn
  push Not at hn
  have : kappa ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.le hn 2
  nlinarith [Real.pi_gt_d2]

theorem level_no_selection_MUT {c kappa : ℝ} (hc : 0 < c) (hk : 0 < kappa)
    (h : 26 * Real.pi * c ^ 3 ≤ kappa ^ 2) : ∃ A, 0 < A ∧ c * A < 1 ∧ P1P2 kappa (LamL A c) := by
  have hpi := Real.pi_pos
  have hcont : ContinuousOn (fun t : ℝ => t ^ 2 * (1 - t)) (Icc 0 (2/3)) := by fun_prop
  have hv : 4 * Real.pi * c ^ 3 / kappa ^ 2 ∈
      Icc ((fun t : ℝ => t ^ 2 * (1 - t)) 0) ((fun t : ℝ => t ^ 2 * (1 - t)) (2/3)) := by
    constructor
    · simp only; norm_num; positivity
    · simp only; rw [div_le_iff₀ (by positivity)]; nlinarith
  obtain ⟨t, ht, hte⟩ := intermediate_value_Icc (by norm_num : (0:ℝ) ≤ 2/3) hcont hv
  simp only at hte
  have hpos : 0 < 4 * Real.pi * c ^ 3 / kappa ^ 2 := by positivity
  have ht0 : 0 < t := by
    rcases ht.1.lt_or_eq with h0 | h0
    · exact h0
    · rw [← hte, ← h0] at hpos; norm_num at hpos
  have ec : c * (t / c) = t := by field_simp
  refine ⟨t / c, by positivity, by rw [ec]; linarith [ht.2], ?_⟩
  refine P1P2_of_relation (by positivity) hc hk ?_
  rw [ec]
  rw [eq_div_iff (by positivity)] at hte
  field_simp
  linarith

theorem finite_vacuum_forces_equal_level_MUT {p_s p_v : ℝ → ℝ} {a b : ℝ}
    (hs : Tendsto p_s atTop (𝓝 a)) (hv : Tendsto p_v atTop (𝓝 b))
    (hI : IntegrableOn (fun x => p_s x - p_v x) (Ioi 0)) : a = 2 * b := by
  have hAt : IntegrableAtFilter (fun x => p_s x - p_v x) atTop volume :=
    ⟨Ioi 0, Ioi_mem_atTop 0, hI⟩
  have h0 := hAt.eq_zero_of_tendsto (fun s hs' => by
    obtain ⟨m, hm⟩ := mem_atTop_sets.mp hs'
    refine top_unique ?_
    calc (⊤ : ENNReal) = volume (Ici m) := by simp
      _ ≤ volume s := measure_mono hm) (hs.sub hv)
  linarith

theorem same_law_no_deep_field_MUT {p_s p_v : ℝ → ℝ} {a b c : ℝ} (hb : 0 < b)
    (hv : Tendsto (fun y => p_v y / y) (𝓝[>] 0) (𝓝 c)) (hrel : ∀ y, 0 < y → p_s y = a * p_v (b * y)) :
    Tendsto (fun y => p_s y / √y) (𝓝[>] 0) (𝓝 1) := by
  have hsc : Tendsto (fun y : ℝ => b * y) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun y : ℝ => b * y) (𝓝 0) (𝓝 (b * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with y hy
      exact mul_pos hb hy
  have hq : Tendsto (fun y : ℝ => √y) (𝓝[>] 0) (𝓝 0) := by
    have := (Real.continuous_sqrt.tendsto 0); rw [Real.sqrt_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  have h := ((hv.comp hsc).const_mul (a * b)).mul hq
  rw [mul_zero] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have hs : 0 < √y := Real.sqrt_pos.mpr hy'
  have e : y = √y * √y := (Real.mul_self_sqrt hy'.le).symm
  rw [hrel y hy']
  simp only [Function.comp]
  rw [eq_div_iff hs.ne', mul_assoc, ← e]
  field_simp

theorem one_brane_MUT {qs qv y f v R : ℝ} (hR : 0 < R) (hR2 : R ^ 2 = 1 + f ^ 2 - v ^ 2)
    (hf : f = qs * y * R) (hv : v = qv * y * R) :
    0 < 1 + (qv ^ 2 - qs ^ 2) * y ^ 2 ∧
      qs * f - qv * v = (qs ^ 2 - qv ^ 2) * y / √(1 + (qs ^ 2 - qv ^ 2) * y ^ 2) := by
  have h : R ^ 2 * (1 + (qv ^ 2 - qs ^ 2) * y ^ 2) = 1 := by
    rw [hf, hv] at hR2; linear_combination hR2
  have hpos : 0 < 1 + (qv ^ 2 - qs ^ 2) * y ^ 2 := by
    by_contra hn; push Not at hn
    nlinarith [mul_nonneg (sq_nonneg R) (neg_nonneg.mpr hn)]
  refine ⟨hpos, ?_⟩
  have hs : R * √(1 + (qv ^ 2 - qs ^ 2) * y ^ 2) = 1 := by
    rw [← Real.sqrt_sq hR.le, ← Real.sqrt_mul (sq_nonneg R), h, Real.sqrt_one]
  rw [eq_div_iff (Real.sqrt_pos.mpr hpos).ne', hf, hv]
  linear_combination (qs ^ 2 - qv ^ 2) * y * hs

theorem common_critical_field_MUT {cs cv b : ℝ} (hs : 0 < cs) (hv : 0 < cv) (hb : 0 < b)
    (h : √cs * b = √cv * b) (y : ℝ) :
    cs * y / √(1 + cs * y ^ 2 / b ^ 2) - cv * y / √(1 + cv * y ^ 2 / b ^ 2) = 1 := by
  have h1 : √cs = √cv := mul_right_cancel₀ hb.ne' h
  have h2 : cs = cv := (Real.sqrt_inj hs.le hv.le).mp h1
  rw [h2, sub_self]

theorem no_force_no_kappa_MUT {alpha c kappa : ℝ} (hk : 0 < kappa) (hnf : 1 - alpha ^ 2 - c = 0) :
    ¬ P1P2 kappa (LamL 1 c) := by
  intro hP
  have hc : 0 < c := by nlinarith [sq_nonneg alpha]
  have h := kappa_of_c_and_level one_pos hc hk hP
  have h1 : 1 - c ≤ 0 := by nlinarith [sq_nonneg alpha]
  have h2 : 0 < 4 * Real.pi * c := by positivity
  nlinarith [mul_nonneg (sq_nonneg kappa) (neg_nonneg.mpr h1)]

theorem circle_split_MUT (s : ℝ) :
    exch5 s = 1 + (1 + 2 * s ^ 2) ^ 2 / 2 - 4 * s ^ 2 ∧ exch5 s = 4 / 3 * (1 - s ^ 2) ^ 2 := by
  constructor <;> (simp [exch5, mom, sig, Fin.sum_univ_two]; ring)

theorem circle_common_tilt_MUT {s : ℝ} (hs : s ^ 2 ≤ 1) (h : (1 + 2 * s ^ 2) ^ 2 / 3 = 4 * s ^ 2) :
    4 * s ^ 2 = 4 - √3 := by
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h0 : 0 < √3 := Real.sqrt_pos.mpr (by norm_num)
  have h1 : (2 * (1 - s ^ 2)) ^ 2 = √3 ^ 2 := by rw [h3]; nlinarith
  have h2 : 2 * (1 - s ^ 2) = √3 := by
    exact (pow_left_inj₀ (by linarith) h0.le (by norm_num)).mp h1
  linarith

theorem circle_common_tilt_misses_MUT {s A kappa : ℝ} (hs : s ^ 2 ≤ 1)
    (h : (1 + 2 * s ^ 2) ^ 2 / 3 = 4 * s ^ 2) (hA : 0 < A) (hk : 0 < kappa)
    (hP : P1P2 kappa (LamL A (4 * s ^ 2))) : 4 < kappa := by
  refine strong_vector_misses hA ?_ hk hP
  rw [circle_common_tilt hs h]
  have : √3 ≤ 1.75 := by rw [Real.sqrt_le_left (by norm_num)]; norm_num
  linarith

end SHO11
