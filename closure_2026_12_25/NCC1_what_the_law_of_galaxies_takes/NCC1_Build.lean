import NCC1_Law
/-! How to build an exact galaxy with a given pull g(r). -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- 1/A of the body whose pull is g: what the equation along the radius asks for -/
noncomputable def shr (Q g : ℝ → ℝ) (r : ℝ) : ℝ := √(1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r)) - r * g r
/-- what is left of the energy for the stars, times 8 pi G r^2 -/
noncomputable def lum (Q g : ℝ → ℝ) (r : ℝ) : ℝ := deriv (fun r => r * (1 - shr Q g r ^ 2)) r - 2 * r ^ 2 * en Q (g r) - 2 * shr Q g r * deriv (fun r => r ^ 2 * Q (g r)) r

noncomputable def made (G R : ℝ) (Q g : ℝ → ℝ) : Body where
  N := fun r => Real.exp (∫ s in (R / 2)..r, g s / shr Q g s)
  A := fun r => (shr Q g r)⁻¹
  E := g
  u := fun _ => 0
  rc := fun r => shr Q g r * deriv (fun r => r ^ 2 * Q (g r)) r / (4 * Real.pi * G * r ^ 2)
  rs := fun r => (1 - r * g r / shr Q g r) * lum Q g r / (8 * Real.pi * G * r ^ 2)
  v := fun r => √(r * g r / shr Q g r)

section
variable {G R : ℝ} {Q g : ℝ → ℝ} (hG : 0 < G) (hR : 0 < R) (hQ : Fluid Q) (hg : ContDiffOn ℝ 1 g (Ioo 0 R)) (hq : ContDiffOn ℝ 1 (fun r => Q (g r)) (Ioo 0 R))
  (gp : ∀ r ∈ Ioo 0 R, 0 < g r) (room : ∀ r ∈ Ioo 0 R, r * g r < shr Q g r)

lemma slope_of {f : ℝ → ℝ} (hf : ContDiffOn ℝ 1 f (Ioo 0 R)) {r : ℝ} (hr : r ∈ Ioo 0 R) : HasDerivAt f (deriv f r) r :=
  ((hf.contDiffAt (isOpen_Ioo.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt
lemma slope_cont {f : ℝ → ℝ} (hf : ContDiffOn ℝ 1 f (Ioo 0 R)) : ContinuousOn (deriv f) (Ioo 0 R) := by
  have k : ContDiffOn ℝ (0 + 1) f (Ioo 0 R) := by simpa using hf
  exact ((contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo).1 k).2.2.continuousOn
/-- a function with a continuous slope is once smooth -/
lemma smooth_of {f f' : ℝ → ℝ} (h : ∀ r ∈ Ioo 0 R, HasDerivAt f (f' r) r) (hc : ContinuousOn f' (Ioo 0 R)) : ContDiffOn ℝ 1 f (Ioo 0 R) := by
  have : ContDiffOn ℝ (0 + 1) f (Ioo 0 R) := (contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo).2
    ⟨fun r hr => (h r hr).differentiableAt.differentiableWithinAt, by simp, contDiffOn_zero.2 (hc.congr fun r hr => (h r hr).deriv)⟩
  simpa using this

include hQ hg hq gp

lemma en_smooth : ContDiffOn ℝ 1 (fun r => en Q (g r)) (Ioo 0 R) :=
  smooth_of (fun r hr => en_slope hQ (hg.continuousOn.continuousAt (isOpen_Ioo.mem_nhds hr)) (gp r hr) (slope_of hq hr)) (hg.continuousOn.mul (slope_cont hq))

include room

omit hQ hg hq in
lemma shr_pos {r : ℝ} (hr : r ∈ Ioo 0 R) : 0 < shr Q g r := (mul_pos hr.1 (gp r hr)).trans (room r hr)
omit hQ hg hq in
lemma root_pos {r : ℝ} (hr : r ∈ Ioo 0 R) : 0 < 1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r) := by
  have a := room r hr
  have b := mul_pos hr.1 (gp r hr)
  unfold shr at a
  exact Real.sqrt_pos.1 (by linarith)
omit hQ hg hq in
/-- the equation along the radius -/
lemma shr_eq {r : ℝ} (hr : r ∈ Ioo 0 R) : shr Q g r ^ 2 + 2 * (r * g r) * shr Q g r = 1 - 2 * r ^ 2 * en Q (g r) := by
  have s := Real.sq_sqrt (root_pos gp room hr).le
  unfold shr
  generalize √(1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r)) = z at *
  linear_combination s
lemma shr_smooth : ContDiffOn ℝ 1 (shr Q g) (Ioo 0 R) := by
  have i : ContDiffOn ℝ 1 (fun r : ℝ => r) (Ioo 0 R) := contDiffOn_id
  have a : ContDiffOn ℝ 1 (fun r => 1 + (r * g r) ^ 2 - 2 * r ^ 2 * en Q (g r)) (Ioo 0 R) :=
    (contDiffOn_const.add ((i.mul hg).pow 2)).sub ((contDiffOn_const.mul (i.pow 2)).mul (en_smooth hQ hg hq gp))
  exact (a.sqrt fun r hr => (root_pos gp room hr).ne').sub (i.mul hg)
/-- its slope, from that equation -/
lemma shr_slope {r : ℝ} (hr : r ∈ Ioo 0 R) : 2 * shr Q g r * deriv (shr Q g) r + 2 * (g r + r * deriv g r) * shr Q g r + 2 * (r * g r) * deriv (shr Q g) r =
    -(4 * r * en Q (g r) + 2 * r ^ 2 * (g r * deriv (fun r => Q (g r)) r)) := by
  have dx := slope_of (shr_smooth hQ hg hq gp room) hr
  have dg := slope_of hg hr
  have de := en_slope hQ (hg.continuousOn.continuousAt (isOpen_Ioo.mem_nhds hr)) (gp r hr) (slope_of hq hr)
  have L := (dx.fun_pow 2).fun_add ((((hasDerivAt_id' r).fun_mul dg).const_mul 2).fun_mul dx)
  have M := (hasDerivAt_const r (1 : ℝ)).fun_sub ((((hasDerivAt_id' r).fun_pow 2).const_mul 2).fun_mul de)
  have e : (fun r => shr Q g r ^ 2 + 2 * (r * g r) * shr Q g r) =ᶠ[𝓝 r] fun r => 1 - 2 * r ^ 2 * en Q (g r) := by
    filter_upwards [isOpen_Ioo.mem_nhds hr] with s hs
    exact shr_eq gp room hs
  have := (L.congr_of_eventuallyEq e.symm).unique M
  simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one, mul_one] at this
  linarith

/-- what is left for the stars, shorter -/
lemma lum_eq {r : ℝ} (hr : r ∈ Ioo 0 R) : lum Q g r = 2 * shr Q g r * (r * g r - r * deriv (shr Q g) r - deriv (fun r => r ^ 2 * Q (g r)) r) := by
  have E := shr_eq gp room hr
  have dm : deriv (fun r => r * (1 - shr Q g r ^ 2)) r = 1 - shr Q g r ^ 2 - 2 * r * shr Q g r * deriv (shr Q g) r := by
    rw [((hasDerivAt_id' r).fun_mul ((hasDerivAt_const r (1 : ℝ)).fun_sub ((slope_of (shr_smooth hQ hg hq gp room) hr).fun_pow 2))).deriv]; simp; ring
  unfold lum
  rw [dm]; linear_combination -E

include hR
/-- the clock's rate -/
lemma N_slope {r : ℝ} (hr : r ∈ Ioo 0 R) : HasDerivAt (made G R Q g).N ((made G R Q g).N r * (g r / shr Q g r)) r := by
  have c : ContinuousOn (fun s => g s / shr Q g s) (Ioo 0 R) := hg.continuousOn.div (shr_smooth hQ hg hq gp room).continuousOn fun s hs => (shr_pos gp room hs).ne'
  have hm : R / 2 ∈ Ioo 0 R := ⟨by linarith, by linarith⟩
  have i : IntervalIntegrable (fun s => g s / shr Q g s) volume (R / 2) r := (c.mono (by
    intro x hx; rcases le_total (R / 2) r with k | k
    · rw [uIcc_of_le k] at hx; exact ⟨hm.1.trans_le hx.1, hx.2.trans_lt hr.2⟩
    · rw [uIcc_of_ge k] at hx; exact ⟨hr.1.trans_le hx.1, hx.2.trans_lt hm.2⟩)).intervalIntegrable
  exact (intervalIntegral.integral_hasDerivAt_right i (c.stronglyMeasurableAtFilter isOpen_Ioo r hr) (c.continuousAt (isOpen_Ioo.mem_nhds hr))).exp

lemma N_smooth : ContDiffOn ℝ 2 (made G R Q g).N (Ioo 0 R) := by
  have s := shr_smooth hQ hg hq gp room
  have d : ContDiffOn ℝ 1 (fun s => g s / shr Q g s) (Ioo 0 R) := hg.div s fun s hs => (shr_pos gp room hs).ne'
  have n := fun r hr => N_slope (G := G) hR hQ hg hq gp room (r := r) hr
  have c : ContinuousOn (made G R Q g).N (Ioo 0 R) := fun r hr => (n r hr).continuousAt.continuousWithinAt
  have n1 : ContDiffOn ℝ 1 (made G R Q g).N (Ioo 0 R) := smooth_of n (c.mul d.continuousOn)
  have : ContDiffOn ℝ (1 + 1) (made G R Q g).N (Ioo 0 R) := (contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo).2
    ⟨fun r hr => (n r hr).differentiableAt.differentiableWithinAt, by simp, (n1.mul d).congr fun r hr => (n r hr).deriv⟩
  simpa [one_add_one_eq_two] using this

lemma N2_eq {r : ℝ} (hr : r ∈ Ioo 0 R) : deriv (deriv (made G R Q g).N) r = (made G R Q g).N r * ((g r / shr Q g r) ^ 2 + (deriv g r * shr Q g r - g r * deriv (shr Q g) r) / shr Q g r ^ 2) := by
  have n := fun r hr => N_slope (G := G) hR hQ hg hq gp room (r := r) hr
  have e : deriv (made G R Q g).N =ᶠ[𝓝 r] fun s => (made G R Q g).N s * (g s / shr Q g s) := by
    filter_upwards [isOpen_Ioo.mem_nhds hr] with s hs; exact (n s hs).deriv
  have d := (n r hr).fun_mul ((slope_of hg hr).fun_div (slope_of (shr_smooth hQ hg hq gp room) hr) (shr_pos gp room hr).ne')
  rw [e.deriv_eq, d.deriv]; ring

lemma made_pull {r : ℝ} (hr : r ∈ Ioo 0 R) : (made G R Q g).pull r = g r := by
  have x := (shr_pos gp room hr).ne'
  have n : (made G R Q g).N r ≠ 0 := (Real.exp_pos _).ne'
  rw [Body.pull, (N_slope hR hQ hg hq gp room hr).deriv]
  show (made G R Q g).N r * (g r / shr Q g r) / ((made G R Q g).N r * (shr Q g r)⁻¹) = g r
  field_simp

omit hR hQ hg hq in
lemma made_v {r : ℝ} (hr : r ∈ Ioo 0 R) : (made G R Q g).v r ^ 2 = r * g r / shr Q g r :=
  Real.sq_sqrt (div_nonneg (mul_pos hr.1 (gp r hr)).le (shr_pos gp room hr).le)

include hG
theorem made_galaxy (c0 : ∀ r ∈ Ioo 0 R, 0 ≤ deriv (fun r => r ^ 2 * Q (g r)) r) (s0 : ∀ r ∈ Ioo 0 R, 0 ≤ lum Q g r)
    (t1 : Tendsto (fun r => r * (1 - shr Q g r ^ 2)) (𝓝[>] 0) (𝓝 0)) (t2 : Tendsto (fun r => r ^ 2 * Q (g r)) (𝓝[>] 0) (𝓝 0)) : Galaxy G Q R (made G R Q g) := by
  have p0 := Real.pi_pos
  have sX := shr_smooth hQ hg hq gp room
  have xp := fun r hr => shr_pos gp room (r := r) hr
  have i : ContDiffOn ℝ 1 (fun r : ℝ => r) (Ioo 0 R) := contDiffOn_id
  have sq : ContDiffOn ℝ 1 (fun r => r ^ 2 * Q (g r)) (Ioo 0 R) := (i.pow 2).mul hq
  have sm : ContDiffOn ℝ 1 (fun r => r * (1 - shr Q g r ^ 2)) (Ioo 0 R) := i.mul (contDiffOn_const.sub (sX.pow 2))
  have sA : ContDiffOn ℝ 1 (made G R Q g).A (Ioo 0 R) := sX.inv fun r hr => (xp r hr).ne'
  have v1 : ∀ r ∈ Ioo 0 R, r * g r / shr Q g r < 1 := fun r hr => by rw [div_lt_one (xp r hr)]; exact room r hr
  have hn : ∀ r ∈ Ioo 0 R, 0 < (made G R Q g).N r := fun r _ => Real.exp_pos _
  have ha : ∀ r ∈ Ioo 0 R, 0 < (made G R Q g).A r := fun r hr => inv_pos.2 (xp r hr)
  have hv : ∀ r ∈ Ioo 0 R, 0 ≤ (made G R Q g).v r ∧ (made G R Q g).v r < 1 := fun r hr => ⟨Real.sqrt_nonneg _, by
    show √(r * g r / shr Q g r) < 1
    rw [Real.sqrt_lt' one_pos, one_pow]; exact v1 r hr⟩
  have hN := N_smooth (G := G) hR hQ hg hq gp room
  have dA : ∀ r ∈ Ioo 0 R, deriv (made G R Q g).A r = -deriv (shr Q g) r / shr Q g r ^ 2 := fun r hr => ((slope_of sX hr).fun_inv (xp r hr).ne').deriv
  have dN : ∀ r ∈ Ioo 0 R, deriv (made G R Q g).N r = (made G R Q g).N r * (g r / shr Q g r) := fun r hr => (N_slope hR hQ hg hq gp room hr).deriv
  have dm : ∀ r ∈ Ioo 0 R, deriv (fun r => r * (1 - shr Q g r ^ 2)) r = 1 - shr Q g r ^ 2 - 2 * r * shr Q g r * deriv (shr Q g) r := fun r hr => by
    rw [((hasDerivAt_id' r).fun_mul ((hasDerivAt_const r (1 : ℝ)).fun_sub ((slope_of sX hr).fun_pow 2))).deriv]; simp; ring
  have dqq : ∀ r ∈ Ioo 0 R, deriv (fun r => r ^ 2 * Q (g r)) r = 2 * r * Q (g r) + r ^ 2 * deriv (fun r => Q (g r)) r := fun r hr => by
    rw [(((hasDerivAt_id' r).fun_pow 2).fun_mul (slope_of hq hr)).deriv]; simp
  refine ⟨hN, sA, hq, hg.continuousOn, ?_, ?_, ?_, ?_, ?_, ?_, t2⟩
  · -- the stars' density is continuous
    have l : ContinuousOn (lum Q g) (Ioo 0 R) := ((slope_cont sm).sub (((continuousOn_const.mul (continuousOn_id.pow 2)).mul (en_smooth hQ hg hq gp).continuousOn))).sub ((continuousOn_const.mul sX.continuousOn).mul (slope_cont sq))
    exact ((continuousOn_const.sub ((continuousOn_id.mul hg.continuousOn).div sX.continuousOn fun r hr => (xp r hr).ne')).mul l).div (continuousOn_const.mul (continuousOn_id.pow 2)) fun r hr => by
      have := hr.1; positivity
  · intro r hr
    have := hr.1
    refine ⟨hn r hr, ha r hr, gp r hr, le_rfl, ?_, ?_, (hv r hr).1, (hv r hr).2⟩
    · exact div_nonneg (mul_nonneg (xp r hr).le (c0 r hr)) (by positivity)
    · exact div_nonneg (mul_nonneg (by linarith [v1 r hr]) (s0 r hr)) (by positivity)
  · intro x x1 x2
    refine (einstein_iff hG hN sA hn ha hv x1 x2).2 ?_
    generalize x 1 = r at x1
    have r0 := x1.1.ne'
    have X0 := (xp r x1).ne'
    have n0 := (hn r x1).ne'
    have w0 : 1 - r * g r / shr Q g r ≠ 0 := (sub_pos.2 (v1 r x1)).ne'
    have w0' : shr Q g r - r * g r ≠ 0 := (sub_pos.2 (room r x1)).ne'
    have E := shr_eq gp room x1
    have S := shr_slope hQ hg hq gp room x1
    have eA : (made G R Q g).A r = (shr Q g r)⁻¹ := rfl
    have eu : (made G R Q g).u r = 0 := rfl
    have eE : (made G R Q g).E r = g r := rfl
    have ec : (made G R Q g).rc r = shr Q g r * deriv (fun r => r ^ 2 * Q (g r)) r / (4 * Real.pi * G * r ^ 2) := rfl
    have es : (made G R Q g).rs r / (1 - (made G R Q g).v r ^ 2) = lum Q g r / (8 * Real.pi * G * r ^ 2) := by
      rw [made_v gp room x1]
      show (1 - r * g r / shr Q g r) * lum Q g r / (8 * Real.pi * G * r ^ 2) / (1 - r * g r / shr Q g r) = _
      field_simp
    have es' : (made G R Q g).rs r * (made G R Q g).v r ^ 2 / (1 - (made G R Q g).v r ^ 2) = lum Q g r / (8 * Real.pi * G * r ^ 2) * (r * g r / shr Q g r) := by
      rw [← es, ← made_v (G := G) gp room x1]; ring
    have el : lum Q g r = 1 - shr Q g r ^ 2 - 2 * r * shr Q g r * deriv (shr Q g) r - 2 * r ^ 2 * en Q (g r) - 2 * shr Q g r * (2 * r * Q (g r) + r ^ 2 * deriv (fun r => Q (g r)) r) := by
      unfold lum; rw [dm r x1, dqq r x1]
    have ee : (∫ z in (0 : ℝ)..g r, Q z) = g r * Q (g r) - en Q (g r) := by unfold en; ring
    unfold Ein3
    rw [es, es', el, eu, ec, eE, ee, dA r x1, dN r x1, N2_eq hR hQ hg hq gp room x1, dqq r x1, eA]
    generalize (made G R Q g).N r = n at *
    generalize deriv (fun r => Q (g r)) r = q1 at *
    generalize deriv (shr Q g) r = x1' at *
    generalize deriv g r = g1 at *
    generalize shr Q g r = z at *
    generalize en Q (g r) = e at *
    generalize Q (g r) = q at *
    generalize g r = k at *
    refine ⟨?_, ?_, ?_⟩
    · field_simp; ring
    · field_simp; linear_combination E
    · field_simp; linear_combination 4 * z * S + 4 * k * E
  · intro x x1 x2
    refine (source_iff hG hn ha hq x1 x2).2 ?_
    generalize x 1 = r at x1
    have r0 := x1.1.ne'
    have X0 := (xp r x1).ne'
    show deriv (fun r => r ^ 2 * Q (g r)) r = 4 * Real.pi * G * r ^ 2 * (shr Q g r)⁻¹ * (shr Q g r * deriv (fun r => r ^ 2 * Q (g r)) r / (4 * Real.pi * G * r ^ 2))
    field_simp
  · intro r hr
    refine (fall_iff hN sA hn ha hv hr).2 ?_
    have n0 := (hn r hr).ne'
    rw [made_v gp room hr, dN r hr]; field_simp
  · refine t1.congr fun r => ?_
    show r * (1 - shr Q g r ^ 2) = r * (1 - 1 / (shr Q g r)⁻¹ ^ 2)
    rw [inv_pow, one_div, inv_inv]
end
end NCC1
