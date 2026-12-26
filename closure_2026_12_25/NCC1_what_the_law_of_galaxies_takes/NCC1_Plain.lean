import NCC1_Build
import NCC1_Stars
/-! G7: exact galaxies with one and the same pull everywhere, for every push. A2: the law is not exact. -/
open MeasureTheory Set Filter Topology
namespace NCC1

section
variable {G g top R : ℝ} {Q : ℝ → ℝ} (hG : 0 < G) (hQ : Fluid Q) (g0 : 0 < g) (q1 : Q g < g) (q0 : 0 < Q g)

lemma slope_const (c r : ℝ) : deriv (fun r : ℝ => r ^ 2 * c) r = 2 * r * c := by
  rw [(((hasDerivAt_id' r).fun_pow 2).mul_const c).deriv]; simp

include hQ g0 q1
/-- the root in `shr`, at small r -/
lemma root_big {r : ℝ} (r0 : 0 < r) (r1 : r * g ≤ 1 / 3) : 9 / 10 ≤ √(1 + (r * g) ^ 2 - 2 * r ^ 2 * en Q g) := by
  have e := en_range hQ g0
  refine Real.le_sqrt_of_sq_le ?_
  have e1 : r ^ 2 * en Q g ≤ r ^ 2 * (g * g) := mul_le_mul_of_nonneg_left (e.2.trans (mul_le_mul_of_nonneg_left q1.le g0.le)) (sq_nonneg _)
  have e2 : (r * g) ^ 2 ≤ (1 / 3) ^ 2 := pow_le_pow_left₀ (by positivity) r1 2
  have e3 : r ^ 2 * (g * g) = (r * g) ^ 2 := by ring
  rw [e3] at e1
  linarith

lemma plain_room {r : ℝ} (r0 : 0 < r) (r1 : r * g ≤ 1 / 3) : 1 / 2 ≤ shr Q (fun _ => g) r ∧ r * g < shr Q (fun _ => g) r := by
  have := root_big hQ g0 q1 r0 r1
  unfold shr
  constructor <;> linarith

/-- the energy left over is positive -/
lemma plain_lum (room : ∀ r ∈ Ioo 0 R, r * (fun _ : ℝ => g) r < shr Q (fun _ => g) r) {r : ℝ} (hr : r ∈ Ioo 0 R) (r1 : r * g ≤ 1 / 3) (r2 : r * g ^ 2 ≤ g - Q g) :
    (shr Q (fun _ => g) r + r * g) * (g - deriv (shr Q fun _ => g) r - 2 * Q g) = 2 * (shr Q (fun _ => g) r + r * g) * (g - Q g) - r * (g ^ 2 - 2 * en Q g) ∧ 0 < g - deriv (shr Q fun _ => g) r - 2 * Q g ∧
    lum Q (fun _ => g) r = 2 * shr Q (fun _ => g) r * (r * (g - deriv (shr Q fun _ => g) r - 2 * Q g)) := by
  have S := shr_slope hQ (contDiffOn_const (c := g)) (contDiffOn_const (c := Q g)) (fun _ _ => g0) room hr
  have L := lum_eq hQ (contDiffOn_const (c := g)) (contDiffOn_const (c := Q g)) (fun _ _ => g0) room hr
  simp only [deriv_const, mul_zero, add_zero, slope_const] at S L
  have e := en_range hQ g0
  have z := root_big hQ g0 q1 hr.1 r1
  have z' : 9 / 10 ≤ shr Q (fun _ => g) r + r * g := by unfold shr; linarith
  have E : (shr Q (fun _ => g) r + r * g) * (g - deriv (shr Q fun _ => g) r - 2 * Q g) = 2 * (shr Q (fun _ => g) r + r * g) * (g - Q g) - r * (g ^ 2 - 2 * en Q g) := by linear_combination (-1 / 2) * S
  refine ⟨E, ?_, by rw [L]; ring⟩
  have r0 := hr.1
  have k : 0 < (shr Q (fun _ => g) r + r * g) * (g - deriv (shr Q fun _ => g) r - 2 * Q g) := by
    rw [E]
    have a1 := mul_le_mul_of_nonneg_right z' (sub_nonneg.2 q1.le)
    have a2 : 0 ≤ r * (2 * en Q g) := by have := e.1; positivity
    have a3 : 0 < g - Q g := sub_pos.2 q1
    have a4 : r * (g ^ 2 - 2 * en Q g) = r * g ^ 2 - r * (2 * en Q g) := by ring
    rw [a4]; linarith
  exact (pos_iff_pos_of_mul_pos k).1 (by linarith)

include hG q0
/-- the plain galaxy, by name -/
theorem plain_galaxy (t0 : 0 < top) : ∃ R, 0 < R ∧ R * g ≤ 1 / 3 ∧ R * g ^ 2 ≤ g - Q g ∧ (∀ r ∈ Ioo 0 R, r * (fun _ : ℝ => g) r < shr Q (fun _ => g) r) ∧ Galaxy G Q R (made G R Q fun _ => g) ∧
    ∀ r ∈ Ioo 0 R, (made G R Q fun _ => g).pull r = g ∧ 0 < (made G R Q fun _ => g).rc r ∧ 0 < (made G R Q fun _ => g).rs r ∧ 0 < (made G R Q fun _ => g).v r ∧ (made G R Q fun _ => g).v r ^ 2 ≤ top ∧
      ∀ s, 0 < s → s ≤ r → (made G R Q fun _ => g).v s ≤ (made G R Q fun _ => g).v r := by
  have p0 := Real.pi_pos
  have gq : 0 < g - Q g := sub_pos.2 q1
  obtain ⟨R, hR, R0, R1, R2, R3⟩ : ∃ R, R = min (1 / 3) (min (top / 2) ((g - Q g) / g)) / g ∧ 0 < R ∧ R * g ≤ 1 / 3 ∧ R * g ≤ top / 2 ∧ R * g ^ 2 ≤ g - Q g := by
    refine ⟨_, rfl, by positivity, ?_, ?_, ?_⟩
    · rw [div_mul_cancel₀ _ g0.ne']; exact min_le_left _ _
    · rw [div_mul_cancel₀ _ g0.ne']; exact (min_le_right _ _).trans (min_le_left _ _)
    · rw [pow_two, ← mul_assoc, div_mul_cancel₀ _ g0.ne']
      calc _ ≤ (g - Q g) / g * g := mul_le_mul_of_nonneg_right ((min_le_right _ _).trans (min_le_right _ _)) g0.le
        _ = g - Q g := div_mul_cancel₀ _ g0.ne'
  have b1 : ∀ r ∈ Ioo 0 R, r * g ≤ 1 / 3 := fun r hr => (mul_le_mul_of_nonneg_right hr.2.le g0.le).trans R1
  have b2 : ∀ r ∈ Ioo 0 R, r * g ≤ top / 2 := fun r hr => (mul_le_mul_of_nonneg_right hr.2.le g0.le).trans R2
  have b3 : ∀ r ∈ Ioo 0 R, r * g ^ 2 ≤ g - Q g := fun r hr => (mul_le_mul_of_nonneg_right hr.2.le (sq_nonneg _)).trans R3
  have half := fun r (hr : r ∈ Ioo 0 R) => plain_room hQ g0 q1 hr.1 (b1 r hr)
  have room : ∀ r ∈ Ioo 0 R, r * (fun _ : ℝ => g) r < shr Q (fun _ => g) r := fun r hr => (half r hr).2
  have lp := fun r (hr : r ∈ Ioo 0 R) => plain_lum hQ g0 q1 room hr (b1 r hr) (b3 r hr)
  have lp0 : ∀ r ∈ Ioo 0 R, 0 < lum Q (fun _ => g) r := fun r hr => by
    obtain ⟨_, k1, k2⟩ := lp r hr
    have h1 := (half r hr).1
    have h2 := hr.1
    rw [k2]; exact mul_pos (by linarith) (mul_pos h2 k1)
  have hg : ContDiffOn ℝ 1 (fun _ : ℝ => g) (Ioo 0 R) := contDiffOn_const
  have hq : ContDiffOn ℝ 1 (fun r => Q ((fun _ : ℝ => g) r)) (Ioo 0 R) := contDiffOn_const
  have gp : ∀ r ∈ Ioo 0 R, 0 < (fun _ : ℝ => g) r := fun _ _ => g0
  have c0 : ∀ r ∈ Ioo 0 R, 0 < deriv (fun r => r ^ 2 * Q ((fun _ : ℝ => g) r)) r := fun r hr => by
    have h2 := hr.1
    show 0 < deriv (fun r => r ^ 2 * Q g) r
    rw [slope_const]; positivity
  have gal : Galaxy G Q R (made G R Q fun _ => g) := by
    refine made_galaxy hG R0 hQ hg hq gp room (fun r hr => (c0 r hr).le) (fun r hr => (lp0 r hr).le) ?_ ?_
    · have c : Continuous fun r => r * (1 - shr Q (fun _ => g) r ^ 2) := by
        show Continuous fun r : ℝ => r * (1 - (√(1 + (r * g) ^ 2 - 2 * r ^ 2 * en Q g) - r * g) ^ 2)
        generalize en Q g = e
        fun_prop
      have := (c.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
      simpa using this
    · have c : Continuous fun r : ℝ => r ^ 2 * Q g := by fun_prop
      have := (c.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
      simpa using this
  refine ⟨R, R0, R1, R3, room, gal, fun r hr => ?_⟩
  have h2 := hr.1
  have h1 := (half r hr).1
  have x0 : 0 < shr Q (fun _ => g) r := by linarith
  have v2 := made_v (G := G) gp room hr
  have hv : r * g / shr Q (fun _ => g) r < 1 := by rw [div_lt_one x0]; exact (half r hr).2
  refine ⟨made_pull R0 hQ hg hq gp room hr, ?_, ?_, ?_, ?_, fun s s0 sr => ?_⟩
  · exact div_pos (mul_pos x0 (c0 r hr)) (by positivity)
  · exact div_pos (mul_pos (by simpa using hv) (lp0 r hr)) (by positivity)
  · exact Real.sqrt_pos.2 (div_pos (mul_pos h2 g0) x0)
  · rw [v2, div_le_iff₀ x0]
    have := b2 r hr
    have k := mul_le_mul_of_nonneg_left h1 t0.le
    show r * g ≤ top * shr Q (fun _ => g) r
    linarith
  · -- the speeds rise outward
    have hs : s ∈ Ioo 0 R := ⟨s0, sr.trans_lt hr.2⟩
    have y0 : 0 < shr Q (fun _ => g) s := by have := (half s hs).1; linarith
    refine Real.sqrt_le_sqrt ?_
    show s * g / shr Q (fun _ => g) s ≤ r * g / shr Q (fun _ => g) r
    rw [div_le_div_iff₀ y0 x0]
    have k : s * √(1 + (r * g) ^ 2 - 2 * r ^ 2 * en Q g) ≤ r * √(1 + (s * g) ^ 2 - 2 * s ^ 2 * en Q g) := by
      refine le_of_sq ?_ (by positivity)
      have n1 : 0 ≤ 1 + (r * g) ^ 2 - 2 * r ^ 2 * en Q g := (root_pos gp room hr).le
      have n2 : 0 ≤ 1 + (s * g) ^ 2 - 2 * s ^ 2 * en Q g := (root_pos gp room hs).le
      rw [mul_pow s, mul_pow r (√_), Real.sq_sqrt n1, Real.sq_sqrt n2]
      have : s ^ 2 ≤ r ^ 2 := pow_le_pow_left₀ s0.le sr 2
      linarith
    unfold shr
    have := mul_le_mul_of_nonneg_left k g0.le
    linarith
end

theorem g7 : G7 := fun _ _ _ _ hG hQ g0 q1 q0 t0 => by
  obtain ⟨R, R0, _, _, _, gal, f⟩ := plain_galaxy hG hQ g0 q1 q0 t0
  refine ⟨R, _, R0, gal, fun r hr => ?_⟩
  obtain ⟨f1, f2, f3, f4, f5, f6⟩ := f r hr
  exact ⟨f1, rfl, rfl, f2, f3, f4, f5, f6⟩

/-- the stars inside r, as a function of r, have the slope one expects -/
lemma stars_slope {G R r : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (h : Galaxy G Q R B) (hr : r ∈ Ioo 0 R) (hne : B.stars r ≠ 0) : HasDerivAt B.stars (dstars B r) r := by
  have is : IntervalIntegrable (dstars B) volume 0 r := by
    by_contra k; exact hne (intervalIntegral.integral_undef k)
  exact intervalIntegral.integral_hasDerivAt_right is ((dstars_cont hG h).stronglyMeasurableAtFilter isOpen_Ioo r hr) ((dstars_cont hG h).continuousAt (isOpen_Ioo.mem_nhds hr))

lemma half_fluid : Fluid fun s => s / 2 := ⟨by fun_prop, fun x _ y _ h => by show x / 2 ≤ y / 2; linarith, fun s hs => by positivity⟩

theorem not_a2 : ¬ A2 := fun a => by
  have g0 : (0 : ℝ) < 1 := one_pos
  obtain ⟨R, R0, R1, R2, room, gal, f⟩ := plain_galaxy (G := 1) (Q := fun s => s / 2) (g := 1) (top := 1 / 10) one_pos half_fluid g0 (by norm_num) (by norm_num) (by norm_num)
  -- if the law were exact, the stars inside r would weigh r^2/2
  have ex : ∀ r ∈ Ioo 0 R, (made 1 R (fun s => s / 2) fun _ => 1).stars r = r ^ 2 / 2 := fun r hr => by
    have r0 := hr.1.ne'
    have := a 1 R (fun s => s / 2) (made 1 R (fun s => s / 2) fun _ => 1) one_pos half_fluid gal r hr (fun s s0 sr => (f s ⟨s0, sr.trans_lt hr.2⟩).2.1) (fun s _ _ => by show (1 : ℝ) / 2 ≤ 1; norm_num) (1 / 10) le_rfl
      (fun s s0 sr => ⟨(f s ⟨s0, sr.trans_lt hr.2⟩).2.2.2.2.1, by show (0 : ℝ) ≤ 1 / 10; norm_num⟩)
    rw [(f r hr).1] at this
    have e : (made 1 R (fun s => s / 2) fun _ => 1).E r = 1 := rfl
    rw [e, one_mul, div_eq_iff r0] at this
    rw [this]; ring
  have hr : R / 2 ∈ Ioo 0 R := ⟨by linarith, by linarith⟩
  generalize hrr : R / 2 = r at hr
  have r0 := hr.1
  have d1 := stars_slope one_pos gal hr (by rw [ex r hr]; positivity)
  have d2 : HasDerivAt (fun r : ℝ => r ^ 2 / 2) r r := by simpa using ((hasDerivAt_id' r).fun_pow 2).div_const 2
  have e : (made 1 R (fun s => s / 2) fun _ => 1).stars =ᶠ[𝓝 r] fun r => r ^ 2 / 2 := by
    filter_upwards [isOpen_Ioo.mem_nhds hr] with s hs using ex s hs
  have eq := (d1.congr_of_eventuallyEq e.symm).unique d2
  -- but their slope is smaller
  have b1 : r * 1 ≤ 1 / 3 := (mul_le_mul_of_nonneg_right hr.2.le one_pos.le).trans R1
  have b3 : r * (1 : ℝ) ^ 2 ≤ 1 - 1 / 2 := (mul_le_mul_of_nonneg_right hr.2.le (by norm_num)).trans R2
  obtain ⟨k1, k2, k3⟩ := plain_lum half_fluid g0 (by norm_num) room hr b1 b3
  have en1 : en (fun s => s / 2) 1 = 1 / 4 := by simp [en, integral_id]; norm_num
  have x0 : 0 < shr (fun s => s / 2) (fun _ => 1) r := (mul_pos r0 one_pos).trans (room r hr)
  have v2 := made_v (G := 1) (Q := fun s => s / 2) (g := fun _ => 1) (fun _ _ => g0) room hr
  have l := v_lt gal hr
  have p0 := Real.pi_pos
  have q := Real.sqrt_pos.2 l
  have qs := Real.sq_sqrt l.le
  have ds : dstars (made 1 R (fun s => s / 2) fun _ => 1) r = r * (1 - deriv (shr (fun s => s / 2) fun _ => 1) r - 2 * (1 / 2)) * √(1 - (made 1 R (fun s => s / 2) fun _ => 1).v r ^ 2) := by
    have e1 : (made 1 R (fun s => s / 2) fun _ => 1).rs r = (1 - (made 1 R (fun s => s / 2) fun _ => 1).v r ^ 2) * lum (fun s => s / 2) (fun _ => 1) r / (8 * Real.pi * 1 * r ^ 2) := by rw [v2]; rfl
    have e2 : (made 1 R (fun s => s / 2) fun _ => 1).A r = (shr (fun s => s / 2) (fun _ => 1) r)⁻¹ := rfl
    unfold dstars
    rw [e1, e2, k3]
    generalize √(1 - (made 1 R (fun s => s / 2) fun _ => 1).v r ^ 2) = z at *
    rw [← qs]; field_simp; ring
  rw [ds] at eq
  rw [en1] at k1
  generalize 1 - deriv (shr (fun s => s / 2) fun _ => 1) r - 2 * (1 / 2) = y at *
  have q1 : √(1 - (made 1 R (fun s => s / 2) fun _ => 1).v r ^ 2) ≤ 1 := Real.sqrt_le_one.2 (by linarith [sq_nonneg ((made 1 R (fun s => s / 2) fun _ => 1).v r)])
  generalize √(1 - (made 1 R (fun s => s / 2) fun _ => 1).v r ^ 2) = z at *
  generalize shr (fun s => s / 2) (fun _ => 1) r = X at *
  have y1 : y < 1 := by
    by_contra k
    have := mul_le_mul_of_nonneg_left (not_lt.1 k) (by linarith : 0 ≤ X + r * 1)
    linarith
  have : r * y * z < r := by
    calc r * y * z ≤ r * y * 1 := mul_le_mul_of_nonneg_left q1 (by positivity)
      _ = r * y := mul_one _
      _ < r * 1 := mul_lt_mul_of_pos_left y1 r0
      _ = r := mul_one _
  linarith
end NCC1
