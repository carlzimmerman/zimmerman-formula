import LCC4_Statement
import LCC3_Size
/-! R5 and R6: growth against ordinary cold matter. g = 4 pi G A, k = 3g/q^2, so that 12 pi G rho a^2/q^2 = k/a. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

lemma hub_rate (a : ℝ → ℝ) : rate (fun _ => 1) a = hub a := by funext t; simp [rate, hub]

/-- a function whose slope is not negative after t0 -/
lemma climbs {φ φ' : ℝ → ℝ} {b c t0 : ℝ} (h0 : t0 ∈ Ioo b c) (h : ∀ t ∈ Ioo b c, t0 ≤ t → HasDerivAt φ (φ' t) t) (p : ∀ t ∈ Ioo b c, t0 ≤ t → 0 ≤ φ' t) : ∀ t ∈ Ioo b c, t0 ≤ t → φ t0 ≤ φ t := by
  intro t ht le
  have sub : Icc t0 t ⊆ Ioo b c := fun s hs => ⟨h0.1.trans_le hs.1, hs.2.trans_lt ht.2⟩
  have m : MonotoneOn φ (Icc t0 t) := monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _) (fun s hs => (h s (sub hs) hs.1).continuousAt.continuousWithinAt)
    (fun s hs => (h s (sub (interior_subset hs)) (interior_subset hs).1).hasDerivWithinAt) (fun s hs => p s (sub (interior_subset hs)) (interior_subset hs).1)
  exact m ⟨le_rfl, le⟩ ⟨le, le_rfl⟩ le

section core
variable {b c t0 g k L F : ℝ} {a H u u1 v v1 : ℝ → ℝ}

/-- the growing wave stays above zero and keeps growing -/
lemma stays (h0 : t0 ∈ Ioo b c) (g0 : 0 < g) (k0 : 0 < k) (F0 : 0 < F) (pa : ∀ t ∈ Ioo b c, 0 < a t) (da : ∀ t ∈ Ioo b c, HasDerivAt a (a t * H t) t)
    (du : ∀ t ∈ Ioo b c, HasDerivAt u (u1 t) t)
    (du1 : ∀ t ∈ Ioo b c, HasDerivAt u1 (-(2 * H t * u1 t) + F * g * u t / (a t ^ 2 * (a t + k)) - H t * k * u1 t / (a t + k)) t) (s0 : 0 < u t0) (s1 : 0 < u1 t0) :
    ∀ t ∈ Ioo b c, t0 ≤ t → 0 < u t ∧ 0 < u1 t := by
  have pak : ∀ t ∈ Ioo b c, 0 < a t + k := fun t ht => add_pos (pa t ht) k0
  have d := climbs h0 (φ := fun t => u t * (a t ^ 3 / (a t + k) * u1 t)) (φ' := fun t => a t ^ 3 / (a t + k) * u1 t ^ 2 + F * g * a t / (a t + k) ^ 2 * u t ^ 2) (fun t ht _ => by
      have p := pa t ht; have q := pak t ht
      refine ((du t ht).fun_mul ((((da t ht).fun_pow 3).fun_div ((da t ht).add_const k) q.ne').fun_mul (du1 t ht))).congr_deriv ?_
      field_simp; push_cast; ring)
    (fun t ht _ => by have p := pa t ht; have q := pak t ht; positivity)
  have start : 0 < u t0 * (a t0 ^ 3 / (a t0 + k) * u1 t0) := by have p := pa t0 h0; have q := pak t0 h0; positivity
  have ne : ∀ t ∈ Ioo b c, t0 ≤ t → u t ≠ 0 := fun t ht le z => by
    have := d t ht le; simp only [z, zero_mul] at this; exact absurd start (not_lt.2 this)
  have pu : ∀ t ∈ Ioo b c, t0 ≤ t → 0 < u t := fun t ht le => by
    by_contra n
    have sub : Icc t0 t ⊆ Ioo b c := fun s hs => ⟨h0.1.trans_le hs.1, hs.2.trans_lt ht.2⟩
    have cu : ContinuousOn u (Icc t0 t) := fun s hs => (du s (sub hs)).continuousAt.continuousWithinAt
    obtain ⟨s, hs, z⟩ := intermediate_value_Icc' le cu ⟨not_lt.1 n, s0.le⟩
    exact ne s (sub hs) hs.1 z
  refine fun t ht le => ⟨pu t ht le, ?_⟩
  have h := start.trans_le (d t ht le)
  have p := pa t ht; have q := pak t ht
  exact (mul_pos_iff_of_pos_left (by positivity)).1 ((mul_pos_iff_of_pos_left (pu t ht le)).1 h)

/-- the whole comparison in one time: u in ordinary cold matter, v with F = 1 + 3 lam/2 in front of what pulls -/
lemma compare (h0 : t0 ∈ Ioo b c) (g0 : 0 < g) (k0 : 0 < k) (L0 : 0 ≤ L) (F1 : 1 ≤ F) (pa : ∀ t ∈ Ioo b c, 0 < a t) (pH : ∀ t ∈ Ioo b c, 0 < H t)
    (hH : ∀ t ∈ Ioo b c, 3 * H t ^ 2 = 2 * g / a t ^ 3 + L) (da : ∀ t ∈ Ioo b c, HasDerivAt a (a t * H t) t) (dH : ∀ t ∈ Ioo b c, HasDerivAt H (-(g / a t ^ 3)) t)
    (du : ∀ t ∈ Ioo b c, HasDerivAt u (u1 t) t)
    (du1 : ∀ t ∈ Ioo b c, HasDerivAt u1 (-(2 * H t * u1 t) + 1 * g * u t / (a t ^ 2 * (a t + k)) - H t * k * u1 t / (a t + k)) t)
    (dv : ∀ t ∈ Ioo b c, HasDerivAt v (v1 t) t)
    (dv1 : ∀ t ∈ Ioo b c, HasDerivAt v1 (-(2 * H t * v1 t) + F * g * v t / (a t ^ 2 * (a t + k)) - H t * k * v1 t / (a t + k)) t)
    (s0 : 0 < u t0) (s1 : 0 < v t0) (start : a t0 * (H t0 * u t0) ≤ (a t0 + 5 / 3 * k) * u1 t0) (low : u1 t0 * v t0 ≤ v1 t0 * u t0)
    (high : v1 t0 * u t0 ≤ u1 t0 * v t0 + 3 / 5 * (F - 1) * (H t0 * u t0 * v t0)) :
    ∀ t ∈ Ioo b c, t0 ≤ t → 0 < u t ∧ u t / u t0 ≤ v t / v t0 ∧ v t / v t0 ≤ u t / u t0 * (a t / a t0) ^ (3 / 5 * (F - 1)) := by
  have pak : ∀ t ∈ Ioo b c, 0 < a t + k := fun t ht => add_pos (pa t ht) k0
  have pab : ∀ t ∈ Ioo b c, 0 < a t + 5 / 3 * k := fun t ht => by have := pa t ht; positivity
  have a0 := pa t0 h0; have H0 := pH t0 h0; have ab0 := pab t0 h0
  have u10 : 0 < u1 t0 := by
    have : 0 < a t0 * (H t0 * u t0) := by positivity
    exact (mul_pos_iff_of_pos_left ab0).1 (this.trans_le start)
  have v10 : 0 < v1 t0 := (mul_pos_iff_of_pos_right s0).1 ((mul_pos u10 s1).trans_le low)
  have U := stays h0 g0 k0 one_pos pa da du du1 s0 u10
  have V := stays h0 g0 k0 (one_pos.trans_le F1) pa da dv dv1 s1 v10
  set e := 3 / 5 * (F - 1) with he
  have e0 : 0 ≤ e := by rw [he]; linarith
  -- om: the share of matter in the expansion
  let om : ℝ → ℝ := fun t => 2 * g / (3 * a t ^ 3 * H t ^ 2)
  have om0 : ∀ t ∈ Ioo b c, 0 < om t := fun t ht => by have := pa t ht; have := pH t ht; simp only [om]; positivity
  have om1 : ∀ t ∈ Ioo b c, om t ≤ 1 := fun t ht => by
    have p := pa t ht; have q := pH t ht
    simp only [om]; rw [div_le_one (by positivity), show 3 * a t ^ 3 * H t ^ 2 = a t ^ 3 * (3 * H t ^ 2) by ring, hH t ht, mul_add, mul_div_cancel₀ _ (pow_pos p 3).ne']
    have : 0 ≤ a t ^ 3 * L := by positivity
    linarith
  have gom : ∀ t ∈ Ioo b c, g = 3 / 2 * om t * a t ^ 3 * H t ^ 2 := fun t ht => by have := pa t ht; have := pH t ht; simp only [om]; field_simp
  have dom : ∀ t ∈ Ioo b c, HasDerivAt om (-(3 * H t * om t * (1 - om t))) t := fun t ht => by
    have p := pa t ht; have q := pH t ht
    refine ((hasDerivAt_const t (2 * g)).fun_div ((((da t ht).fun_pow 3).const_mul 3).fun_mul ((dH t ht).fun_pow 2)) (by positivity)).congr_deriv ?_
    simp only [om]; field_simp; push_cast; ring
  -- Y: how fast ordinary matter's wave grows at the least
  let Y : ℝ → ℝ := fun t => a t / (a t + 5 / 3 * k) - 3 / 2 * (1 - om t)
  have dY : ∀ t ∈ Ioo b c, HasDerivAt Y (a t * H t * (5 / 3 * k) / (a t + 5 / 3 * k) ^ 2 - 9 / 2 * H t * om t * (1 - om t)) t := fun t ht => by
    have p := pab t ht
    refine (((da t ht).fun_div ((da t ht).add_const (5 / 3 * k)) p.ne').fun_sub (((dom t ht).const_sub 1).const_mul (3 / 2))).congr_deriv ?_
    field_simp; ring
  have key : ∀ t ∈ Ioo b c, t0 ≤ t → H t * Y t * u t ≤ u1 t := by
    have m := climbs h0 (φ := fun t => (a t ^ 3 / (a t + k) * u1 t - a t ^ 3 / (a t + k) * H t * Y t * u t) * ((a t + 5 / 3 * k) * √(om t)))
      (φ' := fun t => a t ^ 3 / (a t + k) * H t ^ 2 * u t * ((a t + 5 / 3 * k) * √(om t)) *
        (3 * (1 - om t) * (30 * om t * k ^ 2 + 48 * om t * k * a t + 18 * om t * a t ^ 2 + 15 * k ^ 2 + 10 * k * a t + 3 * a t ^ 2) / (4 * (a t + k) * (5 * k + 3 * a t)))) (fun t ht _ => by
        have p := pa t ht; have q := pak t ht; have q' := pab t ht; have o := om0 t ht; have x := pH t ht
        have so := Real.sqrt_pos.2 o
        have dS := ((da t ht).fun_pow 3).fun_div ((da t ht).add_const k) q.ne'
        refine (((dS.fun_mul (du1 t ht)).fun_sub (((dS.fun_mul (dH t ht)).fun_mul (dY t ht)).fun_mul (du t ht))).fun_mul (((da t ht).add_const (5 / 3 * k)).fun_mul ((dom t ht).sqrt o.ne'))).congr_deriv ?_
        have so2 : √(om t) ^ 2 = om t := Real.sq_sqrt o.le
        have inv : (√(om t))⁻¹ = √(om t) / om t := by rw [inv_eq_one_div, div_eq_div_iff so.ne' o.ne', one_mul]; exact (Real.mul_self_sqrt o.le).symm
        rw [div_eq_mul_inv _ (2 * √(om t)), mul_inv, inv, gom t ht]
        have q'' : 5 * k + 3 * a t ≠ 0 := by positivity
        have q3 : a t + 5 / 3 * k = (5 * k + 3 * a t) / 3 := by ring
        simp only [Y, q3]
        generalize √(om t) = z at *
        generalize om t = w at *
        generalize u t = U at *; generalize u1 t = U1 at *; generalize H t = h at *; generalize a t = A at *
        field_simp; push_cast; ring)
      (fun t ht le => by
        have p := pa t ht; have q := pak t ht; have q' := pab t ht; have o := om0 t ht; have x := pH t ht; have y := (U t ht le).1; have z := sub_nonneg.2 (om1 t ht)
        positivity)
    have start' : 0 ≤ (a t0 ^ 3 / (a t0 + k) * u1 t0 - a t0 ^ 3 / (a t0 + k) * H t0 * Y t0 * u t0) * ((a t0 + 5 / 3 * k) * √(om t0)) := by
      have q := pak t0 h0
      have y1 : Y t0 * (a t0 + 5 / 3 * k) ≤ a t0 := by
        simp only [Y]; rw [sub_mul, div_mul_cancel₀ _ ab0.ne']
        have := mul_nonneg (sub_nonneg.2 (om1 t0 h0)) ab0.le; linarith
      have y2 : H t0 * Y t0 * u t0 * (a t0 + 5 / 3 * k) ≤ u1 t0 * (a t0 + 5 / 3 * k) := by
        have : H t0 * u t0 * (Y t0 * (a t0 + 5 / 3 * k)) ≤ H t0 * u t0 * a t0 := mul_le_mul_of_nonneg_left y1 (by positivity)
        linarith
      have y3 := le_of_mul_le_mul_right y2 ab0
      have : 0 ≤ a t0 ^ 3 / (a t0 + k) * (u1 t0 - H t0 * Y t0 * u t0) := mul_nonneg (by positivity) (sub_nonneg.2 y3)
      refine mul_nonneg ?_ (by positivity)
      linarith
    intro t ht le
    have h := start'.trans (m t ht le)
    have p := pa t ht; have q := pak t ht; have q' := pab t ht; have so := Real.sqrt_pos.2 (om0 t ht)
    have h1 : 0 ≤ a t ^ 3 / (a t + k) * (u1 t - H t * Y t * u t) := by
      have := nonneg_of_mul_nonneg_left h (by positivity : 0 < (a t + 5 / 3 * k) * √(om t)); linarith
    exact sub_nonneg.1 (nonneg_of_mul_nonneg_right h1 (by positivity))
  intro t ht le
  have p := pa t ht
  obtain ⟨ut, _⟩ := U t ht le
  obtain ⟨vt, _⟩ := V t ht le
  have da' : ∀ t ∈ Ioo b c, HasDerivAt (fun t => a t ^ e) (e * H t * a t ^ e) t := fun t ht => by
    have p := pa t ht
    refine ((da t ht).rpow_const (p := e) (Or.inl p.ne')).congr_deriv ?_
    rw [Real.rpow_sub_one p.ne']; field_simp
  refine ⟨ut, ?_, ?_⟩
  · -- at least as much
    have m1 := climbs h0 (φ := fun t => a t ^ 3 / (a t + k) * (v1 t * u t - u1 t * v t)) (φ' := fun t => (F - 1) * (g * a t / (a t + k) ^ 2) * (u t * v t)) (fun t ht _ => by
        have p := pa t ht; have q := pak t ht
        refine ((((da t ht).fun_pow 3).fun_div ((da t ht).add_const k) q.ne').fun_mul (((dv1 t ht).fun_mul (du t ht)).fun_sub ((du1 t ht).fun_mul (dv t ht)))).congr_deriv ?_
        field_simp; push_cast; ring)
      (fun t ht le => by have p := pa t ht; have q := pak t ht; have y := (U t ht le).1; have z := (V t ht le).1; have f := sub_nonneg.2 F1; positivity)
    have m2 := climbs h0 (φ := fun t => v t / u t) (φ' := fun t => (v1 t * u t - v t * u1 t) / u t ^ 2) (fun t ht le => (dv t ht).fun_div (du t ht) (U t ht le).1.ne') (fun t ht le => by
        have p := pa t ht; have q := pak t ht; have q0 := pak t0 h0
        have s : 0 ≤ a t0 ^ 3 / (a t0 + k) * (v1 t0 * u t0 - u1 t0 * v t0) := mul_nonneg (by positivity) (sub_nonneg.2 low)
        have h := nonneg_of_mul_nonneg_right (s.trans (m1 t ht le)) (by positivity : 0 < a t ^ 3 / (a t + k))
        exact div_nonneg (by linarith) (sq_nonneg _)) t ht le
    rw [div_le_div_iff₀ s0 ut] at m2
    rw [div_le_div_iff₀ s0 s1]; linarith
  · -- not much more
    have m1 := climbs h0 (φ := fun t => (a t ^ 3 / (a t + k) * (e * H t * (u t * v t)) - a t ^ 3 / (a t + k) * (v1 t * u t - u1 t * v t)) * a t ^ e)
      (φ' := fun t => (a t ^ 3 / (a t + k) * v t * (2 * e * H t * (u1 t - H t * Y t * u t)) + a t ^ 3 / (a t + k) * u t * v t * H t ^ 2 * e *
        ((15 * om t * k ^ 2 + (2 - om t) * (k * a t) + 6 * (1 - om t) * a t ^ 2) / (2 * (a t + k) * (5 * k + 3 * a t)) + e)) * a t ^ e) (fun t ht _ => by
        have p := pa t ht; have q := pak t ht; have q' := pab t ht; have x := pH t ht
        have dS := ((da t ht).fun_pow 3).fun_div ((da t ht).add_const k) q.ne'
        refine (((dS.fun_mul (((dH t ht).const_mul e).fun_mul ((du t ht).fun_mul (dv t ht)))).fun_sub (dS.fun_mul (((dv1 t ht).fun_mul (du t ht)).fun_sub ((du1 t ht).fun_mul (dv t ht))))).fun_mul (da' t ht)).congr_deriv ?_
        have q'' : 5 * k + 3 * a t ≠ 0 := by positivity
        have q3 : a t + 5 / 3 * k = (5 * k + 3 * a t) / 3 := by ring
        have Fe : F = 1 + 5 / 3 * e := by rw [he]; ring
        rw [gom t ht, Fe]
        simp only [Y, q3]
        generalize a t ^ e = z at *
        generalize om t = w at *
        generalize u t = U at *; generalize u1 t = U1 at *; generalize v t = V at *; generalize v1 t = V1 at *; generalize H t = h at *; generalize a t = A at *
        clear_value e
        field_simp; push_cast; ring)
      (fun t ht le => by
        have p := pa t ht; have q := pak t ht; have o := om0 t ht; have x := pH t ht; have y := (U t ht le).1; have y' := (V t ht le).1; have z := sub_nonneg.2 (om1 t ht)
        have z' : 0 ≤ 2 - om t := by linarith
        have n := sub_nonneg.2 (key t ht le)
        have := Real.rpow_pos_of_pos p e
        positivity)
    have s : 0 ≤ (a t0 ^ 3 / (a t0 + k) * (e * H t0 * (u t0 * v t0)) - a t0 ^ 3 / (a t0 + k) * (v1 t0 * u t0 - u1 t0 * v t0)) * a t0 ^ e := by
      have q := pak t0 h0
      have : 0 ≤ a t0 ^ 3 / (a t0 + k) * (u1 t0 * v t0 + e * (H t0 * u t0 * v t0) - v1 t0 * u t0) := mul_nonneg (by positivity) (sub_nonneg.2 high)
      refine mul_nonneg ?_ (Real.rpow_nonneg a0.le e)
      linarith
    have m2 := climbs h0 (φ := fun t => -(v t / (u t * a t ^ e))) (φ' := fun t => (e * H t * (u t * v t) - (v1 t * u t - u1 t * v t)) * a t ^ e / (u t * a t ^ e) ^ 2) (fun t ht le => by
        have p := Real.rpow_pos_of_pos (pa t ht) e; have y := (U t ht le).1
        refine ((dv t ht).fun_div ((du t ht).fun_mul (da' t ht)) (by positivity)).fun_neg.congr_deriv ?_
        rw [← neg_div]; congr 1; ring) (fun t ht le => by
        have p := pa t ht; have q := pak t ht; have p' := Real.rpow_pos_of_pos p e
        have h := s.trans (m1 t ht le)
        have h1 : 0 ≤ a t ^ 3 / (a t + k) * (e * H t * (u t * v t) - (v1 t * u t - u1 t * v t)) := by
          have := nonneg_of_mul_nonneg_left h p'; linarith
        have h2 := nonneg_of_mul_nonneg_right h1 (by positivity)
        positivity) t ht le
    simp only [neg_le_neg_iff] at m2
    have p' := Real.rpow_pos_of_pos p e; have p0' := Real.rpow_pos_of_pos a0 e
    rw [Real.div_rpow p.le a0.le, div_mul_div_comm, div_le_div_iff₀ s1 (by positivity)]
    rw [div_le_div_iff₀ (by positivity) (by positivity)] at m2
    linarith
end core

/-! ### two universes, one clock -/

lemma size_scale (w : Law) (A : ℝ) (hk : 0 < 1 + 3 * w.lam / 2) (t : ℝ) : size w A (√(1 + 3 * w.lam / 2) * t) = size { w with lam := 0 } A t := by
  unfold size
  have e : √(w.Lam / (3 * (1 + 3 * w.lam / 2))) * √(1 + 3 * w.lam / 2) = √(w.Lam / (3 * (1 + 3 * 0 / 2))) := by
    rw [← Real.sqrt_mul' _ hk.le]; congr 1; generalize 1 + 3 * w.lam / 2 = F at *; field_simp; norm_num
  have : 3 / 2 * √(w.Lam / (3 * (1 + 3 * w.lam / 2))) * (√(1 + 3 * w.lam / 2) * t) = 3 / 2 * √(w.Lam / (3 * (1 + 3 * 0 / 2))) * t := by rw [← e]; ring
  simp only [this]

lemma size_inj (w : Law) {A : ℝ} (hk : 0 < 1 + 3 * w.lam / 2) (hL : 0 < w.Lam) (hA : 0 < A) {s t : ℝ} (hs : 0 < s) (ht : 0 < t) (e : size w A s = size w A t) : s = t := by
  have G := w.c.hG
  have c0 : 0 < (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) := by positivity
  have T := tempo_pos hk hL
  have h1 := mul_left_cancel₀ c0.ne' (show (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * tempo w * s) ^ (2 / 3 : ℝ) = (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * tempo w * t) ^ (2 / 3 : ℝ) from e)
  have h2 := Real.rpow_left_injOn (x := (2 / 3 : ℝ)) (by norm_num) (sinh_pos hk hL hs).le (sinh_pos hk hL ht).le h1
  exact mul_left_cancel₀ (by positivity) (Real.sinh_injective h2)

theorem r5' (w : Law) (A : ℝ) (q : Space) (T T' : Set ℝ) (a a' h h' : ℝ → ℝ) (t0 t0' : ℝ) (hl : 0 ≤ w.lam) (hL : 0 < w.Lam) (hA : 0 < A) (hq : q ≠ 0) (P : Pair w A q T T' a a' h h' t0 t0') :
    ∀ t ∈ T, ∀ t' ∈ T', t0 ≤ t → a t = a' t' → 0 < h t ∧ h t / h t0 ≤ h' t' / h' t0' ∧ h' t' / h' t0' ≤ h t / h t0 * (a t / a t0) ^ (9 * w.lam / 10) := by
  obtain ⟨⟨b, c, rfl⟩, ⟨b', c', rfl⟩, hF, hF', up, up', e1, e1', sm, sm', gr, gr', m0, m0', same, ps, ps', start, low, high⟩ := P
  intro t ht t' ht' le at'
  set f := 1 + 3 * w.lam / 2 with hf
  have f1 : 1 ≤ f := by rw [hf]; linarith
  have f0 : 0 < f := by linarith
  have sf : 0 < √f := Real.sqrt_pos.2 f0
  have sf2 : √f ^ 2 = f := Real.sq_sqrt f0.le
  have G := w.c.hG
  have pi := Real.pi_pos
  have n0 : 0 < ‖q‖ ^ 2 := by have := norm_pos_iff.2 hq; positivity
  have k0 : (0 : ℝ) < 1 + 3 * 0 / 2 := by norm_num
  obtain ⟨β, hβ, E⟩ := size_only (w := { w with lam := 0 }) (A := A) k0 hL hA (m0.1.trans m0.2) hF up (fun t ht => by rw [hub_rate]; have := e1 t ht; linarith)
  obtain ⟨β', hβ', E'⟩ := size_only (w := w) (A := A) f0 hL hA (m0'.1.trans m0'.2) hF' up' (fun t ht => by rw [hub_rate]; exact e1' t ht)
  let σ : ℝ → ℝ := fun t => β' + √f * (t - β)
  have as : ∀ t ∈ Ioo b c, σ t ∈ Ioo b' c' → a' (σ t) = a t := fun t ht hs => by
    rw [E' _ hs, E t ht]; simp only [σ]; rw [add_sub_cancel_left]; exact size_scale w A f0 _
  have back : ∀ t ∈ Ioo b c, ∀ t' ∈ Ioo b' c', a t = a' t' → σ t = t' := fun t ht t' ht' e => by
    rw [E t ht, E' t' ht', ← size_scale w A f0] at e
    have := size_inj w f0 hL hA (mul_pos sf (by linarith [ht.1])) (by linarith [ht'.1]) e
    simp only [σ]; linarith
  have σ0 := back t0 m0 t0' m0' same
  have σ1 := back t ht t' ht' at'
  let bb := max b (β + (b' - β') / √f)
  let cc := min c (β + (c' - β') / √f)
  have J : ∀ t, t ∈ Ioo bb cc ↔ t ∈ Ioo b c ∧ σ t ∈ Ioo b' c' := fun t => by
    have x1 : β + (b' - β') / √f < t ↔ b' < σ t := by simp only [σ]; rw [← lt_sub_iff_add_lt', div_lt_iff₀ sf]; constructor <;> intro h <;> linarith
    have x2 : t < β + (c' - β') / √f ↔ σ t < c' := by simp only [σ]; rw [← sub_lt_iff_lt_add', lt_div_iff₀ sf]; constructor <;> intro h <;> linarith
    simp only [bb, cc, mem_Ioo, max_lt_iff, lt_min_iff, x1, x2]; tauto
  have j0 : t0 ∈ Ioo bb cc := (J t0).2 ⟨m0, by rw [σ0]; exact m0'⟩
  have j1 : t ∈ Ioo bb cc := (J t).2 ⟨ht, by rw [σ1]; exact ht'⟩
  have pa : ∀ t ∈ Ioo b c, 0 < a t := hF.a0
  have pH : ∀ t ∈ Ioo b c, 0 < hub a t := fun t ht => div_pos (up t ht) (pa t ht)
  have da : ∀ t ∈ Ioo b c, HasDerivAt a (a t * hub a t) t := fun t ht => by
    have := pa t ht
    exact (((hF.a2 t ht).differentiableAt (by simp)).hasDerivAt).congr_deriv (by unfold hub; field_simp)
  have hS : ∀ t ∈ Ioo b c, σ t ∈ Ioo b' c' → hub a' (σ t) = hub a t / √f := fun t ht hs => by
    have x := e1' _ hs; rw [as t ht hs, ← e1 t ht] at x
    have y1 : 0 < hub a' (σ t) := div_pos (up' _ hs) (hF'.a0 _ hs)
    have y2 : 0 < √f * hub a' (σ t) := by positivity
    have : √f * hub a' (σ t) = hub a t := (pow_left_inj₀ y2.le (pH t ht).le two_ne_zero).1 (by rw [mul_pow, sf2]; exact x)
    rw [← this]; field_simp
  have dσ : ∀ t, HasDerivAt σ (√f) t := fun t => ((((hasDerivAt_id t).sub_const β).const_mul (√f)).const_add β').congr_deriv (mul_one _)
  have d1 : ∀ {T : Set ℝ} {h : ℝ → ℝ}, (∀ t ∈ T, ContDiffAt ℝ 2 h t) → ∀ t ∈ T, HasDerivAt h (deriv h t) t := fun H t ht => ((H t ht).differentiableAt (by simp)).hasDerivAt
  have d2 : ∀ {T : Set ℝ} {h : ℝ → ℝ}, (∀ t ∈ T, ContDiffAt ℝ 2 h t) → ∀ t ∈ T, HasDerivAt (deriv h) (deriv (deriv h) t) t := fun H t ht => ((cd_deriv (H t ht)).differentiableAt (by simp)).hasDerivAt
  set g := 4 * Real.pi * w.c.G * A with hg
  have g0 : 0 < g := by positivity
  have wd : ∀ (a : ℝ → ℝ) (t : ℝ), 0 < a t → wide w.c.G A q a t = 3 * g / ‖q‖ ^ 2 / a t := fun a t p => by unfold wide; rw [hg]; field_simp; ring
  have pitch0 : pitch a h t0 = deriv h t0 / (hub a t0 * h t0) := rfl
  have pitch1 : pitch a' h' t0' = (√f * deriv h' (σ t0)) / (hub a t0 * h' (σ t0)) := by
    unfold pitch; rw [← σ0, hS t0 m0 (by rw [σ0]; exact m0')]
    have := pH t0 m0; have : 0 < h' (σ t0) := by rw [σ0]; exact ps'
    field_simp
  have H0 := pH t0 m0; have A0 := pa t0 m0
  have ps1 : 0 < h' (σ t0) := by rw [σ0]; exact ps'
  have main := compare (b := bb) (c := cc) (t0 := t0) (g := g) (k := 3 * g / ‖q‖ ^ 2) (L := w.Lam) (F := f) (a := a) (H := hub a) (u := h) (u1 := deriv h) (v := fun t => h' (σ t)) (v1 := fun t => √f * deriv h' (σ t))
    j0 g0 (by positivity) hL.le f1 (fun t ht => pa t ((J t).1 ht).1) (fun t ht => pH t ((J t).1 ht).1)
    (fun t ht => by have := pa t ((J t).1 ht).1; rw [e1 t ((J t).1 ht).1, hg]; field_simp; ring)
    (fun t ht => da t ((J t).1 ht).1)
    (fun t ht => by
      have ht := ((J t).1 ht).1
      have s := second_of (k := 1) (A := w.c.G * A) (Lam := w.Lam) isOpen_Ioo hF (fun s hs => by rw [hub_rate, e1 s hs]; ring) ht (up t ht).ne'
      have r := hF.drate ht
      rw [hub_rate] at s r
      refine r.differentiableAt.hasDerivAt.congr_deriv ?_
      rw [one_mul, div_one] at s; rw [s, hg]; ring)
    (fun t ht => d1 sm t ((J t).1 ht).1)
    (fun t ht => by
      have ht := ((J t).1 ht).1; have p := pa t ht
      refine (d2 sm t ht).congr_deriv ?_
      have x := gr t ht; unfold pull at x; rw [wd a t p] at x
      rw [eq_sub_of_add_eq x, hg]; field_simp; ring)
    (fun t ht => ((d1 sm' _ ((J t).1 ht).2).comp t (dσ t)).congr_deriv (mul_comm _ _))
    (fun t ht => by
      obtain ⟨ht, hs⟩ := (J t).1 ht; have p := pa t ht
      refine (((d2 sm' _ hs).comp t (dσ t)).const_mul (√f)).congr_deriv ?_
      have x := gr' _ hs; unfold pull at x; rw [wd a' (σ t) (by rw [as t ht hs]; exact p), as t ht hs, hS t ht hs] at x
      rw [eq_sub_of_add_eq x, hg]
      have : f = √f ^ 2 := sf2.symm
      rw [this, Real.sqrt_sq sf.le]
      field_simp; ring)
    ps ps1
    (by
      rw [wd a t0 A0, pitch0] at start
      have : 0 < hub a t0 * h t0 := by positivity
      rw [mul_div_assoc', le_div_iff₀ this] at start
      have x := mul_le_mul_of_nonneg_left start A0.le
      calc a t0 * (hub a t0 * h t0) = a t0 * (1 * (hub a t0 * h t0)) := by ring
        _ ≤ _ := x
        _ = _ := by field_simp)
    (by
      rw [pitch0, pitch1, div_le_div_iff₀ (by positivity) (by positivity)] at low
      exact le_of_mul_le_mul_left (by linarith : hub a t0 * (deriv h t0 * h' (σ t0)) ≤ hub a t0 * (√f * deriv h' (σ t0) * h t0)) H0)
    (by
      have e : 9 * w.lam / 10 = 3 / 5 * (f - 1) := by rw [hf]; ring
      rw [pitch0, pitch1, e, div_add' _ _ _ (by positivity), div_le_div_iff₀ (by positivity) (by positivity)] at high
      refine le_of_mul_le_mul_left (?_ : hub a t0 * (√f * deriv h' (σ t0) * h t0) ≤ hub a t0 * (deriv h t0 * h' (σ t0) + 3 / 5 * (f - 1) * (hub a t0 * h t0 * h' (σ t0)))) H0
      linarith)
    t j1 le
  have e : 9 * w.lam / 10 = 3 / 5 * (f - 1) := by rw [hf]; ring
  rw [e, ← σ0, ← σ1]; exact main

theorem r5 : R5 := fun w A q T T' a a' h h' t0 t0' hl hL hA hq P t ht t' ht' le e => (r5' w A q T T' a a' h h' t0 t0' hl hL hA hq P t ht t' ht' le e).2

lemma small_power : (1091 : ℝ) ^ (9 * (1 / 1000 : ℝ) / 10) < 101 / 100 := by
  have l : Real.log 1091 < 7 := by
    rw [Real.log_lt_iff_lt_exp (by norm_num)]
    have e := Real.exp_one_gt_d9
    have : Real.exp 7 = Real.exp 1 ^ 7 := by rw [← Real.exp_nat_mul]; norm_num
    rw [this]
    calc (1091 : ℝ) < 2.7182818283 ^ 7 := by norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) e.le 7
  rw [Real.rpow_def_of_pos (by norm_num)]
  have x : Real.log 1091 * (9 * (1 / 1000) / 10) ≤ 63 / 10000 := by linarith
  refine (Real.exp_le_exp.2 x).trans_lt ?_
  have y := Real.add_one_le_exp (-(63 / 10000) : ℝ)
  rw [Real.exp_neg] at y
  have z := Real.exp_pos (63 / 10000)
  have : (9937 / 10000 : ℝ) * Real.exp (63 / 10000) ≤ 1 := by
    have := mul_le_mul_of_nonneg_right y z.le
    rw [inv_mul_cancel₀ z.ne'] at this; linarith
  linarith

theorem r6 : R6 := by
  refine ⟨?_, ?_⟩
  · intro w A q T T' a a' h h' t0 t0' hl hL hA hq P t ht t' ht' le e far
    obtain ⟨p, x, y⟩ := r5' w A q T T' a a' h h' t0 t0' (by rw [hl]; norm_num) hL hA hq P t ht t' ht' le e
    have p0 := P.pos
    have a0 := P.fine.a0 t0 P.mem
    have a1 := P.fine.a0 t ht
    have r0 : 0 < h t / h t0 := by positivity
    have z : (a t / a t0) ^ (9 * w.lam / 10) ≤ 1091 ^ (9 * (1 / 1000 : ℝ) / 10) := by
      rw [hl]; exact Real.rpow_le_rpow (by positivity) ((div_le_iff₀ a0).2 far) (by norm_num)
    have z' := z.trans_lt small_power
    have u1 : 1 ≤ h' t' / h' t0' / (h t / h t0) := (one_le_div r0).2 x
    have u2 : h' t' / h' t0' / (h t / h t0) ≤ (a t / a t0) ^ (9 * w.lam / 10) := (div_le_iff₀ r0).2 (by rw [mul_comm]; exact y)
    rw [abs_of_nonneg (by linarith)]; linarith
  · intro lam hl p
    have s0 : 0 ≤ 25 + 36 * lam := by linarith
    have s := Real.sq_sqrt s0
    have s1 : 5 ≤ √(25 + 36 * lam) := Real.le_sqrt_of_sq_le (by linarith)
    have s2 : √(25 + 36 * lam) ≤ 5 + 18 / 5 * lam := by rw [Real.sqrt_le_left (by linarith)]; nlinarith
    refine ⟨?_, ?_, ?_⟩ <;> simp only [p]
    · linarith
    · linarith
    · linarith

end LCC4
