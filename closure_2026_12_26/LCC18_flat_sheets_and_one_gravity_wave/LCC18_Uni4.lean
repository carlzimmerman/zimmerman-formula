import LCC18_Uni3
import LCC18_Statement
import LCC15_World1
/-! The universe that parts: its volume `room` and its shape obey the equations in `Grows`; so it is a motion that the action allows, made of flat sheets with straight axes, within the limits (H5, part (a)). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC9 (Glued cube)
open LCC10 (Shape mix Real3)
open LCC13.World (glued_time soft_time cube_vol space_div stuff)

section
variable (w : Law) (D p q t0 : ℝ)
/-- the slope of `room` -/
noncomputable def vd (t : ℝ) : ℝ := 4 * Real.pi * w.c.G * D / w.Lam * (√(3 * w.Lam) * Real.sinh (√(3 * w.Lam) * t)) + |p| / √w.Lam * (√(3 * w.Lam) * Real.cosh (√(3 * w.Lam) * t))
/-- across the sheets, and the two ways along them -/
def sg (i : Fin 3) : ℝ := ![0, 1, -1] i
/-- lengths squared, and the rates at which lengths grow -/
noncomputable def XX (i : Fin 3) (t : ℝ) : ℝ := room w D p t ^ (2 / 3 : ℝ) * Real.exp (2 * (sg i * lean w D p q t0 t))
noncomputable def KK (i : Fin 3) (t : ℝ) : ℝ := (vd w D p t / 3 + sg i * p) / room w D p t

lemma room_c {n : WithTop ℕ∞} : ContDiff ℝ n (room w D p) := by unfold room; fun_prop
lemma vd_c {n : WithTop ℕ∞} : ContDiff ℝ n (vd w D p) := by unfold vd; fun_prop

lemma room_d (t : ℝ) : HasDerivAt (room w D p) (vd w D p t) t := by
  have l : HasDerivAt (fun t : ℝ => √(3 * w.Lam) * t) √(3 * w.Lam) t := by simpa using (hasDerivAt_id t).const_mul √(3 * w.Lam)
  refine (((l.cosh.sub_const 1).const_mul (4 * Real.pi * w.c.G * D / w.Lam)).add (l.sinh.const_mul (|p| / √w.Lam))).congr_deriv ?_
  unfold vd; ring

variable {w D} (hL : 0 < w.Lam) (hD : 0 < D)
include hL

lemma vd_d (t : ℝ) : HasDerivAt (vd w D p) (3 * w.Lam * room w D p t + 12 * Real.pi * w.c.G * D) t := by
  have l : HasDerivAt (fun t : ℝ => √(3 * w.Lam) * t) √(3 * w.Lam) t := by simpa using (hasDerivAt_id t).const_mul √(3 * w.Lam)
  refine (((l.sinh.const_mul √(3 * w.Lam)).const_mul (4 * Real.pi * w.c.G * D / w.Lam)).add ((l.cosh.const_mul √(3 * w.Lam)).const_mul (|p| / √w.Lam))).congr_deriv ?_
  have s : √(3 * w.Lam) ^ 2 = 3 * w.Lam := Real.sq_sqrt (by positivity)
  have e : 12 * Real.pi * w.c.G * D = 4 * Real.pi * w.c.G * D / w.Lam * (3 * w.Lam) := by field_simp; ring
  unfold room; rw [e]
  linear_combination (4 * Real.pi * w.c.G * D / w.Lam * Real.cosh (√(3 * w.Lam) * t) + |p| / √w.Lam * Real.sinh (√(3 * w.Lam) * t)) * s

/-- the first equation: V'^2 = 3 Lam V^2 + 24 pi G D V + 3 p^2 -/
lemma room_sq (t : ℝ) : vd w D p t ^ 2 = 3 * w.Lam * room w D p t ^ 2 + 24 * Real.pi * w.c.G * D * room w D p t + 3 * p ^ 2 := by
  have s : √(3 * w.Lam) ^ 2 = 3 * w.Lam := Real.sq_sqrt (by positivity)
  have c := Real.cosh_sq (√(3 * w.Lam) * t)
  have b : (|p| / √w.Lam) ^ 2 * w.Lam = p ^ 2 := by rw [div_pow, sq_abs, Real.sq_sqrt hL.le]; field_simp
  have e : 24 * Real.pi * w.c.G * D = 2 * (4 * Real.pi * w.c.G * D / w.Lam) * (3 * w.Lam) := by field_simp; ring
  unfold vd room; rw [e]
  generalize 4 * Real.pi * w.c.G * D / w.Lam = al at *
  generalize |p| / √w.Lam = be at *
  generalize Real.cosh (√(3 * w.Lam) * t) = C at *
  generalize Real.sinh (√(3 * w.Lam) * t) = S at *
  linear_combination (al * S + be * C) ^ 2 * s + 3 * b + 3 * w.Lam * (be ^ 2 - al ^ 2) * c

include hD
lemma room_pos {t : ℝ} (ht : 0 < t) : 0 < room w D p t := by
  have G := w.c.hG
  have pi := Real.pi_pos
  have s : 0 < √(3 * w.Lam) * t := mul_pos (Real.sqrt_pos.2 (by positivity)) ht
  have c : 0 < Real.cosh (√(3 * w.Lam) * t) - 1 := sub_pos.2 (Real.one_lt_cosh.2 s.ne')
  have h := (Real.sinh_pos_iff.2 s).le
  unfold room; positivity

lemma lean_d (h0 : 0 < t0) {t : ℝ} (ht : 0 < t) : HasDerivAt (lean w D p q t0) (p / room w D p t) t := by
  have c : ContinuousOn (fun s => 1 / room w D p s) (Ioi 0) := continuousOn_const.div (room_c w D p (n := 0)).continuous.continuousOn fun s hs => (room_pos p hL hD hs).ne'
  have i : IntervalIntegrable (fun s => 1 / room w D p s) volume t0 t := (c.mono fun s hs => lt_of_lt_of_le (lt_min h0 ht) hs.1).intervalIntegrable
  have := intervalIntegral.integral_hasDerivAt_right i (c.stronglyMeasurableAtFilter isOpen_Ioi t ht) (c.continuousAt (isOpen_Ioi.mem_nhds ht))
  refine ((this.const_mul p).const_add q).congr_deriv ?_
  ring

lemma lean_c (h0 : 0 < t0) {t : ℝ} (ht : 0 < t) : ContDiffAt ℝ 2 (lean w D p q t0) t := by
  have o : ContDiffOn ℝ (1 + 1) (lean w D p q t0) (Ioi 0) := by
    refine (contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioi).2 ⟨fun s hs => (lean_d p q t0 hL hD h0 hs).differentiableAt.differentiableWithinAt, by simp, ?_⟩
    exact (contDiffOn_const.div (room_c w D p).contDiffOn fun s hs => (room_pos p hL hD hs).ne' : ContDiffOn ℝ 1 (fun s => p / room w D p s) (Ioi 0)).congr fun s hs => (lean_d p q t0 hL hD h0 hs).deriv
  rw [one_add_one_eq_two] at o
  exact o.contDiffAt (isOpen_Ioi.mem_nhds ht)

lemma XX_pos (i : Fin 3) {t : ℝ} (ht : 0 < t) : 0 < XX w D p q t0 i t := mul_pos (Real.rpow_pos_of_pos (room_pos p hL hD ht) _) (Real.exp_pos _)

omit hL hD in
lemma sg_sum : sg 0 + sg 1 + sg 2 = 0 := by simp [sg]

lemma XX_sq {t : ℝ} (ht : 0 < t) : room w D p t ^ 2 = XX w D p q t0 0 t * XX w D p q t0 1 t * XX w D p q t0 2 t := by
  have V := room_pos p hL hD ht
  have a : (room w D p t ^ (2 / 3 : ℝ)) ^ 3 = room w D p t ^ 2 := by rw [← Real.rpow_natCast, ← Real.rpow_mul V.le, ← Real.rpow_natCast]; norm_num
  have b : Real.exp (2 * (sg 0 * lean w D p q t0 t)) * Real.exp (2 * (sg 1 * lean w D p q t0 t)) * Real.exp (2 * (sg 2 * lean w D p q t0 t)) = 1 := by
    rw [← Real.exp_add, ← Real.exp_add, ← Real.exp_zero]; congr 1; linear_combination 2 * lean w D p q t0 t * sg_sum
  unfold XX
  rw [← a]; linear_combination -(room w D p t ^ (2 / 3 : ℝ)) ^ 3 * b

lemma XX_d (h0 : 0 < t0) (i : Fin 3) {t : ℝ} (ht : 0 < t) : HasDerivAt (XX w D p q t0 i) (2 * XX w D p q t0 i t * KK w D p i t) t := by
  have V := room_pos p hL hD ht
  have a := (room_d w D p t).rpow_const (p := (2 / 3 : ℝ)) (Or.inl V.ne')
  have b := (((lean_d p q t0 hL hD h0 ht).const_mul (sg i)).const_mul 2).exp
  refine (a.mul b).congr_deriv ?_
  have r : room w D p t ^ (2 / 3 - 1 : ℝ) = room w D p t ^ (2 / 3 : ℝ) / room w D p t := by rw [Real.rpow_sub V, Real.rpow_one]
  unfold XX KK; rw [r]; field_simp

lemma XX_c (h0 : 0 < t0) (i : Fin 3) {t : ℝ} (ht : 0 < t) : ContDiffAt ℝ 2 (XX w D p q t0 i) t :=
  ((room_c w D p).contDiffAt.rpow_const_of_ne (room_pos p hL hD ht).ne').mul (contDiffAt_const.mul (contDiffAt_const.mul (lean_c p q t0 hL hD h0 ht))).exp

/-- the universe that parts obeys the equations -/
theorem grows (h0 : 0 < t0) : Grows w D (Ioi 0) (XX w D p q t0) (KK w D p) (room w D p) where
  pos i _ ht := XX_pos p q t0 hL hD i ht
  dX i _ ht := XX_d p q t0 hL hD h0 i ht
  cX i _ ht := XX_c p q t0 hL hD h0 i ht
  ck i t ht := (((vd_c w D p).contDiffAt.div_const 3).add contDiffAt_const).div (room_c w D p).contDiffAt (room_pos p hL hD ht).ne'
  V0 _ ht := room_pos p hL hD ht
  cV t _ := (room_c w D p).contDiffAt
  sq _ ht := XX_sq p q t0 hL hD ht
  first t ht := by
    have V := (room_pos p hL hD ht).ne'
    have s := room_sq (D := D) p hL t
    unfold pr KK
    simp only [sg, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons, Matrix.cons_val]
    field_simp
    linear_combination 3 * s
  second i t ht := by
    have V := (room_pos p hL hD ht).ne'
    have x0 := (XX_pos p q t0 hL hD i ht).ne'
    have s := room_sq (D := D) p hL t
    have e : cb (XX w D p q t0) (KK w D p) (room w D p) i =ᶠ[𝓝 t] fun t => (sg i * p - 2 / 3 * vd w D p t) / XX w D p q t0 i t := by
      filter_upwards [isOpen_Ioi.mem_nhds ht] with z hz
      have V := (room_pos p hL hD hz).ne'
      unfold cb sm KK
      congr 1; field_simp
      linear_combination (-3 * p) * sg_sum
    refine HasDerivAt.congr_of_eventuallyEq ?_ e
    refine (((vd_d p hL t).const_mul (2 / 3)).const_sub (sg i * p)).div (XX_d p q t0 hL hD h0 i ht) x0 |>.congr_deriv ?_
    have k : sm (KK w D p) t = vd w D p t / room w D p t := by unfold sm KK; field_simp; linear_combination 3 * p * sg_sum
    have r : pr (KK w D p) t = w.Lam + 8 * Real.pi * w.c.G * D / room w D p t := by
      unfold pr KK
      simp only [sg, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons, Matrix.cons_val]
      field_simp
      linear_combination 3 * s
    unfold ca; rw [k, r]; unfold KK
    field_simp; ring
end
end LCC18.Uni
