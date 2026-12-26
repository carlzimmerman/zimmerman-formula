import LCC8_Statement
import LCC2_Curvature
import LCC2_Extra
/-! V1 to V3: the clock's acceleration from Christoffel's symbols, what it is at rest, and what Q asks of kap. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

/-! ### the slope of the lapse -/
section smooth
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {g : E → Tab} {x : E}

lemma cd_lapse {n : WithTop ℕ∞} (h : ∀ a b, ContDiffAt ℝ n (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) : ContDiffAt ℝ n (fun z => lapse (g z)) x := by
  have p : -(g x)⁻¹ 0 0 ≠ 0 := by linarith
  unfold lapse
  exact contDiffAt_const.div ((cd_inv h d 0 0).neg.sqrt p) (Real.sqrt_ne_zero'.2 (by linarith))

lemma lapse_pos {g : Tab} (i : g⁻¹ 0 0 < 0) : 0 < lapse g := one_div_pos.2 (Real.sqrt_pos.2 (by linarith))

lemma lapse_sq {g : Tab} (i : g⁻¹ 0 0 < 0) : lapse g ^ 2 * g⁻¹ 0 0 = -1 := by
  have p : 0 < -g⁻¹ 0 0 := by linarith
  have n : g⁻¹ 0 0 ≠ 0 := by linarith
  unfold lapse; rw [div_pow, Real.sq_sqrt p.le, one_pow, div_neg, neg_mul, one_div_mul_cancel n]

lemma d_lapse (h : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) (v : E) :
    fderiv ℝ (fun z => lapse (g z)) x v = lapse (g x) ^ 3 / 2 * -∑ a, ∑ b, (g x)⁻¹ 0 a * fderiv ℝ (fun z => g z a b) x v * (g x)⁻¹ b 0 := by
  have p : 0 < -(g x)⁻¹ 0 0 := by linarith
  have q := Real.sqrt_pos.2 p
  have hi : DifferentiableAt ℝ (fun z => (g z)⁻¹ 0 0) x := (cd_inv h d 0 0).differentiableAt (by simp)
  have hf : HasDerivAt (fun u : ℝ => 1 / √(-u)) ((1 / √(-(g x)⁻¹ 0 0)) ^ 3 / 2) ((g x)⁻¹ 0 0) := by
    have := ((hasDerivAt_neg ((g x)⁻¹ 0 0)).sqrt p.ne').inv q.ne'
    simp only [one_div]
    refine this.congr_deriv ?_
    field_simp
  have hl := HasDerivAt.comp_hasFDerivAt (f := fun z => (g z)⁻¹ 0 0) x hf hi.hasFDerivAt
  change HasFDerivAt (fun z => lapse (g z)) _ x at hl
  rw [hl.fderiv, smul_apply, smul_eq_mul, d_inv h d]; rfl
end smooth

/-! ### any space-time -/
section event
variable {g : Event → Tab} {x : Event}

lemma low_eq (d : (g x).det ≠ 0) (m : Fin 4) : low g m x = if m = 0 then -lapse (g x) else 0 := by
  have h : ∑ a, g x m a * (g x)⁻¹ a 0 = (1 : Tab) m 0 := by
    rw [← Matrix.mul_apply, Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 d)]
  have e : low g m x = -lapse (g x) * ∑ a, g x m a * (g x)⁻¹ a 0 := by
    unfold low clock; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun a _ => by ring
  rw [e, h, Matrix.one_apply]; split_ifs <;> simp

variable (h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0)
include h1 d

lemma low_near (m : Fin 4) : low g m =ᶠ[𝓝 x] fun z => if m = 0 then -lapse (g z) else 0 :=
  (near_det (fun a b => (h1 a b).continuousAt) d).mono fun _ hz => low_eq hz m

include i

omit i in
lemma low_slope (k m : Fin 4) : D k (low g m) x = if m = 0 then -D k (fun z => lapse (g z)) x else 0 := by
  unfold D; rw [(low_near h1 d m).fderiv_eq]
  by_cases h : m = 0
  · simp only [h, ite_true]; rw [fderiv_fun_neg]; rfl
  · simp only [h, ite_false]; rw [fderiv_const_apply]; rfl

lemma lapse_slope (k : Fin 4) : D k (fun z => lapse (g z)) x = lapse (g x) ^ 3 / 2 * dinv (g x) (slopes g x) k 0 0 := d_lapse h1 d i _

lemma acc_eq (hs : ∀ z, (g z).IsSymm) (m : Fin 4) :
    acc g m x = D m (fun z => lapse (g z)) x / lapse (g x) - (if m = 0 then ∑ k, clock (g x) k * D k (fun z => lapse (g z)) x else 0) := by
  have N0 := (lapse_pos i).ne'
  have sI : ∀ a b, (g x)⁻¹ a b = (g x)⁻¹ b a := fun a b => ((hs x).inv).apply b a
  have ks : ∀ c a b, slopes g x c a b = slopes g x c b a := fun c a b => by
    unfold slopes D; congr 3; funext w; exact (hs w).apply b a
  have c0 : ∀ k, ∑ c, Chr g c k m x * low g c x = -lapse (g x) * Chr g 0 k m x := fun k => by
    rw [Finset.sum_eq_single (0 : Fin 4) (fun c _ hc => by rw [low_eq d, ite_eq_right hc, mul_zero]) (by simp), low_eq d, ite_eq_left rfl]; ring
  have key : ∑ k, clock (g x) k * (lapse (g x) * Chr g 0 k m x) = lapse (g x) ^ 2 / 2 * dinv (g x) (slopes g x) m 0 0 := by
    have e1 : ∑ k, clock (g x) k * (lapse (g x) * Chr g 0 k m x) =
        -(lapse (g x) ^ 2 / 2) * ∑ k, ∑ j, (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * (slopes g x k j m + slopes g x m j k - slopes g x j k m) := by
      rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun k _ => ?_
      unfold Chr Gam clock; rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [sI k 0]; ring
    have e2 : ∑ k, ∑ j, (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * slopes g x k j m = ∑ k, ∑ j, (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * slopes g x j k m := by
      rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => by ring
    have e3 : ∑ k, ∑ j, (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * (slopes g x k j m + slopes g x m j k - slopes g x j k m) =
        ∑ k, ∑ j, (g x)⁻¹ 0 k * slopes g x m k j * (g x)⁻¹ j 0 := by
      have : ∀ k j, (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * (slopes g x k j m + slopes g x m j k - slopes g x j k m) =
          (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * slopes g x k j m - (g x)⁻¹ 0 k * (g x)⁻¹ 0 j * slopes g x j k m + (g x)⁻¹ 0 k * slopes g x m k j * (g x)⁻¹ j 0 := fun k j => by
        rw [sI j 0, ks m k j]; ring
      simp only [this, Finset.sum_add_distrib, Finset.sum_sub_distrib]; rw [e2]; ring
    rw [e1, e3, dinv]; ring
  have e4 : acc g m x = ∑ k, clock (g x) k * (lapse (g x) * Chr g 0 k m x) + ∑ k, clock (g x) k * D k (low g m) x := by
    rw [← Finset.sum_add_distrib]; unfold acc
    exact Finset.sum_congr rfl fun k _ => by rw [c0]; ring
  rw [e4, key, lapse_slope h1 d i m]
  have e5 : ∑ k, clock (g x) k * D k (low g m) x = -(if m = 0 then ∑ k, clock (g x) k * D k (fun z => lapse (g z)) x else 0) := by
    simp only [low_slope h1 d]
    split_ifs
    · rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
    · simp
  rw [e5]; field_simp; ring
end event

theorem v1 : V1 := by
  intro g y x hs h1 hy hd i
  have d := hd.ne
  have N0 := lapse_pos i
  have n0 := N0.ne'
  have dN : DifferentiableAt ℝ (fun z => lapse (g z)) x := (cd_lapse h1 d i).differentiableAt (by simp)
  have A := acc_eq h1 d i hs
  have L := low_eq (g := g) (x := x) d
  have dlog : ∀ k, D k (fun z => Real.log (lapse (g z))) x = D k (fun z => lapse (g z)) x / lapse (g x) := fun k => by
    unfold D; rw [(dN.hasFDerivAt.log n0).fderiv, smul_apply, smul_eq_mul]; ring
  have dNy : ∀ k, D k (fun z => lapse (g z) * y z) x = lapse (g x) * D k y x + y x * D k (fun z => lapse (g z)) x := fun k => by
    unfold D; rw [fderiv_fun_mul dN hy]; simp [smul_eq_mul]
  have p2 : ∀ m, acc g m x = along g (fun z => Real.log (lapse (g z))) m x := fun m => by
    rw [A m, along, L m]; simp only [dlog]
    split_ifs with h
    · have : ∑ k, clock (g x) k * (D k (fun z => lapse (g z)) x / lapse (g x)) = (∑ k, clock (g x) k * D k (fun z => lapse (g z)) x) / lapse (g x) := by
        rw [Finset.sum_div]; exact Finset.sum_congr rfl fun k _ => by ring
      rw [this]; field_simp; ring
    · ring
  have sN : ∑ k, clock (g x) k * D k (fun z => lapse (g z) * y z) x = lapse (g x) * ∑ k, clock (g x) k * D k y x + y x * ∑ k, clock (g x) k * D k (fun z => lapse (g z)) x := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun k _ => by rw [dNy]; ring
  have p3 : ∀ m, along g y m x + y x * acc g m x = along g (fun z => lapse (g z) * y z) m x / lapse (g x) := fun m => by
    rw [A m, along, along, L m, dNy, sN]
    split_ifs <;> field_simp <;> ring
  refine ⟨L, p2, p3, fun m => ?_, fun P hP => ?_⟩
  · have dA : ∀ k j, D k (fun z => y z * low g j z) x = if j = 0 then -D k (fun z => lapse (g z) * y z) x else 0 := fun k j => by
      have e : (fun z => y z * low g j z) =ᶠ[𝓝 x] fun z => if j = 0 then -(lapse (g z) * y z) else 0 :=
        (low_near h1 d j).mono fun z hz => by simp only [hz]; split_ifs <;> ring
      unfold D; rw [e.fderiv_eq]
      by_cases h : j = 0
      · simp only [h, ite_true]; rw [fderiv_fun_neg]; rfl
      · simp only [h, ite_false]; rw [fderiv_const_apply]; rfl
    have c0 : clock (g x) 0 = 1 / lapse (g x) := by
      have := lapse_sq i; unfold clock; field_simp; linarith
    have s2 : ∑ k, clock (g x) k * D m (fun z => y z * low g k z) x = -(D m (fun z => lapse (g z) * y z) x / lapse (g x)) := by
      rw [Finset.sum_eq_single (0 : Fin 4) (fun c _ hc => by rw [dA, ite_eq_right hc, mul_zero]) (by simp), dA, ite_eq_left rfl, c0]; ring
    simp only [mul_sub, Finset.sum_sub_distrib]
    rw [s2, p3 m, along, L m]
    simp only [dA]
    split_ifs with h
    · have : ∑ k, clock (g x) k * -D k (fun z => lapse (g z) * y z) x = -∑ k, clock (g x) k * D k (fun z => lapse (g z) * y z) x := by
        rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun k _ => by ring
      rw [this]; field_simp; ring
    · simp
  · have P0 : P 0 = 0 := by
      rw [Finset.sum_eq_single (0 : Fin 4) (fun c _ hc => by rw [L, ite_eq_right hc, mul_zero]) (by simp), L, ite_eq_left rfl] at hP
      have : P 0 * lapse (g x) = 0 := by linarith
      exact (mul_eq_zero.1 this).resolve_right n0
    refine ⟨P0, ?_⟩
    simp only [p3]
    rw [Fin.sum_univ_succ, P0, zero_mul, zero_add, Finset.sum_div]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [along, L, ite_eq_right (Fin.succ_ne_zero j)]; ring

/-! ### at rest -/
section rest
variable {g : Space → Tab} {x : Space}

lemma lapse_grad (h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) :
    gradient (fun z => lapse (g z)) x = lapse (g x) • lean (g x) (still g x) := by
  ext j
  rw [← grad_coord, d_lapse h1 d i]
  change _ = lapse (g x) * (lapse (g x) ^ 2 / 2 * dinv (g x) (still g x) j.succ 0 0)
  have : dinv (g x) (still g x) j.succ 0 0 = -∑ a, ∑ b, (g x)⁻¹ 0 a * fderiv ℝ (fun z => g z a b) x (EuclideanSpace.single j 1) * (g x)⁻¹ b 0 := rfl
  rw [this]; ring

/-- the slope of N y is N times (slope of y + y a) -/
lemma grad_red (h1 : ∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) (d : (g x).det ≠ 0) (i : (g x)⁻¹ 0 0 < 0) {y : Space → ℝ} (hy : DifferentiableAt ℝ y x) :
    gradient (fun z => lapse (g z) * y z) x = lapse (g x) • (gradient y x + y x • lean (g x) (still g x)) := by
  have dN : DifferentiableAt ℝ (fun z => lapse (g z)) x := (cd_lapse h1 d i).differentiableAt (by simp)
  ext j
  have a1 := congrArg (fun v : Space => v j) (lapse_grad h1 d i)
  simp only [PiLp.smul_apply, smul_eq_mul] at a1
  rw [← grad_coord, fderiv_fun_mul dN hy, add_apply, smul_apply, smul_apply, grad_coord, grad_coord, a1]
  simp only [PiLp.smul_apply, PiLp.add_apply, smul_eq_mul]; ring

lemma vol_room {g : Tab} (hd : g.det < 0) (i : g⁻¹ 0 0 < 0) : vol g = lapse g * room g := by
  have m : (g.updateRow 0 (Pi.single 0 1)).det = (g.submatrix Fin.succ Fin.succ).det := by
    rw [Matrix.det_succ_row_zero, Finset.sum_eq_single (0 : Fin 4) (fun c _ hc => by simp [Matrix.updateRow_self, hc]) (by simp)]
    simp only [Matrix.updateRow_self, Pi.single_eq_same, Fin.val_zero, pow_zero, one_mul]
    congr 1
  have e : g⁻¹ 0 0 = g.det⁻¹ * (g.submatrix Fin.succ Fin.succ).det := by rw [inv_entry, m]
  have r : (g.submatrix Fin.succ Fin.succ).det = -g⁻¹ 0 0 * -g.det := by rw [e]; field_simp [hd.ne]
  have p : 0 < -g⁻¹ 0 0 := by linarith
  have q := Real.sqrt_pos.2 p
  unfold vol lapse room
  rw [r, Real.sqrt_mul p.le]; field_simp
end rest

theorem v2 : V2 := by
  refine ⟨fun g y e P hs h1 hy hd i => ?_, fun g x h1 hd i => lapse_grad h1 hd.ne i, fun g hd i => vol_room hd i⟩
  have pc : ContDiff ℝ 1 place := placeL.contDiff
  have h1' : ∀ a b, ContDiffAt ℝ 1 (fun z => g (place z) a b) e := fun a b => (h1 a b).comp e pc.contDiffAt
  have st : slopes (fun e => g (place e)) e = still g (place e) := u2.2 g e fun a b => (h1 a b).differentiableAt (by simp)
  have dy : ∀ j : Fin 3, D j.succ (fun e => y (place e)) e = gradient y (place e) j := fun j => by
    have l : HasFDerivAt (fun e => y (place e)) ((fderiv ℝ y (place e)).comp placeL) e := hy.hasFDerivAt.comp e placeL.hasFDerivAt
    have z1 : place (Pi.single j.succ 1) = EuclideanSpace.single j 1 := by ext k; simp [place, Pi.single_apply]
    unfold D; rw [l.fderiv, ContinuousLinearMap.comp_apply, placeL_eq, z1, grad_coord]
  have ac : ∀ j : Fin 3, acc (fun e => g (place e)) j.succ e = lean (g (place e)) (still g (place e)) j := fun j => by
    rw [acc_eq h1' hd.ne i (fun z => hs _), ite_eq_right (Fin.succ_ne_zero j), lapse_slope h1' hd.ne i, st, sub_zero]
    change _ = lapse (g (place e)) ^ 2 / 2 * dinv (g (place e)) (still g (place e)) j.succ 0 0
    have := (lapse_pos i).ne'
    field_simp
  have lo : ∀ j : Fin 3, low (fun e => g (place e)) j.succ e = 0 := fun j => by rw [low_eq (g := fun e => g (place e)) hd.ne, ite_eq_right (Fin.succ_ne_zero j)]
  rw [Fin.sum_univ_succ, Fin.cons_zero, zero_mul, zero_add]
  simp only [Fin.cons_succ, ac, along, lo, dy, zero_mul, add_zero]
  rw [inner3, inner3, Fin.sum_univ_three]; ring

/-! ### what Q asks of kap -/
section global
variable {g : Space → Tab} (h1 : ∀ a b, ContDiff ℝ 1 fun x => g x a b) (hd : ∀ x, (g x).det < 0) (hi : ∀ x, (g x)⁻¹ 0 0 < 0)
include h1 hd hi

lemma lapse_c1 : ContDiff ℝ 1 fun x => lapse (g x) := contDiff_iff_contDiffAt.2 fun x => cd_lapse (fun a b => (h1 a b).contDiffAt) (hd x).ne (hi x)

lemma lean_cont : Continuous fun x => lean (g x) (still g x) := by
  have e : (fun x => lean (g x) (still g x)) = fun x => (lapse (g x))⁻¹ • gradient (fun z => lapse (g z)) x := by
    funext x; rw [lapse_grad (fun a b => (h1 a b).contDiffAt) (hd x).ne (hi x), smul_smul, inv_mul_cancel₀ (lapse_pos (hi x)).ne', one_smul]
  have l := lapse_c1 h1 hd hi
  rw [e]
  exact (l.continuous.inv₀ fun x => (lapse_pos (hi x)).ne').smul ((InnerProductSpace.toDual ℝ Space).symm.continuous.comp (l.continuous_fderiv (by simp)))

end global

theorem v3 : V3 := by
  intro g kap h1 hd hi hk
  have dk := hk.differentiable (by simp)
  have l := lapse_c1 h1 hd hi
  have vp : ∀ x, 0 < vol (g x) := fun x => Real.sqrt_pos.2 (by have := hd x; linarith)
  have cv : Continuous fun x => vol (g x) := continuous_iff_continuousAt.2 fun x => ca_vol (continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => (h1 a b).continuous.continuousAt)
  let V : Space → Space := fun x => gradient kap x + kap x • lean (g x) (still g x)
  have cV : Continuous V := ((InnerProductSpace.toDual ℝ Space).symm.continuous.comp (hk.continuous_fderiv (by simp))).add (hk.continuous.smul (lean_cont h1 hd hi))
  have e : ∀ (Q : Space → Space) x, vol (g x) * (⟪Q x, gradient kap x⟫ + kap x * ⟪Q x, lean (g x) (still g x)⟫) = ⟪Q x, vol (g x) • V x⟫ := fun Q x => by
    simp only [V, real_inner_smul_right, inner_add_right]
  simp only [e]
  constructor
  · intro h
    have z := vec_zero (cv.smul cV).locallyIntegrable h
    have z' : (fun x => vol (g x) • V x) = fun _ => 0 := (cv.smul cV).ae_eq_iff_eq volume continuous_const |>.1 z
    have V0 : ∀ x, V x = 0 := fun x => (smul_eq_zero.1 (congrFun z' x)).resolve_left (vp x).ne'
    have G : ∀ x, fderiv ℝ (fun z => lapse (g z) * kap z) x = 0 := fun x => by
      have := grad_red (fun a b => (h1 a b).contDiffAt) (hd x).ne (hi x) (dk x)
      rw [show gradient kap x + kap x • lean (g x) (still g x) = V x from rfl, V0, smul_zero] at this
      exact (InnerProductSpace.toDual ℝ Space).symm.map_eq_zero_iff.1 this
    refine ⟨lapse (g 0) * kap 0, fun x => ?_⟩
    have := is_const_of_fderiv_eq_zero ((l.differentiable (by simp)).mul dk) G x 0
    simp only [Pi.mul_apply] at this
    rw [eq_div_iff (lapse_pos (hi x)).ne', ← this]; ring
  · rintro ⟨k, h⟩ Q _
    have V0 : ∀ x, V x = 0 := fun x => by
      have c : (fun z => lapse (g z) * kap z) = fun _ => k := by
        funext z; rw [h z]; have := (lapse_pos (hi z)).ne'; field_simp
      have := grad_red (fun a b => (h1 a b).contDiffAt) (hd x).ne (hi x) (dk x)
      have z : gradient (fun _ : Space => k) x = 0 := by unfold gradient; rw [fderiv_const_apply, map_zero]
      rw [c, z] at this
      exact (smul_eq_zero.1 this.symm).resolve_left (lapse_pos (hi x)).ne'
    simp [V0]

end LCC8
