import LCC17_Shape
/-! The shape's equation holds: what multiplies the shape of the change is nothing. And what the push asks of its flux. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-- the shape along the way out, a number -/
noncomputable def ts (e : Event) : ℝ := lo 0 e (Vv (far2 e) 0) + far2 e * lo 0 e (Vv (far2 e) 1)
/-- the slopes of what the shape hands on, term by term -/
lemma split (E : ℝ) (Em : Fin 3 → ℝ) (s S : Fin 3 → Fin 3 → ℝ) (δ dS : Fin 3 → Fin 3 → Fin 3 → ℝ) (dd : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ) (DE : Fin 3 → Fin 3 → ℝ) (N : Fin 3 → ℝ) (DN : Fin 3 → Fin 3 → ℝ) :
    ∑ i, ((∑ m, ∑ l, (E * (-(1 / 2) * δ i m l + δ m i l) * dS i m l + (E * (-(1 / 2) * dd i i m l + dd i m i l) + Em i * (-(1 / 2) * δ i m l + δ m i l)) * S m l))
      + (∑ m, ∑ l, (Em m * (s i l * dS i m l + δ i i l * S m l) + DE i m * (s i l * S m l))) - (∑ m, ∑ l, (Em i * (s m l * dS i m l + δ i m l * S m l) + DE i i * (s m l * S m l)))
      + ∑ l, 2 * (N l * dS i i l + DN i l * S i l))
    = E * (∑ i, ∑ m, ∑ l, (-(1 / 2) * δ i m l + δ m i l) * dS i m l) - E / 2 * (∑ i, ∑ m, ∑ l, dd i i m l * S m l) + E * (∑ i, ∑ m, ∑ l, dd i m i l * S m l) - 1 / 2 * (∑ i, ∑ m, ∑ l, Em i * (δ i m l * S m l))
      + (∑ i, ∑ m, ∑ l, Em i * (δ m i l * S m l)) + (∑ i, ∑ m, ∑ l, Em m * (s i l * dS i m l)) + (∑ i, ∑ m, ∑ l, Em m * (δ i i l * S m l)) + (∑ i, ∑ m, ∑ l, DE i m * (s i l * S m l))
      - (∑ i, ∑ m, ∑ l, Em i * (s m l * dS i m l)) - (∑ i, ∑ m, ∑ l, Em i * (δ i m l * S m l)) - (∑ i, ∑ m, ∑ l, DE i i * (s m l * S m l)) + (∑ i, ∑ l, 2 * (N l * dS i i l)) + ∑ i, ∑ l, 2 * (DN i l * S i l) := by
  simp only [Fin.sum_univ_three]; ring
section
variable {e : Event} (h : place e ∉ Z0)
include h
/-! ### the push -/
lemma r0 : 0 < √(far2 e) ∧ √(far2 e) ^ 2 = far2 e := ⟨Real.sqrt_pos.2 (off_U.1 h).1, Real.sq_sqrt (le_of_lt (off_U.1 h).1)⟩
lemma g_dir (i : Fin 3) : dir (gs.P (place e)) i = -(place e i / √(far2 e)) := by
  have p := pp_pos (far2 e); have r := (r0 h).1
  have n : ‖gs.P (place e)‖ = pp (far2 e) * √(far2 e) := by
    change ‖-pp (‖place e‖ ^ 2) • place e‖ = _
    rw [norm_smul, norm_neg, Real.norm_of_nonneg (pp_pos _).le, sq_far]; rfl
  unfold LCC9.dir; rw [n]; change (pp (far2 e) * √(far2 e))⁻¹ * (-pp (far2 e) * place e i) = _
  field_simp
lemma p_v (l : Fin 3) : Jp (jt (rip 0) e) l = pp (far2 e) * ts e * zA l e := by
  change offZ (Wv Pw (zA l) 0) e = _
  rw [offZ_o h, Wv_lo]; unfold Pw ts; rw [lo_smul, lo_add, lo_smul]
omit h in
lemma x_zA (e : Event) : ∑ l, place e l * zA l e = 0 := by
  have o := ax_out e; rw [Fin.sum_univ_three] at o ⊢; unfold zA; linear_combination place e 2 * o
lemma dir_p : ∑ l, dir (gs.P (place e)) l * Jp (jt (rip 0) e) l = 0 := by
  have := x_zA e
  have k : ∀ l, dir (gs.P (place e)) l * Jp (jt (rip 0) e) l = -(pp (far2 e) * ts e / √(far2 e)) * (place e l * zA l e) := fun l => by rw [g_dir h, p_v h]; ring
  rw [Finset.sum_congr rfl fun l _ => k l, ← Finset.mul_sum, this, mul_zero]
lemma py_v (l : Fin 3) : py gs (place e) (jt (rip 0) e) l = pp (far2 e) * ts e * zA l e / ff (far2 e) ^ 4 := by
  unfold py; rw [dir_p h, p_v h, g_f]; ring
lemma dir_s (l : Fin 3) : ∑ i, dir (gs.P (place e)) i * Js (jt (rip 0) e) i l = -(ts e * zA l e / √(far2 e)) := by
  have a := s_out 0 e l
  have sy : ∀ i, (rip 0).s e i l = (rip 0).s e l i := fun i => (rip_fair 0).sym e trivial i l
  have k : ∀ i, dir (gs.P (place e)) i * Js (jt (rip 0) e) i l = -(√(far2 e))⁻¹ * ((rip 0).s e l i * place e i) := fun i => by
    rw [g_dir h]; change _ * (rip 0).s e i l = _; rw [sy]; ring
  rw [Finset.sum_congr rfl fun i _ => k i, ← Finset.mul_sum, a]
  have : sw (Tn 0 (e 0) * (Vv (far2 e) 0 + far2 e • Vv (far2 e) 1)) = ts e := by change lo 0 e _ = _; rw [lo_add, lo_smul]; rfl
  rw [this]; ring
/-- THE PUSH'S EQUATION -/
theorem push_a (l : Fin 3) : cc.slope (load gs (place e)) / load gs (place e) * py gs (place e) (jt (rip 0) e) l + cc.slope (load gs (place e)) * ∑ i, dir (gs.P (place e)) i * Js (jt (rip 0) e) i l = 0 := by
  have p := pp_pos (far2 e); have f := ff_pos (far2 e); have r := (r0 h).1
  rw [dir_s h, py_v h, load_gs, show ll (‖place e‖ ^ 2) = pp (far2 e) * √(far2 e) / ff (far2 e) ^ 4 from rfl]
  field_simp; ring
theorem push_b (S : Fin 3 → Fin 3 → ℝ) : cc.slope (load gs (place e)) * ∑ i, ∑ l, dir (gs.P (place e)) i * (S i l * py gs (place e) (jt (rip 0) e) l) = -(sl (far2 e) * ll (far2 e) / far2 e * ts e * za1 S e) := by
  have p := pp_pos (far2 e); have f := ff_pos (far2 e); obtain ⟨r, r2⟩ := r0 h
  have k : ∀ i l, dir (gs.P (place e)) i * (S i l * py gs (place e) (jt (rip 0) e) l) = -(pp (far2 e) * ts e / (ff (far2 e) ^ 4 * √(far2 e))) * (place e i * zA l e * S i l) := fun i l => by
    rw [g_dir h, py_v h]; field_simp
  simp only [k, ← Finset.mul_sum]; change _ * (_ * za1 S e) = _
  rw [load_gs, show cc.slope (ll (‖place e‖ ^ 2)) = sl (far2 e) from rfl, show ll (far2 e) = pp (far2 e) * √(far2 e) / ff (far2 e) ^ 4 from rfl]
  generalize √(far2 e) = r at *; rw [← r2]; field_simp
lemma sa_0 : sa gs (place e) (jt (rip 0) e) = 0 := by
  have a := dir_s h; have o := x_zA e
  unfold sa; rw [Finset.sum_comm]
  have k : ∀ l, ∑ i, Js (jt (rip 0) e) i l * (dir (gs.P (place e)) i * dir (gs.P (place e)) l) = ts e / far2 e * (place e l * zA l e) := fun l => by
    have : ∑ i, Js (jt (rip 0) e) i l * (dir (gs.P (place e)) i * dir (gs.P (place e)) l) = dir (gs.P (place e)) l * ∑ i, dir (gs.P (place e)) i * Js (jt (rip 0) e) i l := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, a, g_dir h]; obtain ⟨r, r2⟩ := r0 h; generalize √(far2 e) = r at *; rw [← r2]; field_simp
  rw [Finset.sum_congr rfl fun l _ => k l, ← Finset.mul_sum, o, mul_zero]
lemma pz_0 : pz gs (place e) (jt (rip 0) e) = 0 := by
  unfold pz; rw [dir_p h, sa_0 h, show Jd (jt (rip 0) e) = 0 from rfl]; ring
/-! ### the shape -/
variable {X : Rip 2} (hX : ∀ i l, ContDiffAt ℝ ∞ (fun z => X.s z i l) e) (sy : ∀ i l, X.s e i l = X.s e l i) (ac : ∀ l, ∑ i : Fin 3, D i.succ (fun z => X.s z i l) e = 0)
omit h in
lemma sv (m l : Fin 3) : (rip 0).s e m l = lo 0 e (Vv (far2 e) 0) * Q1 m l e + lo 0 e (Vv (far2 e) 1) * Q2 m l e := rfl
include hX sy ac
/-- THE SHAPE'S EQUATION, against any change that keeps the names -/
theorem shape_key : ∑ i : Fin 3, D i.succ (Ug X i) e = shp gs (place e) ((rip 0).s e) (X.s e) (fun m i l => D m.succ (fun z => (rip 0).s z i l) e) (fun m i l => D m.succ (fun z => X.s z i l) e)
    - 4 * (ff (far2 e) ^ 5 * nn (far2 e) * ((sl (far2 e) * ll (far2 e) / 2 - cc.W (ll (far2 e)) / 2) * (∑ i, ∑ l, (rip 0).s e i l * X.s e i l) - sl (far2 e) * ll (far2 e) / far2 e * ts e * za1 (X.s e) e))
    - qu (far2 e) / 2 * ∑ i, ∑ l, twist (rip 1) e i l * X.s e i l := by
  have q := off_U.1 h
  -- what adds up to nothing
  have z1 : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l, D i.succ (D m.succ fun z => (rip 0).s z i l) e * X.s e m l = 0 := by
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun m _ => ?_
    rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun l _ => by rw [← Finset.sum_mul, dd0 h m l, zero_mul]
  have z2 : ∑ i : Fin 3, ∑ m, ∑ l, Em m e * (D i.succ (fun z => (rip 0).s z i l) e * X.s e m l) = 0 := by
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun m _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_
    rw [← Finset.mul_sum, ← Finset.sum_mul, rip_across, zero_mul, mul_zero]
  have z3 : ∑ i : Fin 3, ∑ l, 2 * (Wv Nv (zA l) 0 e * D i.succ (fun z => X.s z i l) e) = 0 := by
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_
    rw [← Finset.mul_sum, ← Finset.mul_sum, ac, mul_zero, mul_zero]
  -- the parts, one by one
  have w1 : ∑ i : Fin 3, ∑ m, ∑ l, D i.succ (D i.succ fun z => (rip 0).s z m l) e * X.s e m l
      = lo 0 e ((10 : ℝ) • At (far2 e) + (4 * far2 e) • A2 (far2 e) + (2 : ℝ) • Vv (far2 e) 1) * qa1 (X.s e) e + 2 * lo 0 e ((18 : ℝ) • K1 (far2 e) + (4 * far2 e) • B2 (far2 e)) * za1 (X.s e) e := by
    rw [Finset.sum_comm, ← c_ss (X.s e) sy e]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_mul]; congr 1
    exact T2_lap h (fun u q => v0_d q) (fun u q => v1_d q) (At_d q) (K1_d q) 0 m l
  have w2 : ∑ i : Fin 3, ∑ m, ∑ l, Em i e * (D i.succ (fun z => (rip 0).s z m l) e * X.s e m l)
      = 2 * e1 (far2 e) * (lo 0 e (Vv (far2 e) 0 + (2 * far2 e) • At (far2 e)) * qa1 (X.s e) e + 2 * lo 0 e ((3 : ℝ) • Vv (far2 e) 1 + (2 * far2 e) • K1 (far2 e)) * za1 (X.s e) e) := by
    rw [← c_ss (X.s e) sy e, Finset.sum_comm, Finset.mul_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [Finset.sum_comm, Finset.mul_sum]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Tx_out, ← mul_assoc, Finset.mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [(s_d h 0 m l i).v]; unfold Em; ring
  have w3 : ∑ m, ∑ l, (rip 0).s e m l * X.s e m l = lo 0 e (Vv (far2 e) 0) * qa1 (X.s e) e + 2 * lo 0 e (Vv (far2 e) 1) * za1 (X.s e) e := by
    rw [← c_ss (X.s e) sy e]; rfl
  have w4 : ∑ i : Fin 3, ∑ m, ∑ l, D i.succ (Em m) e * ((rip 0).s e i l * X.s e m l) = 2 * e1 (far2 e) * (∑ m, ∑ l, (rip 0).s e m l * X.s e m l) + 4 * e2' (far2 e) * (ts e * za1 (X.s e) e) := by
    have k := c_xs (X.s e) sy e (lo 0 e (Vv (far2 e) 0)) (lo 0 e (Vv (far2 e) 1))
    change _ = ts e * _ at k; rw [← k]
    have : ∀ i m l, D (Fin.succ i) (Em m) e * ((rip 0).s e i l * X.s e m l) = 2 * e1 (far2 e) * ((if m = i then 1 else 0) * ((rip 0).s e i l * X.s e m l)) + 4 * e2' (far2 e) * (place e i * place e m * ((lo 0 e (Vv (far2 e) 0) * Q1 i l e + lo 0 e (Vv (far2 e) 1) * Q2 i l e) * X.s e m l)) := fun i m l => by
      rw [(Em_x h i m).v, sv]; ring
    simp only [this, Finset.sum_add_distrib, ← Finset.mul_sum]; congr 2
    refine Finset.sum_congr rfl fun i _ => ?_
    simp
  have w5 : ∑ i : Fin 3, ∑ m, ∑ l, D i.succ (Em i) e * ((rip 0).s e m l * X.s e m l) = (6 * e1 (far2 e) + 4 * far2 e * e2' (far2 e)) * (∑ m, ∑ l, (rip 0).s e m l * X.s e m l) := by
    simp only [← Finset.mul_sum]; rw [← Finset.sum_mul]; congr 1
    simp only [(Em_x h _ _).v]; rw [Fin.sum_univ_three]
    have := far_e e; generalize far2 e = u at *; rw [this]; simp; ring
  have w6 : ∑ i : Fin 3, ∑ l, 2 * (D i.succ (Wv Nv (zA l) 0) e * X.s e i l) = lo 0 e (Nv (far2 e)) * qa1 (X.s e) e + 4 * lo 0 e (Nd (far2 e)) * za1 (X.s e) e := by
    have a := c_dz (X.s e) sy e
    have : ∀ i l, 2 * (D (Fin.succ i) (Wv Nv (zA l) 0) e * X.s e i l) = 2 * lo 0 e (Nv (far2 e)) * (dzA l i e * X.s e i l) + 4 * lo 0 e (Nd (far2 e)) * (place e i * zA l e * X.s e i l) := fun i l => by rw [(Nf_x h i l).v]; ring
    simp only [this, Finset.sum_add_distrib, ← Finset.mul_sum]; rw [a]; unfold za1; ring
  have w7 : ∑ i, ∑ l, 8 * (LCC14.sl gs.n (place e) i * LCC14.sl gs.f (place e) l) * ∑ m, ((rip 0).s e i m * X.s e m l + X.s e i m * (rip 0).s e m l) = -(16 * psi (far2 e) ^ 2 * ts e * za1 (X.s e) e) := by
    have k := c_xx (X.s e) sy e (lo 0 e (Vv (far2 e) 0)) (lo 0 e (Vv (far2 e) 1))
    have : ∀ i l, 8 * (LCC14.sl gs.n (place e) i * LCC14.sl gs.f (place e) l) * ∑ m, ((rip 0).s e i m * X.s e m l + X.s e i m * (rip 0).s e m l)
        = -(8 * psi (far2 e) ^ 2) * (place e i * place e l * ∑ m, ((lo 0 e (Vv (far2 e) 0) * Q1 i m e + lo 0 e (Vv (far2 e) 1) * Q2 i m e) * X.s e m l + X.s e i m * (lo 0 e (Vv (far2 e) 0) * Q1 m l e + lo 0 e (Vv (far2 e) 1) * Q2 m l e))) := fun i l => by
      rw [g_ns, g_fs]; simp only [sv]; ring
    simp only [this, ← Finset.mul_sum] at k ⊢; rw [k]; unfold ts; ring
  have w8 : ∑ i, LCC14.sl gs.n (place e) i * LCC14.sl gs.f (place e) i = -(psi (far2 e) ^ 2 * far2 e) := by
    simp only [g_ns, g_fs]; rw [Fin.sum_univ_three]; have := far_e e; generalize far2 e = u at *; rw [this]; ring
  have w9 : ∑ i, ∑ l, twist (rip 1) e i l * X.s e i l = -(lo 0 e (Wa * Wa * (Vv (far2 e) 0 - Vv (far2 e) 2)) * qa1 (X.s e) e + 2 * lo 0 e (Wa * Wa * (Vv (far2 e) 1 - (2 : ℝ) • Vv (far2 e) 3)) * za1 (X.s e) e) := by
    rw [lo_W, lo_W]
    have := c_ss (X.s e) sy e (lo 2 e (Vv (far2 e) 0 - Vv (far2 e) 2)) (lo 2 e (Vv (far2 e) 1 - (2 : ℝ) • Vv (far2 e) 3))
    simp only [tw_e h 1]; change ∑ i, ∑ l, (lo 2 e _ * Q1 i l e + lo 2 e _ * Q2 i l e) * _ = _; rw [this]; ring
  -- all of it
  have R := ren (eu (far2 e)) (fun m => Em m e) ((rip 0).s e) (X.s e) (fun m i l => D m.succ (fun z => (rip 0).s z i l) e) (fun m i l => D m.succ (fun z => X.s z i l) e)
  have E1 := congrArg (lo 0 e) (shape1 q); have E2 := congrArg (lo 0 e) (shape2 q)
  simp only [lo_add, lo_smul, lo_sub] at E1 E2 w1 w2 w6 w9
  have L := (Finset.sum_congr rfl fun i _ => (Ug_h h hX i).v).trans (split (eu (far2 e)) (fun m => Em m e) ((rip 0).s e) (X.s e) (fun m i l => D m.succ (fun z => (rip 0).s z i l) e) (fun m i l => D m.succ (fun z => X.s z i l) e)
    (fun a m i l => D a.succ (D m.succ fun z => (rip 0).s z i l) e) (fun i m => D i.succ (Em m) e) (fun l => Wv Nv (zA l) 0 e) fun i l => D i.succ (Wv Nv (zA l) 0) e)
  rw [L]; unfold shp; simp only [Em_e]; rw [w7, w8, w9]
  rw [show gs.n (place e) * gs.f (place e) = eu (far2 e) from rfl, w1, z1, w2, z2, w4, w5, z3, w6, w3]
  rw [w2] at R
  unfold Kc ts at *; linear_combination R - qa1 (X.s e) e * E1 - 2 * za1 (X.s e) e * E2
end
end LCC17
