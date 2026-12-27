import LCC17_Mat
/-! THE FIRST CHANGE OF THE ACTION at one event, written as slopes of arrows in time and in space, and what turns. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-- the arrow in time -/
noncomputable def V0 (X : Rip 2) (e : Event) : ℝ := (∑ i, ∑ l, (Hh e * twist (rip 0) e i l) * X.s e i l) + ∑ g, ∑ i, (Qg g e * gait (rip 0) g e i) * X.x g e i
/-- the arrow in space -/
noncomputable def Vg (X : Rip 2) (i : Fin 3) (e : Event) : ℝ := -2 * (∑ l, (Hh e * twist (rip 0) e i l) * X.b e l) + (kpi cc)⁻¹ * Ug X i e
/-- what turns about the third axis -/
noncomputable def T4 (X : Rip 2) (e : Event) : ℝ := -(∑ i, ∑ l, (8 / kpi cc * LCC14.sl gs.n (place e) i * (Js (jt (rip 0) e) i l * Jdd (jt X e) l) + 8 / kpi cc * LCC14.sl gs.f (place e) l * (Js (jt (rip 0) e) i l * Jda (jt X e) i)))
  + (∑ i, Jp (jt (rip 0) e) i * Jdu (jt X e) i) - ∑ g, ((gk g).M (place e) * (∑ i, Jx (jt (rip 0) e) g i * dbt gs (place e) (jt X e) i) + (gk g).m (place e) * (gk g).f * ∑ i, Jx (jt (rip 0) e) g i * Jdu (jt X e) i)
section
variable {e : Event} (h : place e ∉ Z0) {X : Rip 2} (fX : Fair Z0 univ X)
include h
lemma tw_sy (n : ℕ) (i l : Fin 3) : twist (rip n) e i l = twist (rip n) e l i := by
  rw [tw_e h, tw_e h]; unfold T2 Q1 Q2 Wv; ring
lemma tw_tr (n : ℕ) : ∑ i, twist (rip n) e i i = 0 := by
  simp only [tw_e h]; unfold T2 Wv; rw [Fin.sum_univ_three]; simp only [Q1, Q2, ax0, ax1, ax2, cx0, cx1, cx2]; ring
/-- the shear against the change's shear -/
lemma tw_tw : ∑ i, ∑ l, jtw (jt (rip 0) e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist (rip 0) e i l * D 0 (fun z => X.s z i l) e - 2 * ∑ i : Fin 3, ∑ l : Fin 3, twist (rip 0) e i l * D i.succ (fun z => X.b z l) e := by
  have o : ∑ i, ∑ l, twist (rip 0) e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = 0 := by
    have : ∀ i, ∑ l, twist (rip 0) e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = twist (rip 0) e i i * ∑ m, Jdb (jt X e) m m := fun i => by
      rw [Finset.sum_eq_single i (fun l _ h => by simp [LCC10.one, h.symm]) (by simp)]; simp [LCC10.one]
    rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.sum_mul, tw_tr h, zero_mul]
  have sw : ∑ i, ∑ l, twist (rip 0) e i l * Jdb (jt X e) l i = ∑ i, ∑ l, twist (rip 0) e i l * Jdb (jt X e) i l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [tw_sy h]
  have s : ∑ i, ∑ l, jtw (jt (rip 0) e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist (rip 0) e i l * D 0 (fun z => X.s z i l) e - ∑ i, ∑ l, twist (rip 0) e i l * Jdb (jt X e) i l - ∑ i, ∑ l, twist (rip 0) e i l * Jdb (jt X e) l i + 2 / 3 * ∑ i, ∑ l, twist (rip 0) e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) := by
    simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by
      change twist (rip 0) e i l * (D 0 (fun z => X.s z i l) e - Jdb (jt X e) i l - Jdb (jt X e) l i + 2 / 3 * LCC10.one i l (∑ m, Jdb (jt X e) m m)) = _; ring
  rw [s, o, sw]; change _ - ∑ i : Fin 3, ∑ l : Fin 3, twist (rip 0) e i l * D i.succ (fun z => X.b z l) e - ∑ i : Fin 3, ∑ l : Fin 3, twist (rip 0) e i l * D i.succ (fun z => X.b z l) e + _ = _; ring
lemma tw_cd (n : ℕ) (i l : Fin 3) : ContDiffAt ℝ ∞ (fun z => twist (rip n) z i l) e := by
  have k : (fun z => twist (rip n) z i l) =ᶠ[𝓝 e] T2 (fun u => Vv u 0 - Vv u 2) (fun u => Vv u 1 - (2 : ℝ) • Vv u 3) (n + 1) i l := by filter_upwards [off_near h] with z hz; exact tw_e hz n i l
  exact ((Wv_cd (n + 1) ((tame_v 0).sub (tame_v 2)) (p_Q1 i l) h).add (Wv_cd (n + 1) ((tame_v 1).sub ((tame_v 3).csmul 2)) (p_Q2 i l) h)).congr_of_eventuallyEq k
include fX
lemma V0_t : HasD 0 (V0 X) ((∑ i, ∑ l, ((Hh e * twist (rip 0) e i l) * D 0 (fun z => X.s z i l) e + (Hh e * twist (rip 1) e i l) * X.s e i l)) + ∑ g, ∑ i, ((Qg g e * gait (rip 0) g e i) * D 0 (fun z => X.x g z i) e + (Qg g e * gait (rip 1) g e i) * X.x g e i)) e := by
  have sx := sm_all (e := e) home0 isOpen_univ fX trivial h
  have xi' : ∀ g i, ContDiffAt ℝ ∞ (fun z => X.x g z i) e := fun g i => (at3 i).contDiff.contDiffAt.comp e (sx.2.2.2.2.2.2.2 g)
  have r1 := HasD.sum Finset.univ fun i : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (hmul (HasD.of (c := 0) (Hh_cd h)) (tw_t h 0 i l)) (HasD.of (c := 0) (sx.2.2.1 i l))
  have r2 := HasD.sum Finset.univ fun g : Fin 2 => HasD.sum Finset.univ fun i : Fin 3 => hmul (hmul (HasD.of (c := 0) (Qg_cd h g)) (gt_t h 0 g i)) (HasD.of (c := 0) (xi' g i))
  have r := r1.add r2
  refine ⟨r.d, r.v.trans ?_⟩
  congr 1
  · exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [Hh_0 h]; ring
  · exact Finset.sum_congr rfl fun g _ => Finset.sum_congr rfl fun i _ => by rw [Qg_0 h]; ring
lemma Vg_x (i : Fin 3) : HasD i.succ (Vg X i) (-2 * (∑ l, ((Hh e * twist (rip 0) e i l) * D i.succ (fun z => X.b z l) e + D i.succ (fun z => Hh z * twist (rip 0) z i l) e * X.b e l)) + (kpi cc)⁻¹ * D i.succ (Ug X i) e) e := by
  have sx := sm_all (e := e) home0 isOpen_univ fX trivial h
  have a := HasD.sum Finset.univ fun l : Fin 3 => hmul (HasD.of (c := i.succ) ((Hh_cd h).mul (tw_cd h 0 i l))) (HasD.of (c := i.succ) (sx.2.2.2.1 l))
  have b : HasD i.succ (Ug X i) (D i.succ (Ug X i) e) e := ⟨(Ug_h h sx.2.2.1 i).d, rfl⟩
  exact (a.cmul (-2)).add (b.cmul (kpi cc)⁻¹)
/-- THE FIRST CHANGE OF THE ACTION, all of it slopes but what turns -/
theorem first_change (ac : ∀ l, ∑ i : Fin 3, D i.succ (fun z => X.s z i l) e = 0) : two cc gk gs (rip 0) X e = D 0 (V0 X) e + ∑ i : Fin 3, D i.succ (Vg X i) e + T4 X e := by
  have sx := sm_all (e := e) home0 isOpen_univ fX trivial h
  have P := wave_pol (c := cc) (K := gk) (S := gs) (x := place e) (jt (rip 0) e) (jt X e) rfl rfl (fun _ => D00 _) (fun _ => D00 _) (fun _ => D00 _) (fun m => rip_across 0 e m) ac (sa_0 h) (pz_0 h)
  have pa : ∑ l, (cc.slope (load gs (place e)) / load gs (place e) * py gs (place e) (jt (rip 0) e) l + cc.slope (load gs (place e)) * ∑ i, dir (gs.P (place e)) i * Js (jt (rip 0) e) i l) * py gs (place e) (jt X e) l = 0 :=
    Finset.sum_eq_zero fun l _ => by rw [push_a h l, zero_mul]
  have pb : cc.slope (load gs (place e)) * ∑ i, ∑ l, dir (gs.P (place e)) i * (Js (jt X e) i l * py gs (place e) (jt (rip 0) e) l) = -(sl (far2 e) * ll (far2 e) / far2 e * ts e * za1 (X.s e) e) := push_b h (X.s e)
  have K := shape_key h sx.2.2.1 (fun i l => fX.sym e trivial i l) ac
  -- matter
  have m1 : ∑ g, ((gk g).M (place e) * (twi (fun x => gs.n x / gs.f x) (place e) (Jx (jt (rip 0) e) g) (Jx (jt X e) g) + ∑ i, Jx (jt (rip 0) e) g i * dbt gs (place e) (jt X e) i) + (gk g).m (place e) * (gk g).f * (twi gs.Y (place e) (Jx (jt (rip 0) e) g) (Jx (jt X e) g) + ∑ i, Jx (jt (rip 0) e) g i * Jdu (jt X e) i))
      = -(∑ g, ∑ i, (Qg g e * gait (rip 1) g e i) * X.x g e i) + ∑ g, ((gk g).M (place e) * (∑ i, Jx (jt (rip 0) e) g i * dbt gs (place e) (jt X e) i) + (gk g).m (place e) * (gk g).f * ∑ i, Jx (jt (rip 0) e) g i * Jdu (jt X e) i) := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun g _ => ?_
    have := mat_key h g (X.x g e)
    change (gk g).M (place e) * (twi _ (place e) ((rip 0).x g e) (X.x g e) + _) + _ * (twi _ (place e) ((rip 0).x g e) (X.x g e) + _) = _
    linear_combination this
  -- the motion of matter
  have m2 : ∑ g, (gk g).M (place e) * (gs.f (place e) ^ 5 / gs.n (place e)) * ∑ i, jga (jt (rip 0) e) g i * jga (jt X e) g i = ∑ g, ∑ i, (Qg g e * gait (rip 0) g e i) * D 0 (fun z => X.x g z i) e + ∑ l, (∑ g, Qg g e * gait (rip 0) g e l) * X.b e l := by
    have : ∑ l, (∑ g, Qg g e * gait (rip 0) g e l) * X.b e l = ∑ g, ∑ l, Qg g e * gait (rip 0) g e l * X.b e l := by simp only [Finset.sum_mul]; rw [Finset.sum_comm]
    rw [this, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun g _ => ?_
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by change Qg g e * (gait (rip 0) g e i * (D 0 (fun z => X.x g z i) e + X.b e i)) = _; ring
  -- the drift
  have d1 : 2 * ∑ i : Fin 3, ∑ l, D i.succ (fun z => Hh z * twist (rip 0) z i l) e * X.b e l = -∑ l, (∑ g, Qg g e * gait (rip 0) g e l) * X.b e l := by
    rw [Finset.sum_comm, Finset.mul_sum, ← Finset.sum_neg_distrib]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_mul]; linear_combination X.b e l * drift_key h l
  have v0 : D 0 (V0 X) e = Hh e * (∑ i, ∑ l, twist (rip 0) e i l * D 0 (fun z => X.s z i l) e) + Hh e * (∑ i, ∑ l, twist (rip 1) e i l * X.s e i l)
      + ((∑ g, ∑ i, (Qg g e * gait (rip 0) g e i) * D 0 (fun z => X.x g z i) e) + ∑ g, ∑ i, (Qg g e * gait (rip 1) g e i) * X.x g e i) := by
    rw [(V0_t h fX).v]; simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; congr 1
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  have vg : ∑ i : Fin 3, D i.succ (Vg X i) e = -2 * (Hh e * (∑ i : Fin 3, ∑ l : Fin 3, twist (rip 0) e i l * D i.succ (fun z => X.b z l) e) + ∑ i : Fin 3, ∑ l, D i.succ (fun z => Hh z * twist (rip 0) z i l) e * X.b e l) + (kpi cc)⁻¹ * ∑ i : Fin 3, D i.succ (Ug X i) e := by
    rw [Finset.sum_congr rfl fun i _ => (Vg_x h fX i).v]; simp only [Finset.mul_sum, ← Finset.sum_add_distrib, mul_add]
    exact Finset.sum_congr rfl fun i _ => by congr 1; exact Finset.sum_congr rfl fun l _ => by ring
  have s3 : cc.slope (load gs (place e)) * load gs (place e) = sl (far2 e) * ll (far2 e) := by rw [load_gs]; rfl
  have s4 : cc.W (load gs (place e)) = cc.W (ll (far2 e)) := by rw [load_gs]; rfl
  have H := Hh_e e
  have s5 : gs.f (place e) ^ 7 / (2 * gs.n (place e)) / kpi cc = Hh e := rfl
  have K' : (kpi cc)⁻¹ * ∑ i : Fin 3, D i.succ (Ug X i) e = (kpi cc)⁻¹ * shp gs (place e) (Js (jt (rip 0) e)) (Js (jt X e)) (Jds (jt (rip 0) e)) (Jds (jt X e))
      - gs.f (place e) ^ 5 * gs.n (place e) * ((sl (far2 e) * ll (far2 e) / 2 - cc.W (ll (far2 e)) / 2) * (∑ i, ∑ l, Js (jt (rip 0) e) i l * Js (jt X e) i l) - sl (far2 e) * ll (far2 e) / far2 e * ts e * za1 (X.s e) e)
      - Hh e * ∑ i, ∑ l, twist (rip 1) e i l * X.s e i l := by
    rw [K, cc_kpi, H, show ∑ i, ∑ l, Js (jt (rip 0) e) i l * Js (jt X e) i l = ∑ i, ∑ l, (rip 0).s e i l * X.s e i l from rfl]
    change 4⁻¹ * (shp gs (place e) (Js (jt (rip 0) e)) (Js (jt X e)) (Jds (jt (rip 0) e)) (Jds (jt X e)) - 4 * (gs.f (place e) ^ 5 * gs.n (place e) * _) - _) = _
    ring
  unfold two; rw [sw_0 h, P, tw_tw h, pa, pb, m1, m2, v0, vg, K', s3, s4, s5]
  unfold T4; linear_combination d1
end
end LCC17
