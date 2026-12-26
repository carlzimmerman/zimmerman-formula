import LCC14_Weigh
/-! The laws and the store, summed over a slice. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {h : Space → ℝ} {ep lam t : ℝ} {x : Space} {e : Event}

/-- summed over the slice t: what is read of the ripple -/
noncomputable def su (G : Rip k) (t : ℝ) (q : Space → Jt k → ℝ) : ℝ := ∫ x : Space, q x (jt G (pt t x))

section
variable (E : Env c K S Z) (oJ : IsOpen J) (A : Mo c K S Z J G G')
include E oJ
lemma sint {q : Space → Jt k → ℝ} (d : De Z J 4 fun e => q (place e) (jt G e)) (ht : t ∈ J) : Integrable fun x : Space => q x (jt G (pt t x)) := by
  have := d.int E.home.closed oJ E.home.thin le_rfl ht; simpa only [place_pt] using this
include A
lemma dF_De : De Z J 4 fun e => dF S (place e) (jt G e) := by
  have f := A.fd.j
  refine De.add ((De.sum (m := 5) Finset.univ fun i => (((E.dsn i).mul E.df).add ((E.dn.mul (E.dsf i)).congr fun _ _ _ => rfl)).mul (De.sum (m := 3) Finset.univ fun m => De.sum (m := 3) Finset.univ fun l => (f.s m l).mul (f.ds m i l))).mono (m' := 4) (by norm_num)) ?_
  exact ((E.dn.mul E.df).mul (De.sum (m := 4) Finset.univ fun m => De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.ds m i l).mul (f.ds i m l))).mono (m' := 4) (by norm_num)
/-- one arrow, whose slopes sum to what was added to the store -/
noncomputable def _root_.LCC14.arr (S : Rest) (G : Rip k) (i : Fin 3) (e : Event) : ℝ := S.n (place e) * S.f (place e) * ∑ m : Fin 3, ∑ l : Fin 3, G.s e m l * D m.succ (fun z => G.s z i l) e
lemma arr_d (he : e 0 ∈ J) (hz : place e ∉ Z) : ∑ i : Fin 3, D i.succ (arr S G i) e = dF S (place e) (jt G e) := by
  have s := fun i l => (A.fair.s.ij oJ i l).1 e he hz
  have hn : ∀ i : Fin 3, HasD i.succ (fun z => S.n (place z)) (sl S.n (place e) i) e := fun i => ⟨(E.home.n.1 e trivial hz).differentiableAt (by simp), D_place (E.home.n.at_rest _).1.diff i⟩
  have hf : ∀ i : Fin 3, HasD i.succ (fun z => S.f (place z)) (sl S.f (place e) i) e := fun i => ⟨(E.home.f.1 e trivial hz).differentiableAt (by simp), D_place (E.home.f.at_rest _).1.diff i⟩
  have ds : ∀ (c d : Fin 4) i l, HasD c (D d fun z => G.s z i l) (D c (D d fun z => G.s z i l) e) e := fun c d i l => HasD.of (LCC10.D_cd' (s i l) d (by simp))
  have one : ∀ i : Fin 3, D i.succ (arr S G i) e = (sl S.n (place e) i * S.f (place e) + S.n (place e) * sl S.f (place e) i) * (∑ m : Fin 3, ∑ l : Fin 3, G.s e m l * D m.succ (fun z => G.s z i l) e)
      + S.n (place e) * S.f (place e) * ∑ m : Fin 3, ∑ l : Fin 3, (G.s e m l * D i.succ (D m.succ fun z => G.s z i l) e + D i.succ (fun z => G.s z m l) e * D m.succ (fun z => G.s z i l) e) := fun i => by
    have r := hmul (hmul (hn i) (hf i)) (HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (HasD.of (c := i.succ) (s m l)) (ds i.succ m.succ i l))
    unfold arr; rw [r.v]; refine Eq.trans (add_comm _ _) (congrArg₂ (· + ·) ?_ rfl); exact congrArg (· * _) (add_comm _ _)
  -- the shape has no slopes that add up
  have zero : ∀ m l : Fin 3, ∑ i : Fin 3, D i.succ (D m.succ fun z => G.s z i l) e = 0 := fun m l => by
    have o := A.near E oJ he hz
    have a : D m.succ (fun z => ∑ i : Fin 3, D i.succ (fun z => G.s z i l) z) e = 0 := by
      rw [D_near (F := fun _ => 0) (o.mono fun z hz => A.across z hz.1 hz.2 l)]; exact (HasD.const 0).v
    rw [(HasD.sum Finset.univ fun i : Fin 3 => ds m.succ i.succ i l).v] at a
    rw [← a]; exact Finset.sum_congr rfl fun i _ => D_comm (s i l) i.succ m.succ
  have two : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, G.s e m l * D i.succ (D m.succ fun z => G.s z i l) e = 0 := by
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun m _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_
    rw [← Finset.mul_sum, zero, mul_zero]
  simp only [one, Finset.sum_add_distrib, ← Finset.mul_sum]; rw [two, zero_add]
  rfl
theorem dF_zero (ht : t ∈ J) : su G t (fun x j => dF S x j) = 0 := by
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have f := A.fd.j
  have a3 : ∀ i, De Z J 3 (arr S G i) := fun i => ((E.dn.mul E.df).mul (De.sum (m := 3) Finset.univ fun m => De.sum (m := 3) Finset.univ fun l => (f.s m l).mul (f.ds m i l))).mono (m' := 3) (by norm_num)
  have ak : ∀ i, Kink Z J (arr S G i) := fun i => by
    refine .of oJ (fun e he hz => ?_) fun e he => ?_
    · have s := fun i l => (A.fair.s.ij oJ i l).1 e he hz
      exact ((E.home.n.1 e trivial hz).mul (E.home.f.1 e trivial hz)).mul (ContDiffAt.sum fun m _ => ContDiffAt.sum fun l _ => (s m l).mul (LCC10.D_cd' (s i l) _ (by simp)))
    · exact ((E.home.n.lat isOpen_univ trivial).mul (E.home.f.lat isOpen_univ trivial)).mul (Lat.sum _ fun m => Lat.sum _ fun l => ((A.fair.s.ij oJ m l).lat oJ he).mul (((A.fair.s.ij oJ i l).D oJ m.succ).lat oJ he))
  have z := spread0 E.home.closed oJ E.home.thin ak a3 ((dF_De E oJ A).congr fun e he hz => arr_d E oJ A he hz) ht
  rw [← z]; exact integral_congr_ae (nz.mono fun x hx => by have := arr_d E oJ A (e := pt t x) ht (by rwa [place_pt]); rw [place_pt] at this; exact this.symm)

/-! the laws of one field alone -/
variable (oc : J.OrdConnected)
include oc
lemma law_a {a : Event → ℝ} (ka : Kink Z J a) (h1 : De Z J 1 a) (h2 : ∀ i : Fin 3, De Z J 2 (D i.succ a)) (ht : t ∈ J) :
    Integrable (fun x : Space => La c K S x (jt G (pt t x)) (a (pt t x)) fun i => D i.succ a (pt t x)) ∧ ∫ x : Space, La c K S x (jt G (pt t x)) (a (pt t x)) (fun i => D i.succ a (pt t x)) = 0 := by
  have l := law_slice E oJ oc A (fPa oJ ka) (dPa h1 h2) (fun _ => rfl) (fun _ _ => rfl) ht
  have i := (E.pol_De A.fd.j (dPa (k := k) h1 h2).j).int E.home.closed oJ E.home.thin le_rfl ht
  simp only [place_pt, jt_a, pol_a] at l i; exact ⟨i, l⟩
lemma law_d {a : Event → ℝ} (ka : Kink Z J a) (h1 : De Z J 1 a) (h2 : ∀ i : Fin 3, De Z J 2 (D i.succ a)) (ht : t ∈ J) :
    Integrable (fun x : Space => Ld c K S x (jt G (pt t x)) (a (pt t x)) fun i => D i.succ a (pt t x)) ∧ ∫ x : Space, Ld c K S x (jt G (pt t x)) (a (pt t x)) (fun i => D i.succ a (pt t x)) = 0 := by
  have l := law_slice E oJ oc A (fPd oJ ka) (dPd h1 h2) (fun _ => rfl) (fun _ _ => rfl) ht
  have i := (E.pol_De A.fd.j (dPd (k := k) h1 h2).j).int E.home.closed oJ E.home.thin le_rfl ht
  simp only [place_pt, jt_d, pol_d] at l i; exact ⟨i, l⟩
lemma law_u {a : Event → ℝ} (ka : Kink Z J a) (h1 : De Z J 1 a) (h2 : ∀ i : Fin 3, De Z J 2 (D i.succ a)) (ht : t ∈ J) :
    Integrable (fun x : Space => pol (QQ c K S x) (jt G (pt t x)) (yu fun i => D i.succ a (pt t x))) ∧ ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (yu fun i => D i.succ a (pt t x)) = 0 := by
  have l := law_slice E oJ oc A (fPu oJ ka) (dPu h1 h2) (fun _ => rfl) (fun _ _ => rfl) ht
  have i := (E.pol_De A.fd.j (dPu (k := k) h1 h2).j).int E.home.closed oJ E.home.thin le_rfl ht
  simp only [place_pt, jt_u] at l i; exact ⟨i, l⟩
/-- the store, in the form that is nearly a sum of squares -/
theorem rest_sum (ht : t ∈ J) : Integrable (fun x : Space => rest c K S x (jt G (pt t x))) ∧ su G t (fun x j => rest c K S x j) = kpi c * su G t fun x j => stock c K S x j := by
  have i1 := sint E oJ (q := fun x j => stock c K S x j) (stock_De E oJ A) ht
  obtain ⟨i2, z2⟩ := law_a E oJ A oc A.fair.a A.fd.j.a (fun i => A.fd.j.da i) ht
  obtain ⟨i3, z3⟩ := law_u E oJ A oc A.fair.u A.fd.u (fun i => A.fd.j.du i) ht
  have i4 := sint E oJ (q := fun x j => dF S x j) (dF_De E oJ A) ht
  have e : (fun x : Space => rest c K S x (jt G (pt t x))) = fun x => kpi c * (stock c K S x (jt G (pt t x)) + La c K S x (jt G (pt t x)) (G.a (pt t x)) (fun i => D i.succ G.a (pt t x)) + pol (QQ c K S x) (jt G (pt t x)) (yu fun i => D i.succ G.u (pt t x))) + 1 / 2 * dF S x (jt G (pt t x)) := by
    funext x; rw [pol_u]; rfl
  have I := (((i1.add i2).add i3).const_mul (kpi c)).add (i4.const_mul (1 / 2))
  refine ⟨by rw [e]; exact I, ?_⟩
  have z4 : ∫ x : Space, dF S x (jt G (pt t x)) = 0 := dF_zero E oJ A ht
  unfold su; rw [e]
  refine (integral_add (((i1.add i2).add i3).const_mul (kpi c)) (i4.const_mul (1 / 2))).trans ?_
  rw [integral_const_mul, integral_const_mul, z4, mul_zero, add_zero]
  congr 1; refine (integral_add (i1.add i2) i3).trans ?_
  rw [z3, add_zero]; exact (integral_add i1 i2).trans (by rw [z2, add_zero])
end

/-! ### what the weight rule gives -/
section
variable (W : Weak c K S Z h ep lam) (oJ : IsOpen J) (A : Mo c K S Z J G G')
include W oJ A
lemma hold {F : Event → ℝ} (kF : Kink Z J F) (h1 : De Z J 1 F) (h2 : ∀ i : Fin 3, De Z J 2 (D i.succ F)) (ht : t ∈ J) :
    Integrable (fun x => h x ^ 2 * (F (pt t x) * F (pt t x))) ∧ ∫ x, h x ^ 2 * (F (pt t x) * F (pt t x)) ≤ 4 * ∫ x : Space, ∑ i : Fin 3, D i.succ F (pt t x) * D i.succ F (pt t x) :=
  Holds.slice W.home.closed oJ W.home.thin W.weight kF h1 h2 ht
lemma ms_sum (ht : t ∈ J) : Integrable (fun x : Space => ms x h (jt G (pt t x))) ∧ su G t (fun x => ms x h) ≤ 4 * su G t fun _ => mS := by
  have E := W.env
  have H := fun i l => hold W oJ A ((A.fair.s.ij oJ i l).kink oJ) (A.fd.j.s i l) (fun m => A.fd.j.ds m i l) ht
  have e : (fun x : Space => ms x h (jt G (pt t x))) = fun x => ∑ i, ∑ l, h x ^ 2 * (G.s (pt t x) i l * G.s (pt t x) i l) := by funext x; unfold ms; simp only [Finset.mul_sum]; rfl
  have I2 : ∀ i l, Integrable fun x : Space => ∑ m : Fin 3, D m.succ (fun z => G.s z i l) (pt t x) * D m.succ (fun z => G.s z i l) (pt t x) := fun i l => sint E oJ (q := fun _ j => ∑ m, Jds j m i l * Jds j m i l) (De.sum (m := 4) _ fun m => (A.fd.j.ds m i l).mul (A.fd.j.ds m i l)) ht
  refine ⟨by rw [e]; exact integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun l _ => (H i l).1, ?_⟩
  unfold su; rw [e, integral_finsetSum _ fun i _ => integrable_finsetSum _ fun l _ => (H i l).1]
  have e2 : (fun x : Space => mS (jt G (pt t x))) = fun x => ∑ i, ∑ l, ∑ m : Fin 3, D m.succ (fun z => G.s z i l) (pt t x) * D m.succ (fun z => G.s z i l) (pt t x) := by
    funext x; unfold mS; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_comm
  rw [e2, integral_finsetSum _ fun i _ => integrable_finsetSum _ fun l _ => I2 i l, Finset.mul_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [integral_finsetSum _ fun l _ => (H i l).1, integral_finsetSum _ fun l _ => I2 i l, Finset.mul_sum]
  exact Finset.sum_le_sum fun l _ => (H i l).2
lemma md_sum (ht : t ∈ J) : Integrable (fun x : Space => md x h (jt G (pt t x))) ∧ su G t (fun x => md x h) ≤ 4 * su G t fun _ => mD := hold W oJ A A.fair.d A.fd.j.d (fun m => A.fd.j.dd m) ht
lemma ma_sum (ht : t ∈ J) : Integrable (fun x : Space => ma x h (jt G (pt t x))) ∧ su G t (fun x => ma x h) ≤ 4 * su G t fun _ => mA := hold W oJ A A.fair.a A.fd.j.a (fun m => A.fd.j.da m) ht
/-- the drift's size and slopes -/
noncomputable def _root_.LCC14.mb (x : Space) (h : Space → ℝ) (j : Jt k) : ℝ := h x ^ 2 * ∑ i, Jb j i * Jb j i
noncomputable def _root_.LCC14.mB (j : Jt k) : ℝ := ∑ i, ∑ l, Jdb j i l * Jdb j i l
lemma mb_sum (ht : t ∈ J) : Integrable (fun x : Space => mb x h (jt G (pt t x))) ∧ su G t (fun x => mb x h) ≤ 4 * su G t fun _ => mB := by
  have E := W.env
  have H := fun l => hold W oJ A ((A.fair.b.i oJ l).kink oJ) (A.fd.j.b l) (fun m => A.fd.j.db m l) ht
  have e : (fun x : Space => mb x h (jt G (pt t x))) = fun x => ∑ l, h x ^ 2 * (G.b (pt t x) l * G.b (pt t x) l) := by funext x; unfold mb; simp only [Finset.mul_sum]; rfl
  have I2 : ∀ l, Integrable fun x : Space => ∑ m : Fin 3, D m.succ (fun z => G.b z l) (pt t x) * D m.succ (fun z => G.b z l) (pt t x) := fun l => sint E oJ (q := fun _ j => ∑ m, Jdb j m l * Jdb j m l) (De.sum (m := 4) _ fun m => (A.fd.j.db m l).mul (A.fd.j.db m l)) ht
  refine ⟨by rw [e]; exact integrable_finsetSum _ fun i _ => (H i).1, ?_⟩
  unfold su; rw [e, integral_finsetSum _ fun i _ => (H i).1]
  have e2 : (fun x : Space => mB (jt G (pt t x))) = fun x => ∑ l, ∑ m : Fin 3, D m.succ (fun z => G.b z l) (pt t x) * D m.succ (fun z => G.b z l) (pt t x) := by
    funext x; unfold mB; rw [Finset.sum_comm]; rfl
  rw [e2, integral_finsetSum _ fun l _ => I2 l, Finset.mul_sum]
  exact Finset.sum_le_sum fun l _ => (H l).2
end
end LCC14
