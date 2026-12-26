import LCC14_Sums
/-! S5: no ripple grows at more than twice the pace at which matter can fall together. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {h : Space → ℝ} {ep lam t : ℝ} {x : Space} {e : Event}

/-! ### sums, kept with what they come to -/
def Su (f : Space → ℝ) (v : ℝ) : Prop := Integrable f ∧ ∫ x, f x = v
namespace Su
variable {f g : Space → ℝ} {v w : ℝ}
lemma add (h : Su f v) (h' : Su g w) : Su (fun x => f x + g x) (v + w) := ⟨h.1.add h'.1, (integral_add h.1 h'.1).trans (by rw [h.2, h'.2])⟩
lemma sub (h : Su f v) (h' : Su g w) : Su (fun x => f x - g x) (v - w) := ⟨h.1.sub h'.1, (integral_sub h.1 h'.1).trans (by rw [h.2, h'.2])⟩
lemma cmul (a : ℝ) (h : Su f v) : Su (fun x => a * f x) (a * v) := ⟨h.1.const_mul a, (integral_const_mul a f).trans (by rw [h.2])⟩
lemma mono (h : Su f v) (h' : Su g w) (l : ∀ᵐ x, f x ≤ g x) : v ≤ w := by rw [← h.2, ← h'.2]; exact integral_mono_ae h.1 h'.1 l
lemma pos (h : Su f v) (l : ∀ᵐ x, 0 ≤ f x) : 0 ≤ v := by rw [← h.2]; exact integral_nonneg_of_ae l
lemma congr (h : Su f v) (l : ∀ᵐ x, g x = f x) : Su g v := ⟨h.1.congr (l.mono fun _ h => h.symm), (integral_congr_ae l).trans h.2⟩
end Su

/-! ### the drift's slopes are less than the shear -/
lemma tw_sq (s b : Fin 3 → Fin 3 → ℝ) (sy : ∀ i l, s i l = s l i) (tr : ∑ i, s i i = 0) :
    ∑ i, ∑ l, (s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m)) * (s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m))
      = ∑ i, ∑ l, s i l * s i l + 2 * ∑ i, ∑ l, b i l * b i l + 2 / 3 * (∑ m, b m m) ^ 2 + 2 * (∑ i, ∑ l, (b i l * b l i - b i i * b l l)) - 4 * ∑ i, ∑ l, s i l * b i l := by
  have h1 := sy 1 0; have h2 := sy 2 0; have h3 := sy 2 1
  have h4 : s 2 2 = -s 0 0 - s 1 1 := by rw [Fin.sum_univ_three] at tr; linarith
  simp only [Fin.sum_univ_three, LCC10.one]; simp only [Fin.isValue, ite_true, show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide, show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide, ite_false]
  rw [h1, h2, h3, h4]; ring
section
variable (E : Env c K S Z) (oJ : IsOpen J) (A : Mo c K S Z J G G')
include E oJ A
lemma st_sym (he : e 0 ∈ J) (hz : place e ∉ Z) : (∀ i l, Jst (jt G e) i l = Jst (jt G e) l i) ∧ ∑ i, Jst (jt G e) i i = 0 := by
  have o := A.near E oJ he hz
  refine ⟨fun i l => D_near (o.mono fun z hz => A.fair.sym z hz.1 i l) 0, ?_⟩
  have s := fun i l => (A.fair.s.ij oJ i l).1 e he hz
  have a : D 0 (fun z => ∑ i : Fin 3, G.s z i i) e = 0 := by rw [D_near (F := fun _ => 0) (o.mono fun z hz => A.fair.even z hz.1)]; exact (HasD.const 0).v
  rwa [(HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := 0) (s i i)).v] at a
/-- the shape's change lies across the drift's slopes, and what is left of the shear holds twice the drift's slopes -/
theorem drift_two (ht : t ∈ J) : ∫ x : Space, ∑ i, ∑ l, Jst (jt G (pt t x)) i l * Jdb (jt G (pt t x)) i l = 0 ∧ 2 * su G t (fun _ => mB) + (∫ x : Space, ∑ i, ∑ l, Jst (jt G (pt t x)) i l * Jst (jt G (pt t x)) i l) ≤ su G t fun _ => mT := by
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have f := A.fd.j
  have cZ := E.home.closed; have nZ := E.home.thin
  -- two arrows
  have z1 : ∫ x : Space, ∑ i, ∑ l, Jst (jt G (pt t x)) i l * Jdb (jt G (pt t x)) i l = 0 := by
    have d : ∀ e, e 0 ∈ J → place e ∉ Z → ∑ i : Fin 3, D i.succ (fun e => ∑ l : Fin 3, G.b e l * D 0 (fun z => G.s z i l) e) e = ∑ i, ∑ l, Jst (jt G e) i l * Jdb (jt G e) i l := fun e he hz => by
      have s := fun i l => (A.fair.s.ij oJ i l).1 e he hz; have b := fun l => (A.fair.b.i oJ l).1 e he hz
      have ds : ∀ (c d : Fin 4) i l, HasD c (D d fun z => G.s z i l) (D c (D d fun z => G.s z i l) e) e := fun c d i l => HasD.of (LCC10.D_cd' (s i l) d (by simp))
      have one : ∀ i : Fin 3, D i.succ (fun e => ∑ l : Fin 3, G.b e l * D 0 (fun z => G.s z i l) e) e = ∑ l : Fin 3, (G.b e l * D i.succ (D 0 fun z => G.s z i l) e + D i.succ (fun z => G.b z l) e * D 0 (fun z => G.s z i l) e) := fun i =>
        (HasD.sum Finset.univ fun l : Fin 3 => hmul (HasD.of (c := i.succ) (b l)) (ds i.succ 0 i l)).v
      have zero : ∀ l : Fin 3, ∑ i : Fin 3, D i.succ (D 0 fun z => G.s z i l) e = 0 := fun l => by
        have o := A.near E oJ he hz
        have a : D 0 (fun z => ∑ i : Fin 3, D i.succ (fun z => G.s z i l) z) e = 0 := by
          rw [D_near (F := fun _ => 0) (o.mono fun z hz => A.across z hz.1 hz.2 l)]; exact (HasD.const 0).v
        rw [(HasD.sum Finset.univ fun i : Fin 3 => ds 0 i.succ i l).v] at a
        rw [← a]; exact Finset.sum_congr rfl fun i _ => D_comm (s i l) i.succ 0
      have two : ∑ i : Fin 3, ∑ l : Fin 3, G.b e l * D i.succ (D 0 fun z => G.s z i l) e = 0 := by
        rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_; rw [← Finset.mul_sum, zero, mul_zero]
      rw [Finset.sum_congr rfl fun i _ => one i]; simp only [Finset.sum_add_distrib]; rw [two, zero_add]
      exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => mul_comm _ _
    have q := spread0 (V := fun i e => ∑ l : Fin 3, G.b e l * D 0 (fun z => G.s z i l) e) cZ oJ nZ (fun i => .of oJ (fun e he hz => ContDiffAt.sum fun l _ => ((A.fair.b.i oJ l).1 e he hz).mul (LCC10.D_cd' ((A.fair.s.ij oJ i l).1 e he hz) _ (by simp))) fun e he => Lat.sum _ fun l => ((A.fair.b.i oJ l).lat oJ he).mul (((A.fair.s.ij oJ i l).D oJ 0).lat oJ he))
      (fun i => De.sum (m := 3) _ fun l => (f.b l).mul (f.st i l)) ((De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.st i l).mul (f.db i l)).congr d) ht
    rw [← q]; exact integral_congr_ae (nz.mono fun x hx => (d (pt t x) ht (by rwa [place_pt])).symm)
  have z2 : ∫ x : Space, ∑ i, ∑ l, (Jdb (jt G (pt t x)) i l * Jdb (jt G (pt t x)) l i - Jdb (jt G (pt t x)) i i * Jdb (jt G (pt t x)) l l) = 0 := by
    have d : ∀ e, e 0 ∈ J → place e ∉ Z → ∑ i : Fin 3, D i.succ (fun e => ∑ l : Fin 3, (G.b e l * D l.succ (fun z => G.b z i) e - G.b e i * D l.succ (fun z => G.b z l) e)) e = ∑ i, ∑ l, (Jdb (jt G e) i l * Jdb (jt G e) l i - Jdb (jt G e) i i * Jdb (jt G e) l l) := fun e he hz => by
      have b := fun l => (A.fair.b.i oJ l).1 e he hz
      have db : ∀ (c d : Fin 4) l, HasD c (D d fun z => G.b z l) (D c (D d fun z => G.b z l) e) e := fun c d l => HasD.of (LCC10.D_cd' (b l) d (by simp))
      have one : ∀ i : Fin 3, D i.succ (fun e => ∑ l : Fin 3, (G.b e l * D l.succ (fun z => G.b z i) e - G.b e i * D l.succ (fun z => G.b z l) e)) e
          = ∑ l : Fin 3, ((G.b e l * D i.succ (D l.succ fun z => G.b z i) e + D i.succ (fun z => G.b z l) e * D l.succ (fun z => G.b z i) e) - (G.b e i * D i.succ (D l.succ fun z => G.b z l) e + D i.succ (fun z => G.b z i) e * D l.succ (fun z => G.b z l) e)) := fun i =>
        (HasD.sum Finset.univ fun l : Fin 3 => (hmul (HasD.of (c := i.succ) (b l)) (db i.succ l.succ i)).sub (hmul (HasD.of (c := i.succ) (b i)) (db i.succ l.succ l))).v
      have two : ∑ i : Fin 3, ∑ l : Fin 3, G.b e l * D i.succ (D l.succ fun z => G.b z i) e = ∑ i : Fin 3, ∑ l : Fin 3, G.b e i * D i.succ (D l.succ fun z => G.b z l) e := by
        rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [D_comm (b l) l.succ i.succ]
      rw [Finset.sum_congr rfl fun i _ => one i]; simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib]; rw [two, add_sub_add_left_eq_sub]; rfl
    have q := spread0 (V := fun i e => ∑ l : Fin 3, (G.b e l * D l.succ (fun z => G.b z i) e - G.b e i * D l.succ (fun z => G.b z l) e)) cZ oJ nZ (fun i => .of oJ (fun e he hz => ContDiffAt.sum fun l _ => (((A.fair.b.i oJ l).1 e he hz).mul (LCC10.D_cd' ((A.fair.b.i oJ i).1 e he hz) _ (by simp))).sub (((A.fair.b.i oJ i).1 e he hz).mul (LCC10.D_cd' ((A.fair.b.i oJ l).1 e he hz) _ (by simp))))
        fun e he => Lat.sum _ fun l => (((A.fair.b.i oJ l).lat oJ he).mul (((A.fair.b.i oJ i).D oJ l.succ).lat oJ he)).sub (((A.fair.b.i oJ i).lat oJ he).mul (((A.fair.b.i oJ l).D oJ l.succ).lat oJ he)))
      (fun i => De.sum (m := 3) _ fun l => ((f.b l).mul (f.db l i)).sub ((f.b i).mul (f.db l l))) ((De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => ((f.db i l).mul (f.db l i)).sub ((f.db i i).mul (f.db l l))).congr d) ht
    rw [← q]; exact integral_congr_ae (nz.mono fun x hx => (d (pt t x) ht (by rwa [place_pt])).symm)
  have i1 := sint E oJ (q := fun _ j => ∑ i, ∑ l, Jst j i l * Jdb j i l) (De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.st i l).mul (f.db i l)) ht
  have i2 := sint E oJ (q := fun _ j => ∑ i, ∑ l, (Jdb j i l * Jdb j l i - Jdb j i i * Jdb j l l)) (De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => ((f.db i l).mul (f.db l i)).sub ((f.db i i).mul (f.db l l))) ht
  have iB : Su (fun x : Space => mB (jt G (pt t x))) (su G t fun _ => mB) := ⟨sint E oJ (q := fun _ => mB) (mB_De f) ht, rfl⟩
  have iT : Su (fun x : Space => mT (jt G (pt t x))) (su G t fun _ => mT) := ⟨sint E oJ (q := fun _ => mT) (mT_De f) ht, rfl⟩
  have i3 := sint E oJ (q := fun _ j => ∑ i, ∑ l, Jst j i l * Jst j i l) (De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.st i l).mul (f.st i l)) ht
  have L := (((iB.cmul 2).add ⟨i3, rfl⟩).add ((Su.cmul 2 ⟨i2, z2⟩).sub (Su.cmul 4 ⟨i1, z1⟩))).mono iT (nz.mono fun x hx => by
    have s := st_sym E oJ A (e := pt t x) ht (by rwa [place_pt])
    have q := tw_sq (Jst (jt G (pt t x))) (Jdb (jt G (pt t x))) s.1 s.2
    have T : mT (jt G (pt t x)) = _ := q
    rw [T]; unfold mB
    have b := sq_nonneg (∑ m, Jdb (jt G (pt t x)) m m)
    linarith)
  exact ⟨z1, by linarith⟩
theorem drift_sum (ht : t ∈ J) : 2 * su G t (fun _ => mB) ≤ su G t fun _ => mT := by
  have a : 0 ≤ ∫ x : Space, ∑ i, ∑ l, Jst (jt G (pt t x)) i l * Jst (jt G (pt t x)) i l := integral_nonneg fun x => ss00 fun i l => Jst (jt G (pt t x)) i l
  linarith [(drift_two E oJ A ht).2]
end

/-! ### all of it -/
section
variable (W : Weak c K S Z h ep lam) (oJ : IsOpen J) (A : Mo c K S Z J G G')
include W oJ A
variable (h) (lam) in
/-- the sum of all squares -/
noncomputable def _root_.LCC14.big (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (j : Jt k) : ℝ := mT j + mS j + (mg c K x j + mZ c S x j + mY c S x j) + mX c K x lam j
lemma sq_pos (x : Space) (j : Jt k) : (0 ≤ mT j ∧ 0 ≤ mS j ∧ 0 ≤ mg c K x j) ∧ (0 ≤ mZ c S x j ∧ 0 ≤ mY c S x j ∧ 0 ≤ mX c K x lam j) ∧ 0 ≤ mD j ∧ 0 ≤ mA j ∧ 0 ≤ mB j := by
  have H := W.wx (x := x); have k0 := H.k0
  exact ⟨⟨ss00 _, Finset.sum_nonneg fun i _ => ss00 _, mul_nonneg k0.le (Finset.sum_nonneg fun g _ => mul_nonneg (H.hM g) (ss0 _ _))⟩,
    ⟨mul_nonneg k0.le (mul_nonneg H.hr (mul_self_nonneg _)), mul_nonneg k0.le (mul_nonneg (div_nonneg H.hW H.hP) (ss0 _ _)), H.X0 _⟩, ss0 _ _, ss0 _ _, ss00 _⟩
end
section
variable (W : Weak c K S Z h ep lam) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
include W oJ oc A
/-- every part of the store, summed, against the others -/
theorem sums (ht : t ∈ J) : ∃ IT IS Ig IZ IY IX ID IA IB : ℝ, (Su (fun x : Space => mT (jt G (pt t x))) IT ∧ Su (fun x : Space => mS (jt G (pt t x))) IS ∧ Su (fun x : Space => mg c K x (jt G (pt t x))) Ig ∧ Su (fun x : Space => mZ c S x (jt G (pt t x))) IZ ∧ Su (fun x : Space => mY c S x (jt G (pt t x))) IY ∧ Su (fun x : Space => mX c K x lam (jt G (pt t x))) IX)
    ∧ (Su (fun x : Space => mD (jt G (pt t x))) ID ∧ Su (fun x : Space => mA (jt G (pt t x))) IA ∧ Su (fun x : Space => mB (jt G (pt t x))) IB)
    ∧ (0 ≤ IT ∧ 0 ≤ IS ∧ 0 ≤ Ig ∧ 0 ≤ IZ ∧ 0 ≤ IY ∧ 0 ≤ IX ∧ 0 ≤ ID ∧ 0 ≤ IA ∧ 0 ≤ IB)
    ∧ 2 * IB ≤ IT ∧ ID ≤ 11 / 10000 * IS + 6 / 10000 * IZ + 65 / 1000 * IX ∧ IA ≤ 2 / 1000 * IS + 4 / 100 * IZ + 8 / 100 * IX
    ∧ 2479 / 10000 * IT + 230 / 1000 * IS + 4915 / 10000 * (Ig + IZ + IY) - 102 / 100 * IX ≤ kpi c * su G t (fun x j => stock c K S x j)
    ∧ kpi c * su G t (fun x j => stock c K S x j) ≤ 2521 / 10000 * IT + 270 / 1000 * IS + 5085 / 10000 * (Ig + IZ + IY) + 102 / 100 * IX := by
  have E := W.env; have f := A.fd.j
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using E.home.thin
  have hz : ∀ x, x ∉ Z → place (pt t x) ∉ Z := fun x hx => by rwa [place_pt]
  have iT : Su (fun x : Space => mT (jt G (pt t x))) (su G t fun _ => mT) := ⟨sint E oJ (q := fun _ => mT) (mT_De f) ht, rfl⟩
  have iS : Su (fun x : Space => mS (jt G (pt t x))) (su G t fun _ => mS) := ⟨sint E oJ (q := fun _ => mS) (mS_De f) ht, rfl⟩
  have ig : Su (fun x : Space => mg c K x (jt G (pt t x))) (su G t fun x => mg c K x) := ⟨sint E oJ (q := fun x => mg c K x) (mg_De E f) ht, rfl⟩
  have iZ : Su (fun x : Space => mZ c S x (jt G (pt t x))) (su G t fun x => mZ c S x) := ⟨sint E oJ (q := fun x => mZ c S x) (mZ_De E f) ht, rfl⟩
  have iY : Su (fun x : Space => mY c S x (jt G (pt t x))) (su G t fun x => mY c S x) := ⟨sint E oJ (q := fun x => mY c S x) (mY_De E f) ht, rfl⟩
  have iX : Su (fun x : Space => mX c K x lam (jt G (pt t x))) (su G t fun x => mX c K x lam) := ⟨sint E oJ (q := fun x => mX c K x lam) (mX_De E f) ht, rfl⟩
  have iD : Su (fun x : Space => mD (jt G (pt t x))) (su G t fun _ => mD) := ⟨sint E oJ (q := fun _ => mD) (mD_De f) ht, rfl⟩
  have iA : Su (fun x : Space => mA (jt G (pt t x))) (su G t fun _ => mA) := ⟨sint E oJ (q := fun _ => mA) (mA_De f) ht, rfl⟩
  have iB : Su (fun x : Space => mB (jt G (pt t x))) (su G t fun _ => mB) := ⟨sint E oJ (q := fun _ => mB) (mB_De f) ht, rfl⟩
  have Ms := ms_sum W oJ A ht; have Md := md_sum W oJ A ht; have Ma := ma_sum W oJ A ht
  have is : Su (fun x : Space => ms x h (jt G (pt t x))) (su G t fun x => ms x h) := ⟨Ms.1, rfl⟩
  have id : Su (fun x : Space => md x h (jt G (pt t x))) (su G t fun x => md x h) := ⟨Md.1, rfl⟩
  have ia : Su (fun x : Space => ma x h (jt G (pt t x))) (su G t fun x => ma x h) := ⟨Ma.1, rfl⟩
  have P := fun x : Space => sq_pos W oJ A x (jt G (pt t x))
  have dv0 : ∀ x ∉ Z, ∀ m, dv (jt G (pt t x)) m = 0 := fun x hx m => A.across _ ht (hz x hx) m
  -- the law of n tested with d; the law of the size tested with a
  obtain ⟨a1, a2⟩ := law_a E oJ A oc A.fair.d f.d (fun i => f.dd i) ht
  obtain ⟨d1, d2⟩ := law_d E oJ A oc A.fair.a f.a (fun i => f.da i) ht
  have L1 := (iD.cmul (39 / 10)).mono ((Su.cmul (kpi c) ⟨a1, a2⟩).add ((((is.cmul (1 / 1000)).add (id.cmul (4 / 1000))).add (iZ.cmul (2 / 1000))).add (iX.cmul (252 / 1000)))) (nz.mono fun x hx => by
    have := La_d (W.wx (x := x)) (dv0 x hx) fun i l => A.fair.sym (pt t x) ht i l
    exact this)
  have L2 := (iA.cmul (39 / 10)).mono ((Su.cmul (kpi c) ⟨d1, d2⟩).add (((((is.cmul (1 / 1000)).add (id.cmul (5 / 1000))).add (ia.cmul (138 / 1000))).add (iZ.cmul (131 / 1000))).add (iX.cmul (255 / 1000)))) (nz.mono fun x hx => Ld_a (W.wx (x := x)) (dv0 x hx))
  -- the store
  obtain ⟨r1, r2⟩ := rest_sum E oJ A oc ht
  have iR : Su (fun x : Space => rest c K S x (jt G (pt t x))) (kpi c * su G t fun x j => stock c K S x j) := ⟨r1, r2⟩
  have R := fun x (hx : x ∉ Z) => rest_bd (W.wx (x := x)) (dv0 x hx) fun g => by have := W.tide g x (Jx (jt G (pt t x)) g) hx; rwa [nsq3] at this
  have small := (((((((iT.cmul (21 / 10000)).add (iS.cmul (37 / 10000))).add (ig.cmul (7 / 1000))).add (iZ.cmul (6 / 1000))).add (iY.cmul (5 / 1000))).add (is.cmul (3 / 1000))).add (id.cmul (9 / 1000))).add (iD.cmul (4046 / 1000))
  have small := small.add (iX.cmul (755 / 1000))
  have main := ((iT.add iS).cmul (1 / 4)).add (((ig.add iZ).add iY).cmul (1 / 2))
  have L3 := iR.mono (main.add small) (nz.mono fun x hx => by have := (abs_le.1 (R x hx)).2; linarith)
  have L4 := (main.sub small).mono iR (nz.mono fun x hx => by have := (abs_le.1 (R x hx)).1; linarith)
  have L5 := drift_sum E oJ A ht
  have T0 := iT.pos (.of_forall fun x => (P x).1.1); have S0 := iS.pos (.of_forall fun x => (P x).1.2.1); have g0 := ig.pos (.of_forall fun x => (P x).1.2.2)
  have Z0 := iZ.pos (.of_forall fun x => (P x).2.1.1); have Y0 := iY.pos (.of_forall fun x => (P x).2.1.2.1); have X0 := iX.pos (.of_forall fun x => (P x).2.1.2.2)
  have D0 := iD.pos (.of_forall fun x => (P x).2.2.1); have A0 := iA.pos (.of_forall fun x => (P x).2.2.2.1); have B0 := iB.pos (.of_forall fun x => (P x).2.2.2.2)
  have M1 := Ms.2; have M2 := Md.2; have M3 := Ma.2
  have bD : (su G t fun _ => mD) ≤ 11 / 10000 * (su G t fun _ => mS) + 6 / 10000 * (su G t fun x => mZ c S x) + 65 / 1000 * su G t fun x => mX c K x lam := by linarith
  exact ⟨_, _, _, _, _, _, _, _, _, ⟨iT, iS, ig, iZ, iY, iX⟩, ⟨iD, iA, iB⟩, ⟨T0, S0, g0, Z0, Y0, X0, D0, A0, B0⟩, L5, bD, by linarith, by linarith, by linarith⟩
end
end LCC14
