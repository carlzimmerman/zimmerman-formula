import LCC14_Bound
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

/-- what grows no faster than C times itself, forward or back -/
theorem pace (oc : J.OrdConnected) {Y Y' : ℝ → ℝ} {C : ℝ} (d : ∀ t ∈ J, HasDerivAt Y (Y' t) t) (b : ∀ t ∈ J, |Y' t| ≤ C * Y t) : ∀ t ∈ J, ∀ t' ∈ J, Y t' ≤ Real.exp (C * |t' - t|) * Y t := by
  have cv : Convex ℝ J := oc.convex
  have de : ∀ (s : ℝ), ∀ t ∈ J, HasDerivAt (fun t => Real.exp (s * t) * Y t) (Real.exp (s * t) * (s * Y t + Y' t)) t := fun s t ht => by
    have a := (((hasDerivAt_id t).const_mul s).exp).mul (d t ht)
    refine a.congr_deriv ?_; simp only [id, mul_one]; ring
  have co : ∀ s : ℝ, ContinuousOn (fun t => Real.exp (s * t) * Y t) J := fun s t ht => (de s t ht).continuousAt.continuousWithinAt
  have df : ∀ s : ℝ, DifferentiableOn ℝ (fun t => Real.exp (s * t) * Y t) (interior J) := fun s t ht => (de s t (interior_subset ht)).differentiableAt.differentiableWithinAt
  have dn : AntitoneOn (fun t => Real.exp (-C * t) * Y t) J := antitoneOn_of_deriv_nonpos cv (co _) (df _) fun t ht => by
    rw [(de _ t (interior_subset ht)).deriv]; have := (abs_le.1 (b t (interior_subset ht))).2
    exact mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le (by linarith)
  have up : MonotoneOn (fun t => Real.exp (C * t) * Y t) J := monotoneOn_of_deriv_nonneg cv (co _) (df _) fun t ht => by
    rw [(de _ t (interior_subset ht)).deriv]; have := (abs_le.1 (b t (interior_subset ht))).1
    exact mul_nonneg (Real.exp_pos _).le (by linarith)
  intro t ht t' ht'
  rcases le_total t t' with q | q
  · have a := dn ht ht' q; simp only at a
    rw [abs_of_nonneg (by linarith)]
    have e : Real.exp (C * (t' - t)) = Real.exp (C * t') * Real.exp (-C * t) := by rw [← Real.exp_add]; congr 1; ring
    have o : Real.exp (C * t') * Real.exp (-C * t') = 1 := by rw [← Real.exp_add]; simp
    calc Y t' = Real.exp (C * t') * (Real.exp (-C * t') * Y t') := by rw [← mul_assoc, o, one_mul]
      _ ≤ Real.exp (C * t') * (Real.exp (-C * t) * Y t) := mul_le_mul_of_nonneg_left a (Real.exp_pos _).le
      _ = _ := by rw [e]; ring
  · have a := up ht' ht q; simp only at a
    rw [abs_of_nonpos (by linarith)]
    have e : Real.exp (C * -(t' - t)) = Real.exp (-C * t') * Real.exp (C * t) := by rw [← Real.exp_add]; congr 1; ring
    have o : Real.exp (-C * t') * Real.exp (C * t') = 1 := by rw [← Real.exp_add]; simp
    calc Y t' = Real.exp (-C * t') * (Real.exp (C * t') * Y t') := by rw [← mul_assoc, o, one_mul]
      _ ≤ Real.exp (-C * t') * (Real.exp (C * t) * Y t) := mul_le_mul_of_nonneg_left a (Real.exp_pos _).le
      _ = _ := by rw [e]; ring

section
variable (W : Weak c K S Z h ep lam) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
/-- how fast matter's part of the sum changes -/
noncomputable def mX' (c : Par) (K : Fin k → Kind) (x : Space) (lam : ℝ) (j : Jt k) : ℝ := kpi c * ∑ g, (K g).M x * (lam ^ 2 * ∑ i, 2 * (Jx j g i * Jv j g i))
include W oJ A
lemma mX'_De : De Z J 4 fun e => mX' c K (place e) lam (jt G e) := by
  have f := A.fd.j
  have a := ((mm_De W.env f (u := fun e g i => Jx (jt G e) g i) (v := fun e g i => Jv (jt G e) g i) (fun R g i => f.x R 0 g i) fun R g i => f.v R 0 g i).cmul (2 * lam ^ 2)).cmul (kpi c)
  refine a.congr fun e _ _ => ?_
  unfold mX'; congr 1; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun g _ => by rw [← Finset.mul_sum]; ring
lemma dX (ht : t ∈ J) : HasDerivAt (fun t => su G t fun x => mX c K x lam) (su G t fun x => mX' c K x lam) t := by
  have E := W.env
  have := (mX_De (lam := lam) E A.fd.j).ddt (mX'_De W oJ A) le_rfl E.home.closed oJ E.home.thin (fun x hx t ht => ?_) ht
  · unfold su; simpa only [place_pt] using this
  · simp only [place_pt]
    have q : ∀ g i, HasDerivAt (fun t => Jx (jt G (pt t x)) g i) (Jv (jt G (pt t x)) g i) t := fun g i => by
      have sm := (at3 i).contDiff.contDiffAt.comp _ ((A.fair.x g).1 (pt t x) ht (by rwa [place_pt]))
      exact along (F := fun z => G.x g z i) x (sm.differentiableAt (by simp))
    unfold mX mX'
    refine (HasDerivAt.fun_sum fun g _ => ((HasDerivAt.fun_sum fun i _ => (q g i).mul (q g i)).const_mul (lam ^ 2)).const_mul ((K g).M x)).const_mul (kpi c) |>.congr_deriv ?_
    congr 1; exact Finset.sum_congr rfl fun g _ => by congr 2; exact Finset.sum_congr rfl fun i _ => by ring
omit A in
lemma X'_le (x : Space) (j : Jt k) : |mX' c K x lam j| ≤ lam * (72 / 100 * mX c K x lam j + 100 / 72 * (11 / 10 * mg c K x j + 44 / 1000 * mb x h j)) := by
  have H := W.wx (x := x); have k0 := H.k0; have l0 := H.hla
  have one : ∀ g i, |lam ^ 2 * (2 * (Jx j g i * Jv j g i))| ≤ lam * (72 / 100 * (lam ^ 2 * (Jx j g i * Jx j g i)) + 100 / 72 * (11 / 10 * (jga j g i * jga j g i) + 11 * (Jb j i * Jb j i))) := fun g i => by
    have v : Jv j g i = jga j g i - Jb j i := by unfold jga; ring
    rw [v]; generalize jga j g i = p; generalize Jb j i = q; generalize Jx j g i = u
    have a : (p - q) ^ 2 ≤ 11 / 10 * (p * p) + 11 * (q * q) := by nlinarith [sq_nonneg (p + 10 * q)]
    have b : |2 * (lam * u * (p - q))| ≤ 72 / 100 * (lam * u) ^ 2 + 100 / 72 * (p - q) ^ 2 := by
      rw [abs_le]; constructor <;> nlinarith [sq_nonneg (72 / 100 * (lam * u) + (p - q)), sq_nonneg (72 / 100 * (lam * u) - (p - q))]
    calc _ = lam * |2 * (lam * u * (p - q))| := by rw [← abs_of_nonneg l0, ← abs_mul, abs_of_nonneg l0]; congr 1; ring
      _ ≤ lam * (72 / 100 * (lam * u) ^ 2 + 100 / 72 * (11 / 10 * (p * p) + 11 * (q * q))) := mul_le_mul_of_nonneg_left (b.trans (by linarith)) l0
      _ = _ := by ring
  have b4 : kpi c * ((∑ g, (K g).M x) * ∑ i, Jb j i * Jb j i) ≤ 4 / 1000 * mb x h j := by
    have := mul_le_mul_of_nonneg_right H.M1 (Finset.sum_nonneg fun i (_ : i ∈ (Finset.univ : Finset (Fin 3))) => mul_self_nonneg (Jb j i))
    unfold mb; linarith
  calc |mX' c K x lam j| ≤ kpi c * ∑ g, (K g).M x * ∑ i, lam * (72 / 100 * (lam ^ 2 * (Jx j g i * Jx j g i)) + 100 / 72 * (11 / 10 * (jga j g i * jga j g i) + 11 * (Jb j i * Jb j i))) := by
        unfold mX'; rw [abs_mul, abs_of_pos k0]
        refine mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun g _ => ?_)) k0.le
        rw [abs_mul, abs_of_nonneg (H.hM g), Finset.mul_sum]
        exact mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => one g i)) (H.hM g)
    _ = lam * (72 / 100 * mX c K x lam j + 100 / 72 * (11 / 10 * mg c K x j + 11 * (kpi c * ((∑ g, (K g).M x) * ∑ i, Jb j i * Jb j i)))) := by
        unfold mX mg
        have e : ∀ g, (K g).M x * ∑ i, lam * (72 / 100 * (lam ^ 2 * (Jx j g i * Jx j g i)) + 100 / 72 * (11 / 10 * (jga j g i * jga j g i) + 11 * (Jb j i * Jb j i)))
            = lam * (72 / 100) * ((K g).M x * (lam ^ 2 * ∑ i, Jx j g i * Jx j g i)) + lam * (100 / 72) * (11 / 10) * ((K g).M x * ∑ i, jga j g i * jga j g i) + lam * (100 / 72) * 11 * ((K g).M x * ∑ i, Jb j i * Jb j i) := fun g => by
          simp only [mul_add, Finset.sum_add_distrib, ← Finset.mul_sum]; ring
        rw [Finset.sum_congr rfl fun g _ => e g, Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.sum_mul]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (by linarith) l0
include oc
/-- all of it, bounded for all times by what it is at one -/
theorem tame : (∀ t ∈ J, Su (fun x : Space => big lam c K S x (jt G (pt t x))) (su G t fun x => big lam c K S x) ∧ Integrable (fun x : Space => mA (jt G (pt t x)) + mD (jt G (pt t x)) + mB (jt G (pt t x))) ∧ ∫ x : Space, (mA (jt G (pt t x)) + mD (jt G (pt t x)) + mB (jt G (pt t x))) ≤ su G t fun x => big lam c K S x)
    ∧ (∀ t ∈ J, ∀ t' ∈ J, (su G t' fun x => big lam c K S x) ≤ 12 * Real.exp (4 * lam * |t' - t|) * su G t fun x => big lam c K S x)
    ∧ ∀ t ∈ J, kpi c * su G t (fun x j => stock c K S x j) + 5 / 4 * su G t (fun x => mX c K x lam) ≤ 0 → ∀ t' ∈ J, (su G t' fun x => big lam c K S x) ≤ 0 := by
  have E := W.env; have l0 := W.la0
  have kp := keep E oJ A oc
  set Y : ℝ → ℝ := fun t => kpi c * su G t (fun x j => stock c K S x j) + 5 / 4 * su G t (fun x => mX c K x lam) with hY
  -- the bounds at each time
  have at' : ∀ t ∈ J, (Su (fun x : Space => big lam c K S x (jt G (pt t x))) (su G t fun x => big lam c K S x) ∧ Integrable (fun x : Space => mA (jt G (pt t x)) + mD (jt G (pt t x)) + mB (jt G (pt t x))) ∧ ∫ x : Space, (mA (jt G (pt t x)) + mD (jt G (pt t x)) + mB (jt G (pt t x))) ≤ su G t fun x => big lam c K S x)
      ∧ 23 / 100 * (su G t fun x => big lam c K S x) ≤ Y t ∧ Y t ≤ 227 / 100 * (su G t fun x => big lam c K S x) ∧ |5 / 4 * su G t fun x => mX' c K x lam| ≤ 4 * lam * Y t := fun t ht => by
    obtain ⟨IT, IS, Ig, IZ, IY, IX, ID, IA, IB, ⟨iT, iS, ig, iZ, iY, iX⟩, ⟨iD, iA, iB⟩, ⟨T0, S0, g0, Z0, Y0, X0, D0, A0, B0⟩, b1, b2, b3, lo, hi⟩ := sums W oJ oc A ht
    have ib := ((iT.add iS).add ((ig.add iZ).add iY)).add iX
    have eb : (su G t fun x => big lam c K S x) = IT + IS + (Ig + IZ + IY) + IX := ib.2
    have eX : (su G t fun x => mX c K x lam) = IX := iX.2
    have il := (iA.add iD).add iB
    have Mb := mb_sum W oJ A ht
    have eB : (su G t fun _ => mB) = IB := iB.2
    rw [eB] at Mb
    have iX' : Su (fun x : Space => mX' c K x lam (jt G (pt t x))) (su G t fun x => mX' c K x lam) := ⟨sint E oJ (q := fun x => mX' c K x lam) (mX'_De W oJ A) ht, rfl⟩
    have iU := (((iX.cmul (72 / 100)).add (((ig.cmul (11 / 10)).add (Su.cmul (44 / 1000) ⟨Mb.1, rfl⟩)).cmul (100 / 72))).cmul lam)
    have u1 := iX'.mono iU (.of_forall fun x => (abs_le.1 (X'_le W oJ x _)).2)
    have u2 := (iU.cmul (-1)).mono iX' (.of_forall fun x => by have := (abs_le.1 (X'_le W oJ x (jt G (pt t x)))).1; linarith)
    have mb0 := Mb.2
    have yl : 2479 / 10000 * IT + 230 / 1000 * IS + 4915 / 10000 * (Ig + IZ + IY) + 23 / 100 * IX ≤ Y t := by simp only [hY, eX]; linarith
    refine ⟨⟨by rw [eb]; exact ib, il.1, by rw [il.2, eb]; linarith⟩, by rw [eb]; linarith, by rw [eb]; simp only [hY, eX]; linarith, ?_⟩
    have key : 5 / 4 * (72 / 100 * IX + 100 / 72 * (11 / 10 * Ig + 44 / 1000 * ∫ x : Space, mb x h (jt G (pt t x)))) ≤ 4 * Y t := by
      have : (∫ x : Space, mb x h (jt G (pt t x))) ≤ 4 * IB := mb0
      linarith
    have key' := mul_le_mul_of_nonneg_left key l0
    rw [abs_le]; constructor <;> linarith
  have dY : ∀ t ∈ J, HasDerivAt Y (5 / 4 * su G t fun x => mX' c K x lam) t := fun t ht => by
    have a := ((dX W oJ A ht).const_mul (5 / 4)).const_add (kpi c * su G t fun x j => stock c K S x j)
    exact a.congr_of_eventuallyEq (by filter_upwards [oJ.mem_nhds ht] with s hs; simp only [hY]; congr 2; exact kp s hs t ht)
  have P := pace oc dY fun t ht => (at' t ht).2.2.2
  refine ⟨fun t ht => (at' t ht).1, fun t ht t' ht' => ?_, fun t ht y0 t' ht' => ?_⟩
  · have a := (at' t' ht').2.1; have b := (at' t ht).2.2.1; have p := P t ht t' ht'
    have x0 := Real.exp_pos (4 * lam * |t' - t|)
    have B0 : 0 ≤ su G t fun x => big lam c K S x := (at' t ht).1.1.pos (.of_forall fun x => by have := sq_pos W oJ A x (jt G (pt t x)); unfold big; linarith [this.1.1, this.1.2.1, this.1.2.2, this.2.1.1, this.2.1.2.1, this.2.1.2.2])
    have := mul_le_mul_of_nonneg_left b x0.le
    have := mul_nonneg x0.le B0
    linarith
  · have a := (at' t' ht').2.1; have p := P t ht t' ht'
    have := mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.2 (Real.exp_pos (4 * lam * |t' - t|)).le) y0
    simp only [hY] at p a this; linarith
end

/-- what is counted is what is read -/
lemma bulk_read (x : Space) (G : Rip k) (e : Event) (hx : place e = x) : bulk c K S lam G e = big lam c K S x (jt G e) := by
  subst hx
  have t1 : ∑ i, ∑ l, twist G e i l ^ 2 = mT (jt G e) := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
  have t2 : ∑ m : Fin 3, ∑ i, ∑ l, D m.succ (fun z => G.s z i l) e ^ 2 = mS (jt G e) := Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
  have t3 : ∀ j, ‖gait G j e‖ ^ 2 = ∑ i, jga (jt G e) j i * jga (jt G e) j i := fun j => by rw [nsq3]; rfl
  have t4 : ∀ j, ‖G.x j e‖ ^ 2 = ∑ i, Jx (jt G e) j i * Jx (jt G e) j i := fun j => nsq3 _
  have t5 : ‖veer S G e‖ ^ 2 = ∑ i, py S (place e) (jt G e) i * py S (place e) (jt G e) i := by rw [nsq3]; simp only [veer_read]
  unfold bulk; simp only [t1, t2, t3, t4, t5, pull_read, mul_add, Finset.sum_add_distrib]
  unfold big mg mZ mY mX; change _ + _ + (kpi c * _ + kpi c * _ + (kpi c * _ + kpi c * _)) = _; ring
lemma lean_read (e : Event) : lean G e = mA (jt G e) + mD (jt G e) + mB (jt G e) := by
  have t1 : ‖grad G.a e‖ ^ 2 = mA (jt G e) := nsq3 _
  have t2 : ‖grad G.d e‖ ^ 2 = mD (jt G e) := nsq3 _
  have t3 : ∑ i : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.b z l) e ^ 2 = mB (jt G e) := Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => sq _
  unfold lean; rw [t1, t2, t3]
theorem s5 : S5 := by
  intro k w K S Z h ep la J G hL W oJ oc A
  have M := A.mo hL W.env oJ oc
  obtain ⟨T1, T2, _⟩ := tame W oJ oc M
  have R : ∀ t, (fun x : Space => bulk (w.par S.mu) K S la G (Fin.cons t fun i => x i)) = fun x => big la (w.par S.mu) K S x (jt G (pt t x)) := fun t => funext fun x => bulk_read x G (pt t x) (place_pt t x)
  have R' : ∀ t, total (bulk (w.par S.mu) K S la G) t = su G t fun x => big la (w.par S.mu) K S x := fun t => by unfold total; rw [R]; rfl
  have L : ∀ t, (fun x : Space => lean G (Fin.cons t fun i => x i)) = fun x => mA (jt G (pt t x)) + mD (jt G (pt t x)) + mB (jt G (pt t x)) := fun t => funext fun x => lean_read (pt t x)
  refine ⟨fun t ht => ⟨by rw [R]; exact (T1 t ht).1.1, by rw [L]; exact (T1 t ht).2.1⟩, fun t ht t' ht' => by rw [R', R']; exact T2 t ht t' ht', fun t ht => ?_⟩
  rw [R']; unfold total; rw [L]; exact (T1 t ht).2.2
end LCC14
