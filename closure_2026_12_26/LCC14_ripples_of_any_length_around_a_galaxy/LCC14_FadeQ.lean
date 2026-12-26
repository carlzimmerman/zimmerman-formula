import LCC14_Fade
/-! Around a weak galaxy the ripple's action fades as 1/r^4, when the ripple fades as it should. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G X : Rip k} {e : Event} {t : ℝ} {m : ℕ}

/-- one within R -/
noncomputable def bx (R : ℝ) (x : Space) : ℝ := if ‖x‖ < R then 1 else 0
lemma bx_De (R : ℝ) (m : ℕ) : De Z J m fun e => bx R (place e) := by
  have mb : Measurable (bx R) := Measurable.ite (measurableSet_lt continuous_norm.measurable measurable_const) measurable_const measurable_const
  exact De.lump (F := bx R) (mb.comp measurable_subtype_coe) (R := R) (B := 1) (fun x hx => by unfold bx; rw [ite_eq_right (not_lt.2 hx)]) (fun x _ hx => by unfold bx; rw [ite_eq_left hx, abs_one]) m
/-- what is bounded on bounded pieces, cut at R -/
lemma Jump.cut {F : Event → ℝ} (h : Jump Z J F) (R : ℝ) (m : ℕ) : De Z J m fun e => bx R (place e) * F e where
  meas := (bx_De (Z := Z) (J := J) R 0).meas.mul (continuous_iff_continuousAt.2 fun p : {e : Event // e 0 ∈ J ∧ place e ∉ Z} => (h.1 p.1 p.2.1 p.2.2).continuousAt.comp continuous_subtype_val.continuousAt).measurable
  time x hx s hs := by
    have c : Continuous fun t : ℝ => pt t x := pt_cd.continuous.comp (by fun_prop : Continuous fun t : ℝ => (t, x))
    have a : ContinuousAt (fun s => F (pt s x)) s := ContinuousAt.comp (f := fun s => pt s x) (h.1 (pt s x) hs (by rwa [place_pt])).continuousAt c.continuousAt
    simp only [place_pt]; exact (continuousAt_const.mul a).continuousWithinAt
  bd t t' ht := by
    obtain ⟨B, b⟩ := h.2 ((fun q : ℝ × Space => pt q.1 q.2) '' (Icc t t' ×ˢ Metric.closedBall 0 R)) (by rintro _ ⟨⟨s, x⟩, ⟨hs, _⟩, rfl⟩; exact (ht hs : s ∈ J)) ((isCompact_Icc.prod (isCompact_closedBall _ _)).image pt_cd.continuous)
    refine ⟨|B| * (1 + |R|) ^ m, by positivity, fun p hp hz => ?_⟩
    have q := one_far (place p)
    unfold bx; split_ifs with hR
    · rw [one_mul, le_div_iff₀ (by positivity)]
      exact mul_le_mul ((b p ⟨(p 0, place p), ⟨hp, by simpa using hR.le⟩, pt_place p⟩).trans (le_abs_self B)) (pow_le_pow_left₀ q.le (by linarith [le_abs_self R]) m) (by positivity) (abs_nonneg _)
    · rw [zero_mul, abs_zero]; positivity

/-- what is read fades as it should -/
structure Fad (Z : Set Space) (J : Set ℝ) (j : Event → Jt k) : Prop where
  a : De Z J 1 fun e => Ja (j e)
  d : De Z J 1 fun e => Jd (j e)
  s : ∀ i l, De Z J 1 fun e => Js (j e) i l
  b : ∀ i, De Z J 1 fun e => Jb (j e) i
  p : ∀ i, De Z J 2 fun e => Jp (j e) i
  x : ∀ R m h i, De Z J m fun e => bx R (place e) * Jx (j e) h i
  da : ∀ i, De Z J 2 fun e => Jda (j e) i
  dd : ∀ i, De Z J 2 fun e => Jdd (j e) i
  du : ∀ i, De Z J 2 fun e => Jdu (j e) i
  st : ∀ i l, De Z J 2 fun e => Jst (j e) i l
  ds : ∀ m i l, De Z J 2 fun e => Jds (j e) m i l
  db : ∀ i l, De Z J 2 fun e => Jdb (j e) i l
  v : ∀ R m h i, De Z J m fun e => bx R (place e) * Jv (j e) h i
lemma Fad.add {j j' : Event → Jt k} (h : Fad Z J j) (h' : Fad Z J j') : Fad Z J fun e => j e + j' e where
  a := h.a.add h'.a
  d := h.d.add h'.d
  s i l := (h.s i l).add (h'.s i l)
  b i := (h.b i).add (h'.b i)
  p i := (h.p i).add (h'.p i)
  x R m g i := ((h.x R m g i).add (h'.x R m g i)).congr fun e _ _ => mul_add _ _ _
  da i := (h.da i).add (h'.da i)
  dd i := (h.dd i).add (h'.dd i)
  du i := (h.du i).add (h'.du i)
  st i l := (h.st i l).add (h'.st i l)
  ds m i l := (h.ds m i l).add (h'.ds m i l)
  db i l := (h.db i l).add (h'.db i l)
  v R m g i := ((h.v R m g i).add (h'.v R m g i)).congr fun e _ _ => mul_add _ _ _

lemma De.one (i l : Fin 3) {F : Event → ℝ} (h : De Z J m F) : De Z J m fun e => LCC10.one i l (F e) := by
  unfold LCC10.one; split_ifs
  · exact h
  · exact De.zero

namespace Env
variable (E : Env c K S Z)
include E
/-- second slopes, where there is matter -/
lemma d2 {F : Space → ℝ} (hF : ∀ x, Smo F x) {M : Space → ℝ} (hM : Jump Z univ fun e => M (place e)) {R : ℝ} (z : ∀ x, R ≤ ‖x‖ → M x = 0) (i l : Fin 3) (m : ℕ) :
    De Z J m fun e => M (place e) * fderiv ℝ (fderiv ℝ F) (place e) (EuclideanSpace.single i 1) (EuclideanSpace.single l 1) := by
  obtain ⟨B, b⟩ := hM.2 (emb '' Metric.closedBall 0 R) (fun _ _ => trivial) ((isCompact_closedBall _ _).image emb.continuous)
  obtain ⟨B', B0, b'⟩ := Lat.bd (isCompact_closedBall (0 : Space) R) fun x _ => (hF x).2
  have m2 : Measurable fun x : Space => fderiv ℝ (fderiv ℝ F) x (EuclideanSpace.single i 1) (EuclideanSpace.single l 1) :=
    (ContinuousLinearMap.apply ℝ ℝ (EuclideanSpace.single l 1 : Space)).continuous.measurable.comp (measurable_fderiv_apply_const ℝ (fderiv ℝ F) (EuclideanSpace.single i 1))
  refine De.lump (F := fun x => M x * fderiv ℝ (fderiv ℝ F) x (EuclideanSpace.single i 1) (EuclideanSpace.single l 1)) ((E.mjump hM).mul (m2.comp measurable_subtype_coe)) (R := R) (B := |B| * B') (fun x hx => by rw [z x hx, zero_mul]) (fun x _ hx => ?_) m
  have a : ‖M (place (emb x))‖ ≤ B := b (emb x) ⟨x, by simpa using hx.le, rfl⟩
  rw [place_emb] at a
  rw [abs_mul]
  refine mul_le_mul (a.trans (le_abs_self B)) ?_ (abs_nonneg _) (abs_nonneg _)
  have q := (b' x (by simpa using hx.le)).2
  have q1 := (fderiv ℝ (fderiv ℝ F) x (EuclideanSpace.single i 1)).le_opNorm (EuclideanSpace.single l 1)
  have q2 := (fderiv ℝ (fderiv ℝ F) x).le_opNorm (EuclideanSpace.single i 1)
  simp only [PiLp.norm_single, norm_one, mul_one] at q1 q2
  exact q1.trans (q2.trans q)

variable {j : Event → Jt k} (h : Fad Z J j)
include h
lemma tw_De (i l) : De Z J 2 fun e => jtw (j e) i l := (((h.st i l).sub (h.db i l)).sub (h.db l i)).add ((De.one i l (De.sum _ fun m => h.db m m)).cmul _)
lemma dv_De (m) : De Z J 2 fun e => dv (j e) m := De.sum _ fun i => h.ds i i m
lemma sa_De : De Z J 1 fun e => sa S (place e) (j e) := De.sum _ fun i => De.sum _ fun l => (h.s i l).mul ((E.ddir i).mul (E.ddir l))
lemma pz_De : De Z J 2 fun e => pz S (place e) (j e) := by
  have fi := E.dfi (J := J)
  have a := (fi.pow 4).mul (De.sum Finset.univ fun i => (E.ddir i).mul ((h.p i).mono (m' := 2) le_rfl))
  have b := ((E.dload.mul (E.sa_De h)).cmul (1 / 2)).mono (m' := 2) (by norm_num)
  have d := (((E.dload.mul fi).mul h.d).cmul 4).mono (m' := 2) (by norm_num)
  exact (((a.mono (m' := 2) (by norm_num)).add b).sub d).congr fun e _ _ => by unfold pz; rw [inv_pow]; ring
lemma py_De (i) : De Z J 2 fun e => py S (place e) (j e) i := by
  have fi := E.dfi (J := J)
  have a := (fi.pow 4).mul ((h.p i).sub (((E.ddir i).mul (De.sum Finset.univ fun l => ((E.ddir l).mul (h.p l)).mono (m' := 2) (by norm_num))).mono (m' := 2) (by norm_num)))
  exact (a.mono (m' := 2) (by norm_num)).congr fun e _ _ => by unfold py; rw [inv_pow]
lemma q1_De : De Z J 4 fun e => q1 c S (place e) (j e) := by
  have a := (((E.df.pow 7).mul E.dni).cmul (1 / 4 / kpi c)).mul (De.sum (m := 4) Finset.univ fun i => De.sum Finset.univ fun l => (E.tw_De h i l).mul (E.tw_De h i l))
  exact (a.mono (m' := 4) (by norm_num)).congr fun e _ _ => by unfold q1; have := E.n0 (place e); have := kpi_pos c; field_simp
lemma q3_De : De Z J 4 fun e => q3 c (j e) := (De.sum (m := 4) _ fun i => (h.dd i).mul (h.da i)).cmul _
lemma q4_De : De Z J 4 fun e => q4 c S (place e) (j e) := by
  refine De.sum _ fun i => De.sum _ fun l => ?_
  exact ((((E.dsn i).cmul (8 / kpi c)).mul ((h.s i l).mul (h.dd l))).mono (m' := 4) (by norm_num)).add ((((E.dsf l).cmul (8 / kpi c)).mul ((h.s i l).mul (h.da i))).mono (m' := 4) (by norm_num))
lemma ss_De : De Z J 2 fun e => ∑ m, ∑ q, Js (j e) m q * Js (j e) m q := De.sum (m := 2) _ fun i => De.sum _ fun l => (h.s i l).mul (h.s i l)
lemma q5_De : De Z J 4 fun e => q5 c S (place e) (j e) := by
  refine (De.sum _ fun i => De.sum _ fun l => ?_).sub ?_
  · exact ((((E.dsn i).mul (E.dsf l)).cmul (8 / kpi c)).mul (De.sum (m := 2) Finset.univ fun m => (h.s i m).mul (h.s m l))).mono (m' := 4) (by norm_num)
  · exact (((De.sum (m := 4) Finset.univ fun i => (E.dsn i).mul (E.dsf i)).cmul (2 / kpi c)).mul (E.ss_De h)).mono (m' := 4) (by norm_num)
lemma q6_De : De Z J 4 fun e => q6 c S (place e) (j e) := by
  have a := (((E.dn.mul E.df).cmul (1 / kpi c))).mul (De.sum (m := 4) Finset.univ fun m => De.sum Finset.univ fun i => De.sum Finset.univ fun l => (((h.ds m i l).mul (h.ds m i l)).cmul (-(1 / 4))).add (((h.ds m i l).mul (h.ds i m l)).cmul (1 / 2)))
  exact (a.mono (m' := 4) (by norm_num)).congr fun e _ _ => by unfold q6; ring
lemma q7_De : De Z J 4 fun e => q7 c S (place e) (j e) := by
  refine (De.sum _ fun m => ?_).cmul _
  have v := E.dv_De h m
  exact ((((E.dsn m).mul (h.d.mul v)).mono (m' := 4) (by norm_num)).add ((E.dn.mul ((h.dd m).mul v)).mono (m' := 4) (by norm_num))).add (((E.dsf m).mul (h.a.mul v)).mono (m' := 4) (by norm_num)) |>.add ((E.df.mul ((h.da m).mul v)).mono (m' := 4) (by norm_num))
lemma q8_De : De Z J 4 fun e => q8 c S (place e) (j e) := by
  refine (De.sum _ fun m => ?_).cmul _
  have a := (((E.dsn (J := J) m).mul E.df).mono (m' := 2) (by norm_num)).add ((E.dn.mul (E.dsf m)).mono (m' := 2) (by norm_num))
  exact (a.mul (De.sum (m := 3) Finset.univ fun i => De.sum Finset.univ fun l => (((h.s i l).mul (h.ds i m l)).sub ((h.s i l).mul (h.ds m i l))).add ((h.s m i).mul (h.ds l l i)))).mono (by norm_num)
lemma q9_De : De Z J 4 fun e => q9 (j e) := De.sum (m := 4) _ fun i => (h.p i).mul (h.du i)
lemma q10_De : De Z J 4 fun e => q10 c S (place e) (j e) := by
  have W := E.dW (J := J) 4; have L := E.dslope (J := J) 4; have r := E.drise (J := J) 4; have o := E.dsol (J := J) 4; have fi := E.dfi (J := J)
  have z := E.pz_De h; have y := E.py_De h; have s := E.sa_De h; have P := E.dload (J := J)
  have t1 := (((W.mul fi).cmul 5).mul (h.a.mul h.d)).mono (m' := 4) (by norm_num)
  have t2 := (L.mul (h.a.mul z)).mono (m' := 4) (by norm_num)
  have b1 := (E.df.pow 5).mul (t1.add t2)
  have u1 := (((W.mul (fi.pow 2)).cmul 10).mul (h.d.mul h.d)).mono (m' := 4) (by norm_num)
  have u2 := ((W.cmul (1 / 4)).mul (E.ss_De h)).mono (m' := 4) (by norm_num)
  have u3 := ((r.cmul (1 / 2)).mul (z.mul z)).mono (m' := 4) (by norm_num)
  have u4 := (o.mul (De.sum (m := 4) Finset.univ fun i => (y i).mul (y i))).mono (m' := 4) (by norm_num)
  have u5 := (L.mul (De.sum (m := 3) Finset.univ fun i => De.sum Finset.univ fun l => ((E.ddir i).mul ((h.s i l).mul (y l))).mono (by norm_num))).mono (m' := 4) (by norm_num)
  have u6 := ((L.cmul (1 / 2)).mul (s.mul z)).mono (m' := 4) (by norm_num)
  have u7 := ((L.mul fi).mul (h.d.mul z)).mono (m' := 4) (by norm_num)
  have v1 := ((fi.cmul 2).mul (h.d.mul s)).mono (m' := 2) (by norm_num)
  have v2 := ((s.mul s).cmul (3 / 8)).mono (m' := 2) (by norm_num)
  have v3 := (E.ss_De h).cmul (1 / 4)
  have v4 := (((fi.pow 2).cmul 6).mul (h.d.mul h.d)).mono (m' := 2) (by norm_num)
  have u8 := ((L.mul P).mul (((v1.sub v2).add v3).sub v4)).mono (m' := 4) (by norm_num)
  have b2 := ((E.df.pow 5).mul E.dn).mul (((((((u1.sub u2).add u3).add u4).add u5).add u6).add u7).add u8)
  refine ((b1.mono (m' := 4) (by norm_num)).add (b2.mono (m' := 4) (by norm_num))).congr fun e _ _ => ?_
  unfold q10; simp only [div_eq_mul_inv, inv_pow]; ring
lemma mat_De : De Z J 4 (fun e => q2 K S (place e) (j e)) ∧ De Z J 4 fun e => q11 K S (place e) (j e) := by
  obtain ⟨R, hR⟩ := E.home.ends
  have bM : ∀ g x, (K g).M x = (K g).M x * bx R x * bx R x ∧ (K g).m x = (K g).m x * bx R x * bx R x := fun g x => by
    unfold bx; split_ifs with q
    · constructor <;> ring
    · rw [(hR g x (not_lt.1 q)).1, (hR g x (not_lt.1 q)).2]; constructor <;> ring
  have b0 := bx_De (Z := Z) (J := J) R
  have fi := E.dfi (J := J)
  constructor
  · refine De.sum _ fun g => ?_
    have ga : ∀ i, De Z J 1 fun e => bx R (place e) * jga (j e) g i := fun i => ((h.v R 1 g i).add (((b0 0).mul (h.b i)).mono (m' := 1) (by norm_num))).congr fun e _ _ => by unfold jga; ring
    have a := (((E.dM g 4).mul ((E.df.pow 5).mul E.dni)).cmul (1 / 2)).mul (De.sum (m := 2) Finset.univ fun i => (ga i).mul (ga i))
    refine (a.mono (m' := 4) (by norm_num)).congr fun e _ _ => ?_
    have q : ∑ i, bx R (place e) * jga (j e) g i * (bx R (place e) * jga (j e) g i) = bx R (place e) * bx R (place e) * ∑ i, jga (j e) g i * jga (j e) g i := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [q]; conv_lhs => rw [(bM g (place e)).1]
    have := E.n0 (place e); field_simp
  · refine De.sum _ fun g => ?_
    have xs : ∀ i, De Z J 1 fun e => bx R (place e) * Jx (j e) g i := fun i => h.x R 1 g i
    have tws : ∀ {F M : Space → ℝ}, (∀ x, Smo F x) → (∀ x ∉ Z, DifferentiableAt ℝ (fderiv ℝ F) x) → Jump Z univ (fun e => M (place e)) → (∀ x, R ≤ ‖x‖ → M x = 0) → (∀ x, M x = M x * bx R x * bx R x) → De Z J 4 fun e => M (place e) * (twice F (place e) (Jx (j e) g) / 2) := fun {F M} hF hF' hM zM bM => by
      have a := (De.sum (m := 4) Finset.univ fun i => De.sum Finset.univ fun l => ((E.d2 (J := J) hF hM zM i l 4).mul ((xs i).mul (xs l))).mono (m' := 4) (by norm_num)).cmul (1 / 2)
      refine a.congr fun e _ hz => ?_
      rw [twice_sum (hF' _ hz)]; conv_lhs => rw [bM (place e)]
      simp only [Finset.mul_sum, Finset.sum_div]
      exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
    have t1 := tws (F := fun x => S.n x / S.f x) (M := (K g).M) (fun x => (E.home.n.at_rest x).1.div (E.home.f.at_rest x).1 (E.f0 x).ne') (fun x hx => (two_diff E.home hx).1) (E.home.M g) (fun x hx => (hR g x hx).1) fun x => (bM g x).1
    have mf : Jump Z univ fun e => (K g).m (place e) * (K g).f := by
      have := (E.home.m g).clm ((K g).f • ContinuousLinearMap.id ℝ ℝ)
      simpa [mul_comm] using this
    have t2 := tws (F := S.Y) (M := fun x => (K g).m x * (K g).f) (fun x => (E.home.Y.at_rest x).1) (fun x hx => (two_diff E.home hx).2) mf (fun x hx => by rw [(hR g x hx).2, zero_mul]) fun x => by linear_combination (K g).f * (bM g x).2
    have db : ∀ i, De Z J 0 fun e => dbt S (place e) (j e) i := fun i => by
      have f2 := fi.pow 2; have f3 := fi.pow 3
      have a1 := (fi.mul (h.da i)).mono (m' := 0) (by norm_num)
      have a2 := (((E.dsf i).mul f2).mul h.a).mono (m' := 0) (by norm_num)
      have a3 := ((E.dn.mul f2).mul (h.dd i)).mono (m' := 0) (by norm_num)
      have a4 := ((((E.dsn i).mul f2).mono (m' := 0) (by norm_num)).sub ((((E.dn.cmul 2).mul (E.dsf i)).mul f3).mono (m' := 0) (by norm_num))).mul h.d
      exact (((a1.sub a2).sub a3).sub (a4.mono (m' := 0) (by norm_num))).congr fun e _ _ => by unfold dbt; simp only [div_eq_mul_inv, inv_pow]
    have bb : De Z J 0 fun e => bt S (place e) (j e) := ((fi.mul h.a).mono (m' := 0) (by norm_num)).sub (((E.dn.mul (fi.pow 2)).mul h.d).mono (m' := 0) (by norm_num)) |>.congr fun e _ _ => by unfold bt; simp only [div_eq_mul_inv, inv_pow]
    have t3 := ((E.dM g 4).mul (De.sum (m := 1) Finset.univ fun i => (xs i).mul (db i))).mono (m' := 4) (by norm_num)
    have t4 := ((E.dM g 4).mul (fi.mul (h.d.mul bb))).mono (m' := 4) (by norm_num)
    have t5 := (((E.dm g 4).cmul (K g).f).mul (De.sum (m := 1) Finset.univ fun i => ((xs i).mul (h.du i)).mono (m' := 1) (by norm_num))).mono (m' := 4) (by norm_num)
    refine ((((t1.add t3).sub t4).add t2).add t5).congr fun e _ _ => ?_
    have q1 : (K g).M (place e) * ∑ i, bx R (place e) * Jx (j e) g i * dbt S (place e) (j e) i = (K g).M (place e) * ∑ i, Jx (j e) g i * dbt S (place e) (j e) i := by
      unfold bx; split_ifs with q
      · simp only [one_mul]
      · rw [(hR g _ (not_lt.1 q)).1]; ring
    have q2 : (K g).f * (K g).m (place e) * ∑ i, bx R (place e) * Jx (j e) g i * Jdu (j e) i = (K g).f * (K g).m (place e) * ∑ i, Jx (j e) g i * Jdu (j e) i := by
      unfold bx; split_ifs with q
      · simp only [one_mul]
      · rw [(hR g _ (not_lt.1 q)).2]; ring
    rw [q1, q2]; ring
theorem QQ_De : De Z J 4 fun e => QQ c K S (place e) (j e) :=
  ((((E.q1_De h).add (E.mat_De h).1).add (((((E.q3_De h).sub (E.q4_De h)).add (E.q5_De h)).add (E.q6_De h)).sub (E.q7_De h) |>.add (E.q8_De h))).add (E.q9_De h)).sub (E.q10_De h) |>.sub (E.mat_De h).2
omit h in
theorem pol_De {j j' : Event → Jt k} (h : Fad Z J j) (h' : Fad Z J j') : De Z J 4 fun e => pol (QQ c K S (place e)) (j e) (j' e) := ((E.QQ_De (h.add h')).sub (E.QQ_De h)).sub (E.QQ_De h')
end Env
end LCC14
