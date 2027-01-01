import LCC30_Slice
/-! LCC30, T5b and T5c: what the energy of the pulls does when a bit is moved, and when it changes its kind. For every law W. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
variable {ι : Type} [Fintype ι] {L : ℝ} {W : Pt → (ι → Space) → ℝ} {rho chi y : ι → Pt → ℝ} {nu : ι → ℝ} {u w eta beta : Pt → ℝ} {n : ℝ}

/-! ### moving -/
lemma fderiv_move (u : Pt → ℝ) (v x : Pt) : fderiv ℝ (fun z => u (z - v)) x = fderiv ℝ u (x - v) := by
  simp only [sub_eq_add_neg]; rw [fderiv_comp_add_right]
lemma slope_move (u : Pt → ℝ) (v x : Pt) : slope (fun z => u (z - v)) x = slope u (x - v) := by
  ext i; simp only [slope_i]; rw [fderiv_move]
lemma line (x d : Pt) (s : ℝ) : HasDerivAt (fun s : ℝ => x - s • d) (-d) s := by simpa using ((hasDerivAt_id s).smul_const d).const_sub x
lemma line_cont (d : Pt) : Continuous fun z : ℝ × Pt => z.2 - z.1 • d := by fun_prop

/-- the slope of a sum over the box, at any s -/
lemma dint_at {g g' : ℝ → Pt → ℝ} (hg : Continuous (Function.uncurry g)) (hg' : Continuous (Function.uncurry g')) (d : ∀ s x, HasDerivAt (fun s => g s x) (g' s x) s) (s0 : ℝ) :
    HasDerivAt (fun s => ∫ x in box L, g s x) (∫ x in box L, g' s0 x) s0 := by
  have sh : Continuous fun z : ℝ × Pt => (s0 + z.1, z.2) := by fun_prop
  have k := dint (L := L) (g := fun t x => g (s0 + t) x) (g' := fun t x => g' (s0 + t) x) (hg.comp sh) (hg'.comp sh) fun t x => (d (s0 + t) x).comp_const_add s0 t
  simp only [add_zero] at k
  have := HasDerivAt.comp_sub_const s0 s0 (by rw [sub_self]; exact k)
  simpa using this

/-- the sum over the closed box does not see a move -/
lemma move_int (hL : 0 < L) (F : Field L u) (v : Pt) : ∫ x in box L, u (x - v) = ∫ x in box L, u x := by
  have d : ∀ s : ℝ, HasDerivAt (fun s : ℝ => ∫ x in box L, u (x - s • v)) 0 s := fun s => by
    have k := dint_at (L := L) (g := fun t x => u (x - t • v)) (g' := fun t x => fderiv ℝ u (x - t • v) (-v)) (F.c.comp (line_cont v))
      (((F.c1.continuous_fderiv (by simp)).comp (line_cont v)).clm_apply continuous_const) (fun t x => (F.d _).hasFDerivAt.comp_hasDerivAt t (line x v t)) s
    have z := flow' hL (F.move (s • v)) (-v)
    simp only [fderiv_move] at z
    rw [z] at k; exact k
  have c := is_const_of_deriv_eq_zero (fun s => (d s).differentiableAt) (fun s => (d s).deriv) 1 0
  simpa using c

/-! ### second slopes -/
lemma second (F : Field L u) (x a b : Pt) : fderiv ℝ (fun z => fderiv ℝ u z a) x b = fderiv ℝ (fderiv ℝ u) x b a := by
  have h2 : DifferentiableAt ℝ (fderiv ℝ u) x := ((F.smooth.fderiv_right (m := 1) (by simp)).differentiable (by simp)) x
  rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const a x)).fderiv]; simp
lemma second_comm (F : Field L u) (x a b : Pt) : fderiv ℝ (fun z => fderiv ℝ u z a) x b = fderiv ℝ (fun z => fderiv ℝ u z b) x a := by
  rw [second F, second F]; exact (F.smooth.contDiffAt.isSymmSndFDerivAt (by simp)) _ _
/-- the change of the slope along d is the slope of the change along d -/
lemma slope_along (F : Field L u) (d x : Pt) (k : Fin 3) : slope (fun z => fderiv ℝ u z d) x k = fderiv ℝ (fun z => slope u z k) x d := by
  simp only [slope_i]; exact second_comm F x d _
lemma slope_line (F : Field L u) (x d : Pt) (s : ℝ) : HasDerivAt (fun s : ℝ => slope u (x - s • d)) (-slope (fun z => fderiv ℝ u z d) (x - s • d)) s := by
  have p : HasDerivAt (fun s : ℝ => fun k => slope u (x - s • d) k) (fun k => (-slope (fun z => fderiv ℝ u z d) (x - s • d)) k) s := hasDerivAt_pi.2 fun k => by
    have l := ((F.along (Pi.single k 1)).d (x - s • d)).hasFDerivAt.comp_hasDerivAt s (line x d s)
    refine l.congr_deriv ?_
    rw [map_neg, PiLp.neg_apply, slope_along F d]; rfl
  exact ((EuclideanSpace.equiv (Fin 3) ℝ).symm : (Fin 3 → ℝ) →L[ℝ] Space).hasFDerivAt.comp_hasDerivAt s p

lemma inner_sum (p q : Space) : ⟪p, q⟫ = ∑ i, p i * q i := by simp [PiLp.inner_apply, mul_comm]
lemma pair_field (F : Field L u) (G : Field L w) : Field L fun x => ⟪slope u x, slope w x⟫ := by
  have e : (fun x => ⟪slope u x, slope w x⟫) = fun x => ∑ i : Fin 3, fderiv ℝ u x (Pi.single i 1) * fderiv ℝ w x (Pi.single i 1) := by funext x; rw [inner_sum]; rfl
  rw [e]
  exact ⟨ContDiff.sum fun i _ => ((F.along _).mul (G.along _)).smooth, fun x j => Finset.sum_congr rfl fun i _ => ((F.along _).mul (G.along _)).glued x j⟩
/-- by parts -/
lemma parts (hL : 0 < L) (F : Field L u) (G : Field L w) (d : Pt) : ∫ x in box L, ⟪slope (fun z => fderiv ℝ u z d) x, slope w x⟫ = -∫ x in box L, ⟪slope u x, slope (fun z => fderiv ℝ w z d) x⟫ := by
  have z := flow' hL (pair_field F G) d
  have e : ∀ x, fderiv ℝ (fun x => ⟪slope u x, slope w x⟫) x d = ⟪slope (fun z => fderiv ℝ u z d) x, slope w x⟫ + ⟪slope u x, slope (fun z => fderiv ℝ w z d) x⟫ := fun x => by
    have q : (fun x => ⟪slope u x, slope w x⟫) = fun x => ∑ i : Fin 3, slope u x i * slope w x i := by funext x; rw [inner_sum]
    have du : ∀ i : Fin 3, DifferentiableAt ℝ (fun z => slope u z i) x := fun i => (F.along (Pi.single i 1)).d x
    have dw : ∀ i : Fin 3, DifferentiableAt ℝ (fun z => slope w z i) x := fun i => (G.along (Pi.single i 1)).d x
    rw [q, fderiv_fun_sum (A := fun i z => slope u z i * slope w z i) fun i _ => (du i).mul (dw i), sum_apply, inner_sum, inner_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [fderiv_fun_mul (du i) (dw i), slope_along F, slope_along G]
    simp only [add_apply, FunLike.coe_smul, Pi.smul_apply, smul_eq_mul]; ring
  simp only [e] at z
  rw [int_add (pair_field (F.along d) G).c (pair_field F (G.along d)).c] at z; linarith

/-! ### charges with pulls of their own -/
/-- the charge e has the pull of b -/
structure Src (L : ℝ) (e b : Pt → ℝ) (n : ℝ) : Prop where
  ec : Continuous e
  bf : Field L b
  eq : ∀ f, Field L f → ∫ x in box L, (⟪slope b x, slope f x⟫ + n * f x - e x * f x) = 0
lemma Bit.src (B : Bit L eta beta n) : Src L eta beta n := ⟨B.lump.c, B.pull, B.source⟩
lemma Src.nil (L : ℝ) : Src L (fun _ => 0) (fun _ => 0) 0 := ⟨continuous_const, Field.const 0, fun f _ => by simp [slope_const]⟩
lemma Src.ok {e b : Pt → ℝ} (S : Src L e b n) {f : Pt → ℝ} (hf : Field L f) : Continuous fun x => ⟪slope b x, slope f x⟫ + n * f x - e x * f x :=
  ((S.bf.sc.inner hf.sc).add (continuous_const.mul hf.c)).sub (S.ec.mul hf.c)
lemma Src.comb {e b e' b' : Pt → ℝ} {n' : ℝ} (S : Src L e b n) (S' : Src L e' b' n') (r r' : ℝ) : Src L (fun x => r * e x + r' * e' x) (fun x => r * b x + r' * b' x) (r * n + r' * n') :=
  ⟨(continuous_const.mul S.ec).add (continuous_const.mul S'.ec), (S.bf.cmul r).add (S'.bf.cmul r'), fun f hf => by
    have c1 : Continuous fun x => r * (⟪slope b x, slope f x⟫ + n * f x - e x * f x) := continuous_const.mul (S.ok hf)
    have c2 : Continuous fun x => r' * (⟪slope b' x, slope f x⟫ + n' * f x - e' x * f x) := continuous_const.mul (S'.ok hf)
    have z := int_add (L := L) c1 c2
    rw [integral_const_mul, integral_const_mul, S.eq f hf, S'.eq f hf, mul_zero, mul_zero, add_zero] at z
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    beta_reduce
    rw [slope_add ((S.bf.cmul r).d x) ((S'.bf.cmul r').d x), slope_cmul r (S.bf.d x), slope_cmul r' (S'.bf.d x), inner_add_left, real_inner_smul_left, real_inner_smul_left]; ring⟩
lemma Src.move (hL : 0 < L) (B : Bit L eta beta n) (v : Pt) : Src L (fun x => eta (x - v)) (fun x => beta (x - v)) n :=
  ⟨(B.lump.move v).c, B.pull.move v, fun f hf => by
    have g : Field L fun x => ⟪slope beta x, slope (fun z => f (z - -v)) x⟫ + n * f (x - -v) - eta x * f (x - -v) := ((pair_field B.pull (hf.move (-v))).add ((hf.move (-v)).cmul n)).sub (B.lump.mul (hf.move (-v)))
    have z := move_int hL g v
    rw [B.source _ (hf.move (-v))] at z
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    beta_reduce
    rw [slope_move, slope_move, show x - v - -v = x by abel]⟩

lemma weak_flat (rho : ι → Pt → ℝ) (P : ι → Pt → Space) (nu : ι → ℝ) (F : ι → Pt → ℝ) (x : Pt) : weak flat rho P nu F x = ∑ i, (⟪P i x, slope (F i) x⟫ + nu i * F i x - rho i x * F i x) := by
  simp only [weak, flat_root, flat_dot, one_mul]
/-- charges added, pulls added -/
lemma add_src (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (S : ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak flat rho (fun i => slope (chi i)) nu F x = 0)
    {e b : ι → Pt → ℝ} {m : ι → ℝ} (T : ∀ i, Src L (e i) (b i) (m i)) :
    ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak flat (fun i x => rho i x + e i x) (fun i => slope fun x => chi i x + b i x) (fun i => nu i + m i) F x = 0 := fun F hF => by
  have c2 : Continuous fun x => ∑ i, (⟪slope (b i) x, slope (F i) x⟫ + m i * F i x - e i x * F i x) := continuous_finsetSum _ fun i _ => (T i).ok (hF i)
  have z := int_add (L := L) (weak_cont (nu := nu) (flat_shape L) hr (fun i => (hc i).sc) hF) c2
  rw [S F hF, int_sum Finset.univ (g := fun i x => ⟪slope (b i) x, slope (F i) x⟫ + m i * F i x - e i x * F i x) fun i => (T i).ok (hF i), Finset.sum_eq_zero fun i _ => (T i).eq (F i) (hF i), add_zero] at z
  rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
  beta_reduce
  rw [weak_flat, weak_flat, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [slope_add ((hc i).d x) ((T i).bf.d x), inner_add_left]; ring

/-- the equation for the pushes on a flat slice with an even clock -/
lemma flatC (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hy : ∀ i, Field L (y i)) (C : StillC L flat alike W rho chi y nu) (f : ι → Pt → ℝ) (hf : ∀ i, Field L (f i)) :
    ∫ x in box L, fderiv ℝ (W x) (fun i => slope (chi i) x) (fun i => slope (f i) x) = ∑ i, ∫ x in box L, ⟪slope (f i) x, slope (y i) x⟫ := by
  have a := (stillC_iff (flat_shape L) (alike_rate L) hW hr hc hy).1 C f hf
  simp only [flat_root, flat_dot, one_mul, alike] at a
  have c1 : ∀ i, Continuous fun x => ⟪slope (f i) x, slope (y i) x⟫ := fun i => (hf i).sc.inner (hy i).sc
  have c2 : Continuous fun x => fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (f i) x := (hW.slope.comp (continuous_id.prodMk (continuous_pi fun i => (hc i).sc))).clm_apply (continuous_pi fun i => (hf i).sc)
  rw [int_sub (continuous_finsetSum _ fun i _ => c1 i) c2, int_sum Finset.univ c1] at a
  linarith

/-- the energy of a whole family of answers -/
lemma family (hL : 0 < L) (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hy : ∀ i, Field L (y i)) (S : StillY L flat alike W rho chi y nu)
    {e b : ι → Pt → ℝ} {m : ι → ℝ} (T : ∀ i, Src L (e i) (b i) (m i)) {chi' : ι → Pt → ℝ} {nu' : ι → ℝ} (hc' : ∀ i, Field L (chi' i)) (S' : StillY L flat alike W (fun i x => rho i x + e i x) chi' y nu') :
    energy L alike W chi' = ∫ x in box L, W x fun i => slope (chi i) x + slope (b i) x := by
  have H := flat_shape L; have hN := alike_rate L
  have hr' : ∀ i, Continuous fun x => rho i x + e i x := fun i => (hr i).add (T i).ec
  have a := add_src hr hc ((stillY_iff H hN hW hr hc hy).1 S) T
  have k := (pulls_fixed hL H hr' (fun i => (hc i).add (T i).bf) hc' a ((stillY_iff H hN hW hr' hc' hy).1 S')).2
  unfold energy
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  simp only [alike, one_mul, k]
  congr 1; funext i; exact slope_add ((hc i).d x) ((T i).bf.d x)

theorem t5c : T5c := by
  intro ι _ _ L n W rho chi y nu j k eta beta chiS nuS hL hr hW F S C M B hS
  have hc := fun i => (F i).1; have hy := fun i => (F i).2
  let b : ι → Pt → ℝ := fun l x => (if l = k then beta x else 0) - if l = j then beta x else 0
  have T1 : ∀ (l i : ι), Src L (fun x => if l = i then eta x else 0) (fun x => if l = i then beta x else 0) (if l = i then n else 0) := fun l i => by
    by_cases h : l = i
    · simp only [h, ite_true]; exact B.src
    · simp only [h, ite_false]; exact Src.nil L
  have Tb : ∀ l, Field L (b l) := fun l => (T1 l k).bf.sub (T1 l j).bf
  have T : ∀ (s : ℝ) l, Src L (fun x => s * ((if l = k then eta x else 0) - if l = j then eta x else 0)) (fun x => s * b l x) (s * (if l = k then n else 0) + -s * if l = j then n else 0) := fun s l => by
    have := (T1 l k).comb (T1 l j) s (-s)
    convert this using 1 <;> funext x <;> (try simp only [b]) <;> ring
  have e : (fun s => energy L alike W (chiS s)) = fun s => ∫ x in box L, 1 * W x fun l => slope (chi l) x + s • slope (b l) x := by
    funext s
    rw [family hL hW hr hc hy S (T s) (hS s).1 (hS s).2]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [one_mul]; congr 1; funext l; rw [slope_cmul s ((Tb l).d x)]
  rw [e]
  refine (W_slope (g := fun _ => 1) hW continuous_const (fun i => (hc i).sc) fun i => (Tb i).sc).congr_deriv ?_
  simp only [one_mul]
  rw [flatC hW hr hc hy C b Tb]
  have m : ∀ i, ∫ x in box L, y i x = 0 := fun i => by
    have := stillN_mean (flat_shape L) (alike_rate L) hW hr hc hy M i; simpa [flat_root, alike] using this
  have q : ∀ i, ∫ x in box L, ⟪slope beta x, slope (y i) x⟫ = ∫ x in box L, eta x * y i x := fun i => by
    have a := B.source (y i) (hy i)
    have c1 : Continuous fun x => ⟪slope beta x, slope (y i) x⟫ := B.pull.sc.inner (hy i).sc
    have c2 : Continuous fun x => n * y i x := continuous_const.mul (hy i).c
    have c3 : Continuous fun x => eta x * y i x := B.lump.c.mul (hy i).c
    have c4 : Continuous fun x => ⟪slope beta x, slope (y i) x⟫ + n * y i x := c1.add c2
    rw [int_sub c4 c3, int_add c1 c2, integral_const_mul, m i] at a; linarith
  have sl : ∀ l x, slope (b l) x = (if l = k then slope beta x else 0) - if l = j then slope beta x else 0 := fun l x => by
    rw [slope_sub ((T1 l k).bf.d x) ((T1 l j).bf.d x)]; congr 1 <;> split_ifs <;> simp [slope_const]
  have c4 : ∀ l i, Continuous fun x => if l = i then ⟪slope beta x, slope (y l) x⟫ else 0 := fun l i => by
    split_ifs
    · exact B.pull.sc.inner (hy l).sc
    · exact continuous_const
  have r : ∀ l, ∫ x in box L, ⟪slope (b l) x, slope (y l) x⟫ = (if l = k then ∫ x in box L, eta x * y k x else 0) - if l = j then ∫ x in box L, eta x * y j x else 0 := fun l => by
    have z := int_sub (L := L) (c4 l k) (c4 l j)
    have p : ∀ x, ⟪slope (b l) x, slope (y l) x⟫ = (if l = k then ⟪slope beta x, slope (y l) x⟫ else 0) - if l = j then ⟪slope beta x, slope (y l) x⟫ else 0 := fun x => by
      rw [sl, inner_sub_left]; split_ifs <;> simp
    simp only [p]; rw [z]
    congr 1
    · by_cases h : l = k
      · simp only [h, ite_true]; exact q k
      · simp [h]
    · by_cases h : l = j
      · simp only [h, ite_true]; exact q j
      · simp [h]
  simp only [r]
  rw [Finset.sum_sub_distrib, Finset.sum_ite_eq' Finset.univ k, Finset.sum_ite_eq' Finset.univ j]
  simp only [Finset.mem_univ, ite_true]
  have c5 : ∀ i, Continuous fun x => eta x * y i x := fun i => B.lump.c.mul (hy i).c
  rw [← int_sub (c5 k) (c5 j)]
  refine integral_congr_ae (ae_of_all _ fun x => ?_); ring

theorem t5b : T5b := by
  intro ι _ _ L m n W rho chi y nu i eta beta d chiS nuS hL hr hW F S C B hS
  have hc := fun i => (F i).1; have hy := fun i => (F i).2
  have H := flat_shape L
  -- the lump moved, less the lump where it was
  have T0 : ∀ s : ℝ, Src L (fun x => m * eta (x - s • d) + -m * eta x) (fun x => m * beta (x - s • d) + -m * beta x) (m * n + -m * n) := fun s => (Src.move hL B (s • d)).comb B.src m (-m)
  let b : ℝ → ι → Pt → ℝ := fun s j x => if j = i then m * beta (x - s • d) + -m * beta x else 0
  have T : ∀ (s : ℝ) j, Src L (fun x => if j = i then m * (eta (x - s • d) - eta x) else 0) (b s j) (if j = i then m * n + -m * n else 0) := fun s j => by
    by_cases h : j = i
    · simp only [b, h, ite_true]; convert T0 s using 2; ring
    · simp only [b, h, ite_false]; exact Src.nil L
  have sl : ∀ s j x, slope (b s j) x = if j = i then m • slope beta (x - s • d) + -m • slope beta x else 0 := fun s j x => by
    by_cases h : j = i
    · simp only [b, h, ite_true]
      rw [slope_add (((B.pull.move (s • d)).cmul m).d x) ((B.pull.cmul (-m)).d x), slope_cmul m ((B.pull.move (s • d)).d x), slope_cmul (-m) (B.pull.d x), slope_move]
    · simp only [b, h, ite_false]; exact slope_const 0
  have e : (fun s => energy L alike W (chiS s)) = fun s => ∫ x in box L, W x fun j => slope (chi j) x + if j = i then m • slope beta (x - s • d) + -m • slope beta x else 0 := by
    funext s
    rw [family hL hW hr hc hy S (T s) (hS s).1 (hS s).2]
    simp only [sl]
  rw [e]
  have cp : Continuous fun z : ℝ × Pt => fun j => slope (chi j) z.2 + if j = i then m • slope beta (z.2 - z.1 • d) + -m • slope beta z.2 else 0 := continuous_pi fun j => by
    refine ((hc j).sc.comp continuous_snd).add ?_
    split_ifs
    · exact ((B.pull.sc.comp (line_cont d)).const_smul m).add ((B.pull.sc.comp continuous_snd).const_smul (-m))
    · exact continuous_const
  have cq : Continuous fun z : ℝ × Pt => fun j => if j = i then -m • slope (fun z => fderiv ℝ beta z d) (z.2 - z.1 • d) else 0 := continuous_pi fun j => by
    split_ifs
    · exact ((B.pull.along d).sc.comp (line_cont d)).const_smul (-m)
    · exact continuous_const
  have k := dint (L := L) (g := fun s x => W x fun j => slope (chi j) x + if j = i then m • slope beta (x - s • d) + -m • slope beta x else 0)
    (g' := fun s x => fderiv ℝ (W x) (fun j => slope (chi j) x + if j = i then m • slope beta (x - s • d) + -m • slope beta x else 0) fun j => if j = i then -m • slope (fun z => fderiv ℝ beta z d) (x - s • d) else 0)
    (hW.cont.comp (continuous_snd.prodMk cp)) ((hW.slope.comp (continuous_snd.prodMk cp)).clm_apply cq) fun s x => by
      refine ((hW.once x) _).hasFDerivAt.comp_hasDerivAt s (hasDerivAt_pi.2 fun j => ?_)
      by_cases h : j = i
      · simp only [h, ite_true]
        exact ((((slope_line B.pull x d s).const_smul m).add_const _).const_add _).congr_deriv (by rw [smul_neg, neg_smul])
      · simp only [h, ite_false]; exact hasDerivAt_const _ _
  refine k.congr_deriv ?_
  let f : ι → Pt → ℝ := fun j x => if j = i then -m * fderiv ℝ beta x d else 0
  have hf : ∀ j, Field L (f j) := fun j => by
    by_cases h : j = i
    · simp only [f, h, ite_true]; exact (B.pull.along d).cmul (-m)
    · simp only [f, h, ite_false]; exact Field.const 0
  have sf : ∀ j x, slope (f j) x = if j = i then -m • slope (fun z => fderiv ℝ beta z d) x else 0 := fun j x => by
    by_cases h : j = i
    · simp only [f, h, ite_true]; exact slope_cmul (-m) ((B.pull.along d).d x)
    · simp only [f, h, ite_false]; exact slope_const 0
  have a := flatC hW hr hc hy C f hf
  simp only [sf] at a
  have g0 : ∀ x, (fun j => slope (chi j) x + if j = i then m • slope beta (x - (0 : ℝ) • d) + -m • slope beta x else 0) = fun j => slope (chi j) x := fun x => by
    funext j; split_ifs <;> simp
  have g1 : ∀ x : Pt, x - (0 : ℝ) • d = x := fun x => by simp
  simp only [g0]; simp only [g1]
  rw [a, Finset.sum_eq_single i (fun j _ h => by simp [h]) (by simp)]
  simp only [ite_true, real_inner_smul_left]
  rw [integral_const_mul, parts hL B.pull (hy i) d]
  have q := B.source _ ((hy i).along d)
  have c1 : Continuous fun x => ⟪slope beta x, slope (fun z => fderiv ℝ (y i) z d) x⟫ := (pair_field B.pull ((hy i).along d)).c
  have c2 : Continuous fun x => n * fderiv ℝ (y i) x d := continuous_const.mul ((hy i).along d).c
  have c3 : Continuous fun x => eta x * fderiv ℝ (y i) x d := B.lump.c.mul ((hy i).along d).c
  have c4 : Continuous fun x => ⟪slope beta x, slope (fun z => fderiv ℝ (y i) z d) x⟫ + n * fderiv ℝ (y i) x d := c1.add c2
  rw [int_sub c4 c3, int_add c1 c2, integral_const_mul, flow' hL (hy i) d] at q
  simp only [← slope_v]
  have : ∫ x in box L, ⟪slope beta x, slope (fun z => fderiv ℝ (y i) z d) x⟫ = ∫ x in box L, eta x * fderiv ℝ (y i) x d := by linarith
  rw [this]; ring
end LCC30
