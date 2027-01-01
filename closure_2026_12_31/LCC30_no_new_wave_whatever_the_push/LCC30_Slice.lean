import LCC30_Tools
/-! LCC30, T1 to T3: on a closed slice the pulls are fixed by the charges, and the pushes by the clock's rate and the law, whatever the law and however many kinds. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
variable {ι : Type} [Fintype ι] {L : ℝ} {h : Pt → Tab} {N N' : Pt → ℝ} {W W' : Pt → (ι → Space) → ℝ} {rho chi chi' y y' : ι → Pt → ℝ} {nu nu' : ι → ℝ} {P P' : ι → Pt → Space}

/-- what the charges, the pulls P and the fields Y = N y put into the action: neither N nor W is in it -/
noncomputable def weak (h : Pt → Tab) (rho : ι → Pt → ℝ) (P : ι → Pt → Space) (nu : ι → ℝ) (Y : ι → Pt → ℝ) (x : Pt) : ℝ :=
  ∑ i, (root h x * dot h x (P i x) (slope (Y i) x) + root h x * nu i * Y i x - rho i x * Y i x)

/-- N (D y + y D ln N) = D (N y): the action by Y -/
lemma dens_eq (hN : Rate L N) (hy : ∀ i, Field L (y i)) (x : Pt) : dens h N W rho P y nu x = weak h rho P nu (fun i z => N z * y i z) x - root h x * N x * W x fun i => P i x := by
  have n := (hN.pos x).ne'
  have e : ∀ i, slope (fun z => N z * y i z) x = N x • (slope (y i) x + y i x • slope (fun z => Real.log (N z)) x) := fun i => by
    have l : slope (fun z => Real.log (N z)) x = (N x)⁻¹ • slope N x := by
      ext j; simp only [slope_i, PiLp.smul_apply]; rw [(((hN.field.d x).hasFDerivAt).log n).fderiv]; rfl
    rw [slope_mul (hN.field.d x) ((hy i).d x), l, smul_add, smul_smul, smul_smul]; congr 2; field_simp
  have s : ∑ i, rho i x * (N x * y i x) = ∑ i, rho i x * (fun z => N z * y i z) x := rfl
  unfold dens weak
  simp only [e, dot_smul_r]
  rw [mul_sub, Finset.mul_sum, Finset.sum_sub_distrib]
  have a : ∑ i, N x * root h x * (dot h x (P i x) (slope (y i) x + y i x • slope (fun z => Real.log (N z)) x) + nu i * y i x)
      = ∑ i, (root h x * (N x * dot h x (P i x) (slope (y i) x + y i x • slope (fun z => Real.log (N z)) x)) + root h x * nu i * (N x * y i x)) := Finset.sum_congr rfl fun i _ => by ring
  rw [a]; ring

lemma weak_cont (H : Shape L h) (hr : ∀ i, Continuous (rho i)) (hP : ∀ i, Continuous (P i)) {Y : ι → Pt → ℝ} (hY : ∀ i, Field L (Y i)) : Continuous (weak h rho P nu Y) :=
  continuous_finsetSum _ fun i _ => (((root_cont H).mul (dot_cont H (hP i) (hY i).sc)).add (((root_cont H).mul continuous_const).mul (hY i).c)).sub ((hr i).mul (hY i).c)
lemma weak_add (x : Pt) (s : ℝ) {Y F : ι → Pt → ℝ} (hY : ∀ i, Field L (Y i)) (hF : ∀ i, Field L (F i)) :
    weak h rho P nu (fun i z => Y i z + s * F i z) x = weak h rho P nu Y x + s * weak h rho P nu F x := by
  unfold weak
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [slope_add ((hY i).d x) (((hF i).cmul s).d x), slope_cmul s ((hF i).d x), dot_add_r, dot_smul_r]; ring

/-- the action in parts -/
lemma act_eq (H : Shape L h) (hN : Rate L N) (hr : ∀ i, Continuous (rho i)) (hP : ∀ i, Continuous (P i)) (hW : Continuous fun x => W x fun i => P i x) (hy : ∀ i, Field L (y i)) :
    ∫ x in box L, dens h N W rho P y nu x = (∫ x in box L, weak h rho P nu (fun i z => N z * y i z) x) - ∫ x in box L, root h x * N x * W x fun i => P i x := by
  simp only [dens_eq hN hy]
  exact int_sub (weak_cont H hr hP fun i => hN.field.mul (hy i)) (((root_cont H).mul hN.field.c).mul hW)

/-- THE EQUATION FOR THE PULLS: no clock's rate, no law and no push in it -/
lemma still_iff (H : Shape L h) (hN : Rate L N) (hr : ∀ i, Continuous (rho i)) (hP : ∀ i, Continuous (P i)) (hW : Continuous fun x => W x fun i => P i x) (hy : ∀ i, Field L (y i)) :
    (∀ f : ι → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => ∫ x in box L, dens h N W rho P (plus y f s) nu x) 0 0) ↔ ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak h rho P nu F x = 0 := by
  have key : ∀ f : ι → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => ∫ x in box L, dens h N W rho P (plus y f s) nu x) (∫ x in box L, weak h rho P nu (fun i z => N z * f i z) x) 0 := fun f hf => by
    have e : (fun s => ∫ x in box L, dens h N W rho P (plus y f s) nu x) = fun s => ((∫ x in box L, weak h rho P nu (fun i z => N z * y i z) x) + s * ∫ x in box L, weak h rho P nu (fun i z => N z * f i z) x) - ∫ x in box L, root h x * N x * W x fun i => P i x := by
      funext s
      have hp : ∀ i, Field L (plus y f s i) := fun i => (hy i).add ((hf i).cmul s)
      have c2 : Continuous fun x => s * weak h rho P nu (fun i z => N z * f i z) x := continuous_const.mul (weak_cont H hr hP fun i => hN.field.mul (hf i))
      rw [act_eq H hN hr hP hW hp]
      have q : (fun (i : ι) (z : Pt) => N z * plus y f s i z) = fun i z => N z * y i z + s * (N z * f i z) := by funext i z; simp only [plus]; ring
      rw [q]; simp only [weak_add (L := L) _ s (fun i => hN.field.mul (hy i)) fun i => hN.field.mul (hf i)]
      rw [int_add (weak_cont H hr hP fun i => hN.field.mul (hy i)) c2, integral_const_mul]
    rw [e]
    exact ((((hasDerivAt_id (0 : ℝ)).mul_const _).const_add _).sub_const _).congr_deriv (by simp)
  refine ⟨fun S F hF => ?_, fun S f hf => ?_⟩
  · have a := (S _ fun i => (hF i).over hN).unique (key _ fun i => (hF i).over hN)
    have q : (fun (i : ι) (z : Pt) => N z * (F i z / N z)) = F := by funext i z; have := (hN.pos z).ne'; field_simp
    rw [q] at a; exact a.symm
  · have := key f hf; rwa [S _ fun i => hN.field.mul (hf i)] at this

omit [Fintype ι] in
lemma W_cont (hW : Local W) {p : ι → Pt → Space} (hp : ∀ i, Continuous (p i)) : Continuous fun x => W x fun i => p i x :=
  hW.cont.comp (continuous_id.prodMk (continuous_pi hp))
/-- ... and for potentials -/
lemma stillY_iff (H : Shape L h) (hN : Rate L N) (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hy : ∀ i, Field L (y i)) :
    StillY L h N W rho chi y nu ↔ ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak h rho (fun i => slope (chi i)) nu F x = 0 :=
  still_iff H hN hr (fun i => (hc i).sc) (W_cont hW fun i => (hc i).sc) hy

lemma vol_pos (hL : 0 < L) (H : Shape L h) : 0 < ∫ x in box L, root h x := by
  refine lt_of_le_of_ne (setIntegral_nonneg (box_meas L) fun x _ => (root_pos H x).le) fun z => ?_
  have := box_zero hL (root_cont H) (fun x => (root_pos H x).le) z.symm 0 ⟨le_rfl, fun _ => hL.le⟩
  exact (root_pos H 0).ne' this

/-- the numbers nu are the means -/
lemma mean (H : Shape L h) (hr : ∀ i, Continuous (rho i)) (_hP : ∀ i, Continuous (P i)) (S : ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak h rho P nu F x = 0) (i : ι) :
    nu i * ∫ x in box L, root h x = ∫ x in box L, rho i x := by
  classical
  have a := S (fun j _ => if j = i then 1 else 0) fun j => Field.const _
  have q : ∀ x, weak h rho P nu (fun j _ => if j = i then 1 else 0) x = nu i * root h x - rho i x := fun x => by
    unfold weak
    rw [Finset.sum_eq_single i (fun j _ hj => by simp [hj, slope_const, dot_zero_r]) (by simp)]
    simp only [ite_true, slope_const, dot_zero_r]; ring
  simp only [q] at a
  have c : Continuous fun x => nu i * root h x := continuous_const.mul (root_cont H)
  rw [int_sub c (hr i), integral_const_mul] at a; linarith

/-- a slope that nothing feels is no slope -/
lemma no_slope (hL : 0 < L) (H : Shape L h) {U : ι → Pt → ℝ} (hU : ∀ i, Field L (U i)) (z : ∫ x in box L, ∑ i, root h x * dot h x (slope (U i) x) (slope (U i) x) = 0) : ∀ i x, slope (U i) x = 0 := fun i => by
  have c : Continuous fun x => ∑ i, root h x * dot h x (slope (U i) x) (slope (U i) x) := continuous_finsetSum _ fun i _ => (root_cont H).mul (dot_cont H (hU i).sc (hU i).sc)
  have p : ∀ x, ∀ i ∈ Finset.univ, 0 ≤ root h x * dot h x (slope (U i) x) (slope (U i) x) := fun x i _ => mul_nonneg (root_pos H x).le (dot_nn H x _)
  have k := box_zero hL c (fun x => Finset.sum_nonneg (p x)) z
  refine (slope_glued (hU i).glued).all hL (p := fun v => v = 0) fun x hx => ?_
  have := (Finset.sum_eq_zero_iff_of_nonneg (p x)).1 (k x hx) i (Finset.mem_univ i)
  by_contra hne
  exact (mul_pos (root_pos H x) (dot_pos H x hne)).ne' this

/-- ONE ANSWER for the pulls -/
lemma pulls_fixed (hL : 0 < L) (H : Shape L h) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hc' : ∀ i, Field L (chi' i))
    (S : ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak h rho (fun i => slope (chi i)) nu F x = 0) (S' : ∀ F : ι → Pt → ℝ, (∀ i, Field L (F i)) → ∫ x in box L, weak h rho (fun i => slope (chi' i)) nu' F x = 0) :
    nu' = nu ∧ ∀ i x, slope (chi' i) x = slope (chi i) x := by
  have n : nu' = nu := funext fun i => mul_right_cancel₀ (vol_pos hL H).ne' ((mean H hr (fun i => (hc' i).sc) S' i).trans (mean H hr (fun i => (hc i).sc) S i).symm)
  subst n
  refine ⟨rfl, fun i x => ?_⟩
  have hU : ∀ i, Field L fun z => chi' i z - chi i z := fun i => (hc' i).sub (hc i)
  have d : ∀ i x, slope (fun z => chi' i z - chi i z) x = slope (chi' i) x - slope (chi i) x := fun i x => slope_sub ((hc' i).d x) ((hc i).d x)
  have a := S' _ hU
  have b := S _ hU
  have z := int_sub (L := L) (weak_cont (nu := nu') H hr (fun i => (hc' i).sc) hU) (weak_cont (nu := nu') H hr (fun i => (hc i).sc) hU)
  rw [a, b, sub_zero] at z
  have k := no_slope hL H hU (by
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [weak]; rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [d, dot_sub_l]; ring) i x
  rw [d] at k; exact sub_eq_zero.1 k

theorem t1 : T1 := by
  intro ι _ L h rho N N' W W' chi chi' y y' nu nu' hL H hr hN hN' hW hW' F S
  have hc := fun i => (F i).1; have hc' := fun i => (F i).2.1; have hy := fun i => (F i).2.2.1; have hy' := fun i => (F i).2.2.2
  have a := (stillY_iff H hN hW hr hc hy).1 S
  refine ⟨mean H hr (fun i => (hc i).sc) a, (stillY_iff H hN' hW' hr hc hy').2 a, fun S' => ?_⟩
  exact pulls_fixed hL H hr hc hc' a ((stillY_iff H hN' hW' hr hc' hy').1 S')

theorem t2 : T2 := by
  intro ι _ L h rho N N' W chi y y' y'' nu hL H hr hN hN' hW F S
  have hc := fun i => (F i).1; have hy := fun i => (F i).2.1; have hy' := fun i => (F i).2.2.1; have hy'' := fun i => (F i).2.2.2
  have a := (stillY_iff H hN hW hr hc hy).1 S
  have cW := W_cont hW fun i => (hc i).sc
  have out : ∀ (M : Pt → ℝ) (v : ι → Pt → ℝ), Rate L M → (∀ i, Field L (v i)) → act L h M W rho chi v nu = -∫ x in box L, root h x * M x * W x (fun i => slope (chi i) x) := fun M v hM hv => by
    unfold act; rw [act_eq H hM hr (fun i => (hc i).sc) cW hv, a _ fun i => hM.field.mul (hv i), zero_sub]
  refine ⟨out N y hN hy, ?_⟩
  have hs : Rate L fun x => N x + N' x := ⟨(hN.field.add hN'.field).smooth, (hN.field.add hN'.field).glued, fun x => add_pos (hN.pos x) (hN'.pos x)⟩
  have c1 : Continuous fun x => root h x * N x * W x fun i => slope (chi i) x := ((root_cont H).mul hN.field.c).mul cW
  have c2 : Continuous fun x => root h x * N' x * W x fun i => slope (chi i) x := ((root_cont H).mul hN'.field.c).mul cW
  rw [out _ _ hs hy'', out N y hN hy, out N' y' hN' hy', ← neg_add, ← int_add c1 c2]
  congr 1; refine integral_congr_ae (ae_of_all _ fun x => ?_); ring

/-! ### the pushes -/
/-- how the law's part changes with the potentials -/
lemma W_slope (hW : Local W) {g : Pt → ℝ} (hg : Continuous g) {p q : ι → Pt → Space} (hp : ∀ i, Continuous (p i)) (hq : ∀ i, Continuous (q i)) :
    HasDerivAt (fun s : ℝ => ∫ x in box L, g x * W x fun i => p i x + s • q i x) (∫ x in box L, g x * fderiv ℝ (W x) (fun i => p i x) fun i => q i x) 0 := by
  have cp : Continuous fun x => fun i => p i x := continuous_pi hp
  have cq : Continuous fun x => fun i => q i x := continuous_pi hq
  have c2 : Continuous fun z : ℝ × Pt => (z.2, fun i => p i z.2 + z.1 • q i z.2) := continuous_snd.prodMk ((cp.comp continuous_snd).add (continuous_fst.smul (cq.comp continuous_snd)))
  have k := dint (L := L) (g := fun s x => g x * W x fun i => p i x + s • q i x) (g' := fun s x => g x * fderiv ℝ (W x) (fun i => p i x + s • q i x) fun i => q i x)
    ((hg.comp continuous_snd).mul (hW.cont.comp c2)) ((hg.comp continuous_snd).mul ((hW.slope.comp c2).clm_apply (cq.comp continuous_snd))) fun s x => by
      have l : HasDerivAt (fun s : ℝ => fun i => p i x + s • q i x) (fun i => q i x) s := hasDerivAt_pi.2 fun i => by simpa using ((hasDerivAt_id s).smul_const (q i x)).const_add (p i x)
      exact (((hW.once x) _).hasFDerivAt.comp_hasDerivAt s l).const_mul (g x)
  simpa using k

/-- THE EQUATION FOR THE PUSHES -/
lemma stillC_iff (H : Shape L h) (hN : Rate L N) (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hy : ∀ i, Field L (y i)) :
    StillC L h N W rho chi y nu ↔ ∀ f : ι → Pt → ℝ, (∀ i, Field L (f i)) →
      ∫ x in box L, ((∑ i, root h x * dot h x (slope (f i) x) (slope (fun z => N z * y i z) x)) - root h x * N x * fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (f i) x) = 0 := by
  have hY : ∀ i, Field L fun z => N z * y i z := fun i => hN.field.mul (hy i)
  refine forall₂_congr fun f hf => ?_
  have c1 : Continuous fun x => ∑ i, root h x * dot h x (slope (f i) x) (slope (fun z => N z * y i z) x) := continuous_finsetSum _ fun i _ => (root_cont H).mul (dot_cont H (hf i).sc (hY i).sc)
  have c2 : Continuous fun x => root h x * N x * fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (f i) x :=
    ((root_cont H).mul hN.field.c).mul ((hW.slope.comp (continuous_id.prodMk (continuous_pi fun i => (hc i).sc))).clm_apply (continuous_pi fun i => (hf i).sc))
  have key : HasDerivAt (fun s => act L h N W rho (plus chi f s) y nu) ((∫ x in box L, ∑ i, root h x * dot h x (slope (f i) x) (slope (fun z => N z * y i z) x)) - ∫ x in box L, root h x * N x * fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (f i) x) 0 := by
    have sl : ∀ s i x, slope (plus chi f s i) x = slope (chi i) x + s • slope (f i) x := fun s i x => by
      have := slope_add ((hc i).d x) (((hf i).cmul s).d x); rw [slope_cmul s ((hf i).d x)] at this; exact this
    have e : (fun s => act L h N W rho (plus chi f s) y nu) = fun s => ((∫ x in box L, weak h rho (fun i => slope (chi i)) nu (fun i z => N z * y i z) x) + s * ∫ x in box L, ∑ i, root h x * dot h x (slope (f i) x) (slope (fun z => N z * y i z) x))
        - ∫ x in box L, root h x * N x * W x fun i => slope (chi i) x + s • slope (f i) x := by
      funext s
      have hF : ∀ i, Field L (plus chi f s i) := fun i => (hc i).add ((hf i).cmul s)
      unfold act
      rw [act_eq H hN hr (fun i => (hF i).sc) (W_cont hW fun i => (hF i).sc) hy]
      simp only [sl]
      have c3 : Continuous fun x => s * ∑ i, root h x * dot h x (slope (f i) x) (slope (fun z => N z * y i z) x) := continuous_const.mul c1
      rw [← integral_const_mul, ← int_add (weak_cont H hr (fun i => (hc i).sc) hY) c3]
      congr 1; refine integral_congr_ae (ae_of_all _ fun x => ?_)
      simp only [weak]; rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [sl, dot_add_l, dot_smul_l]; ring
    rw [e]
    refine ((((hasDerivAt_id (0 : ℝ)).mul_const _).const_add _).sub (W_slope hW ((root_cont H).mul hN.field.c) (fun i => (hc i).sc) fun i => (hf i).sc)).congr_deriv (by simp)
  rw [int_sub c1 c2]
  exact ⟨fun S => (S.unique key).symm, fun S => by rw [S] at key; exact key⟩

/-- the numbers nu hold the means of the pushes to nothing -/
lemma stillN_mean (H : Shape L h) (hN : Rate L N) (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hy : ∀ i, Field L (y i)) (S : StillN L h N W rho chi y nu) (i : ι) :
    ∫ x in box L, root h x * (N x * y i x) = 0 := by
  classical
  have hY : ∀ i, Field L fun z => N z * y i z := fun i => hN.field.mul (hy i)
  have cw := W_cont hW fun i => (hc i).sc
  have cY : ∀ i, Continuous fun x => root h x * (N x * y i x) := fun i => (root_cont H).mul (hY i).c
  have e : (fun s : ℝ => act L h N W rho chi y fun j => nu j + s * if j = i then 1 else 0) = fun s => act L h N W rho chi y nu + s * ∫ x in box L, root h x * (N x * y i x) := by
    funext s; unfold act
    have c3 : Continuous fun x => s * (root h x * (N x * y i x)) := continuous_const.mul (cY i)
    rw [act_eq H hN hr (fun i => (hc i).sc) cw hy, act_eq H hN hr (fun i => (hc i).sc) cw hy, ← integral_const_mul, sub_add_eq_add_sub, ← int_add (weak_cont H hr (fun i => (hc i).sc) hY) c3]
    congr 1; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have q : s * (root h x * (N x * y i x)) = ∑ j, if j = i then s * (root h x * (N x * y j x)) else 0 := by simp
    simp only [weak]; rw [q, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    split_ifs <;> ring
  have a := S fun j => if j = i then 1 else 0
  rw [e] at a
  have b := ((hasDerivAt_id (0 : ℝ)).mul_const (∫ x in box L, root h x * (N x * y i x))).const_add (act L h N W rho chi y nu)
  simpa using (a.unique b).symm

/-- ONE ANSWER for the pushes: the law drops out -/
lemma pushes_fixed (hL : 0 < L) (H : Shape L h) (hN : Rate L N) (hW : Local W) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field L (chi i)) (hc' : ∀ i, Field L (chi' i)) (hy : ∀ i, Field L (y i)) (hy' : ∀ i, Field L (y' i))
    (e : ∀ i x, slope (chi' i) x = slope (chi i) x) (C : StillC L h N W rho chi y nu) (C' : StillC L h N W rho chi' y' nu') : ∀ i x, slope (fun z => N z * y' i z) x = slope (fun z => N z * y i z) x := fun i x => by
  have hY : ∀ i, Field L fun z => N z * y i z := fun i => hN.field.mul (hy i)
  have hY' : ∀ i, Field L fun z => N z * y' i z := fun i => hN.field.mul (hy' i)
  have hU : ∀ i, Field L fun z => N z * y' i z - N z * y i z := fun i => (hY' i).sub (hY i)
  have d : ∀ i x, slope (fun z => N z * y' i z - N z * y i z) x = slope (fun z => N z * y' i z) x - slope (fun z => N z * y i z) x := fun i x => slope_sub ((hY' i).d x) ((hY i).d x)
  have a := (stillC_iff H hN hW hr hc hy).1 C _ hU
  have b := (stillC_iff H hN hW hr hc' hy').1 C' _ hU
  simp only [e] at b
  have c2 : Continuous fun x => root h x * N x * fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (fun z => N z * y' i z - N z * y i z) x :=
    ((root_cont H).mul hN.field.c).mul ((hW.slope.comp (continuous_id.prodMk (continuous_pi fun i => (hc i).sc))).clm_apply (continuous_pi fun i => (hU i).sc))
  have c1 : ∀ v : ι → Pt → ℝ, (∀ i, Field L (v i)) → Continuous fun x => (∑ i, root h x * dot h x (slope (fun z => N z * y' i z - N z * y i z) x) (slope (v i) x)) := fun v hv => continuous_finsetSum _ fun i _ => (root_cont H).mul (dot_cont H (hU i).sc (hv i).sc)
  have d1 : ∀ v : ι → Pt → ℝ, (∀ i, Field L (v i)) → Continuous fun x => (∑ i, root h x * dot h x (slope (fun z => N z * y' i z - N z * y i z) x) (slope (v i) x)) - root h x * N x * fderiv ℝ (W x) (fun i => slope (chi i) x) fun i => slope (fun z => N z * y' i z - N z * y i z) x := fun v hv => (c1 v hv).sub c2
  have z := int_sub (L := L) (d1 _ hY') (d1 _ hY)
  rw [b, a, sub_zero] at z
  have k := no_slope hL H hU (by
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    beta_reduce
    rw [sub_sub_sub_cancel_right, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← mul_sub, ← dot_sub_r, ← d]) i x
  rw [d] at k; exact sub_eq_zero.1 k

theorem t3 : T3 := by
  intro ι _ L h rho N W chi chi' y y' nu nu' hL H hr hN hW F S C S' C'
  have hc := fun i => (F i).1; have hc' := fun i => (F i).2.1; have hy := fun i => (F i).2.2.1; have hy' := fun i => (F i).2.2.2
  have e := (pulls_fixed hL H hr hc hc' ((stillY_iff H hN hW hr hc hy).1 S) ((stillY_iff H hN hW hr hc' hy').1 S')).2
  have k := pushes_fixed hL H hN hW hr hc hc' hy hy' e C C'
  refine ⟨k, fun M M' => ?_⟩
  have m := stillN_mean H hN hW hr hc hy M
  have m' := stillN_mean H hN hW hr hc' hy' M'
  funext i x
  have hU : Field L fun z => N z * y' i z - N z * y i z := (hN.field.mul (hy' i)).sub (hN.field.mul (hy i))
  have u : ∀ z, N z * y' i z - N z * y i z = N x * y' i x - N x * y i x := fun z => slope_nil hU.d (fun w => by rw [slope_sub ((hN.field.mul (hy' i)).d w) ((hN.field.mul (hy i)).d w), k i w, sub_self]) z x
  have q : (N x * y' i x - N x * y i x) * ∫ w in box L, root h w = 0 := by
    rw [← integral_const_mul]
    have c1 : Continuous fun w => root h w * (N w * y' i w) := (root_cont H).mul (hN.field.mul (hy' i)).c
    have c2 : Continuous fun w => root h w * (N w * y i w) := (root_cont H).mul (hN.field.mul (hy i)).c
    have z := int_sub (L := L) c1 c2
    rw [m', m, sub_zero] at z
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun w => ?_)
    beta_reduce; rw [← u w]; ring
  have r := (mul_eq_zero.1 q).resolve_right (vol_pos hL H).ne'
  rw [← mul_sub] at r
  exact sub_eq_zero.1 ((mul_eq_zero.1 r).resolve_left (hN.pos x).ne')
end LCC30
