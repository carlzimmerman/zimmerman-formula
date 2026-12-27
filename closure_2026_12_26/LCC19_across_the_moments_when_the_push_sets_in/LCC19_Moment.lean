import LCC19_Whole2
import LCC13_Place
/-! X10: NOTHING IS PUT IN AT SUCH A MOMENT. A change of the fields is cut off around the moment; the action is stationary under what is left; and as the cut-off is made narrower, its slope gives nothing, because all that the action reads has no jump in time. First all fields but the places of matter, then the places, then one moment after the other. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Whole
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix)
open Cut

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- the cut-off around t0: zero for |t - t0| below 1/(n+1), one from twice that on -/
noncomputable def chi (t0 : ℝ) (n : ℕ) (e : Event) : ℝ := cof (((n : ℝ) + 1) * (e 0 - t0))
lemma chi_cd (t0 : ℝ) (n : ℕ) : ContDiff ℝ ∞ (chi t0 n) := cof_cd.comp (by fun_prop)
lemma chi_near (t0 : ℝ) (n : ℕ) : ∀ e : Event, |e 0 - t0| < 1 / ((n : ℝ) + 1) → chi t0 n e = 0 := fun e he => by
  have q : (0 : ℝ) < (n : ℝ) + 1 := by positivity
  refine cof_near ?_
  rw [abs_mul, abs_of_pos q]; rw [lt_div_iff₀ q] at he; linarith
lemma chi_spot (t0 : ℝ) (n : ℕ) (v : Event → Space) (e : Event) : chi t0 n (spot v e) = chi t0 n e := rfl
lemma chi_slope (t0 : ℝ) (n : ℕ) (e : Event) (c : Fin 4) : fderiv ℝ (chi t0 n) e (Pi.single c 1) = if c = 0 then ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) else 0 := by
  have a : HasDerivAt (fun t : ℝ => cof (((n : ℝ) + 1) * (t - t0))) (((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0))) (e 0) := by
    have b : HasDerivAt cof (deriv cof (((n : ℝ) + 1) * (e 0 - t0))) (((n : ℝ) + 1) * (e 0 - t0)) := (cof_cd.differentiable (by simp) _).hasDerivAt
    have c : HasDerivAt (fun t : ℝ => ((n : ℝ) + 1) * (t - t0)) ((n : ℝ) + 1) (e 0) := by simpa using ((hasDerivAt_id (e 0)).sub_const t0).const_mul ((n : ℝ) + 1)
    refine (HasDerivAt.comp (h₂ := cof) (e 0) b c).congr_deriv ?_
    ring
  have h : HasFDerivAt (chi t0 n) _ e := time_at a
  rw [h.fderiv]
  by_cases hc : c = 0
  · subst hc; simp
  · simp [hc]
/-- a change that is cut off is one of the times without t0 -/
lemma cut_bump {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (hf : LCC3.Bump J f) (t0 : ℝ) (n : ℕ) : LCC3.Bump (J \ {t0}) fun e => chi t0 n e • f e := by
  refine ⟨(chi_cd t0 n).smul hf.1, hf.2.1.smul_left, fun e he => ⟨hf.2.2 e (tsupport_smul_subset_right (chi t0 n) f he), fun h => ?_⟩⟩
  have h : e 0 = t0 := h
  refine notMem_tsupport_iff_eventuallyEq.2 ?_ he
  have q : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
  have o : IsOpen {z : Event | |z 0 - t0| < 1 / ((n : ℝ) + 1)} := isOpen_lt (by fun_prop) continuous_const
  filter_upwards [o.mem_nhds (show |e 0 - t0| < 1 / ((n : ℝ) + 1) by rw [h, sub_self, abs_zero]; exact q)] with z hz
  rw [chi_near t0 n z hz, zero_smul]; rfl
lemma bump_mono {J' : Set ℝ} (h : J' ⊆ J) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (hf : LCC3.Bump J' f) : LCC3.Bump J f := ⟨hf.1, hf.2.1, fun e he => h (hf.2.2 e he)⟩

/-! ### all fields but the places -/
lemma Ia_cut (t0 : ℝ) (n : ℕ) {f : Event → Chg} (hf : ContDiff ℝ ∞ f) (e : Event) :
    Ia w K S (fun e => chi t0 n e • f e) e = cof (((n : ℝ) + 1) * (e 0 - t0)) * Ia w K S f e + ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) * Ba w S f e := by
  set c1 := ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) with hc1
  have sl : slo (fun e => chi t0 n e • f e) e = chi t0 n e • slo f e + c1 • (Pi.single 0 (f e) : Fin 4 → Chg) := by
    funext c
    show fderiv ℝ (fun e => chi t0 n e • f e) e (Pi.single c 1) = chi t0 n e • fderiv ℝ f e (Pi.single c 1) + c1 • (Pi.single 0 (f e) : Fin 4 → Chg) c
    rw [fderiv_fun_smul ((chi_cd t0 n).differentiable (by simp) e) (hf.differentiable (by simp) e)]
    simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply, chi_slope]
    by_cases hc : c = 0
    · subst hc; simp [hc1]
    · simp [hc]
  have a : see (chi t0 n e • f e, slo (fun e => chi t0 n e • f e) e) = chi t0 n e • see (f e, slo f e) + c1 • see ((0 : Chg), (Pi.single 0 (f e) : Fin 4 → Chg)) := by
    rw [sl, ← map_smul, ← map_smul, ← map_add]
    congr 1
    refine Prod.ext ?_ rfl
    show chi t0 n e • f e = chi t0 n e • f e + c1 • (0 : Chg)
    rw [smul_zero, add_zero]
  have b : ∀ j, ((0 : ℝ × ℝ × Space), see1 (chi t0 n (spot (S.F.v j) e) • f (spot (S.F.v j) e))) = chi t0 n e • ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e))) := fun j => by
    rw [chi_spot, map_smul]; refine Prod.ext ?_ rfl
    show (0 : ℝ × ℝ × Space) = chi t0 n e • (0 : ℝ × ℝ × Space); rw [smul_zero]
  unfold Ia Ba
  rw [a]; simp only [b]; simp only [map_add, map_smul, smul_eq_mul]
  rw [← Finset.mul_sum]
  show chi t0 n e * _ + _ - chi t0 n e * _ = chi t0 n e * _ + _
  ring

section pass
variable (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S)
include hA hK M
/-- if the action is stationary under a change cut off around t0, however narrowly, then it is under the change itself -/
theorem pass (t0 : ℝ) {f : Event → Chg} (hf : LCC3.Bump J f)
    (h : ∀ n : ℕ, HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F (fun e => chi t0 n e • f e) s) (chL S.l (fun e => chi t0 n e • f e) s)) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F f s) (chL S.l f s)) 0 0 := by
  have I := Ia_nice hA hK M hf
  have B := Ba_nice (w := w) M hf
  have z : ∫ e, Ia w K S f e = 0 := no_weight t0 I.1 I.2 B.1 B.2 fun n => by
    have a := first_all hA hK M (bump_mono sdiff_subset (cut_bump hf t0 n))
    rw [← a.unique (h n)]
    exact integral_congr_ae (ae_of_all _ fun e => (Ia_cut t0 n hf.1 e).symm)
  have a := first_all hA hK M hf
  rwa [z] at a
end pass

/-! ### the places of matter -/
section places
variable (M : Fits w J A S)
include M
lemma BitF_c1 (f : ℝ) {q : (ℝ × ℝ × Space) × Event} (h : q.2 0 ∈ J) (s : LCC13.sq (S.h q.2) q.1.2.2 < S.N q.2 ^ 2) : ContDiffAt ℝ 1 (Bit S f) q := by
  have cN : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.N q.2) q := ContDiffAt.comp (g := S.N) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (n1 M h) contDiffAt_snd
  have cy : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.F.y q.2) q := ContDiffAt.comp (g := S.F.y) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (M.y _ h) contDiffAt_snd
  have ck : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.F.kap q.2) q := ContDiffAt.comp (g := S.F.kap) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (M.even.2.1 _ h) contDiffAt_snd
  have ch : ∀ i j, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.h q.2 i j) q := fun i j => ContDiffAt.comp (g := fun z => S.h z i j) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (h1 M h i j) contDiffAt_snd
  have cu : ∀ i : Fin 3, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.2.2 i) q := fun i => (((EuclideanSpace.proj i : Space →L[ℝ] ℝ) ∘L ContinuousLinearMap.snd ℝ ℝ Space ∘L ContinuousLinearMap.snd ℝ ℝ (ℝ × Space) ∘L ContinuousLinearMap.fst ℝ (ℝ × ℝ × Space) Event).contDiff).contDiffAt
  have cs : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.N q.2 ^ 2 - LCC13.sq (S.h q.2) q.1.2.2) q := by
    unfold LCC13.sq; exact (cN.pow 2).sub (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => ((ch i j).mul (cu i)).mul (cu j))
  have cM : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.1) q := contDiffAt_fst.fst
  have cm : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.2.1) q := contDiffAt_fst.snd.fst
  unfold Bit Lump
  exact (cM.mul (cs.sqrt (sub_pos.2 s).ne')).add (cm.mul ((contDiffAt_const.mul (cN.mul cy)).add (cN.mul ck)))
lemma BitF_at {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContDiffAt ℝ 1 (Bit S (K j).f) (qv K S j e) := BitF_c1 M _ (q := qv K S j e) he (M.slow j e he)
/-- the action when only the places v j are changed -/
lemma densF_v (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (j : Fin k) (v' : Event → Space) :
    LCC11.dens w K { S.F with v := Function.update S.F.v j v' } S.l e - LCC11.dens w K S.F S.l e = -(Bit S (K j).f (((K j).M (place e), (K j).m (place e), dash v' e), spot v' e) - Bit S (K j).f (qv K S j e)) := by
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have dt : ∀ z : Event, z 0 ∈ J → 0 < (Matrix.of (S.h z)).det := fun z hz => LCC10.real_det (M.h.2 z hz)
  have hg : ∀ᶠ z in 𝓝 e, S.F.g z = mix (S.N z) 0 (S.h z) ∧ 0 < S.N z ∧ 0 < (Matrix.of (S.h z)).det ∧ ∀ i j, S.h z i j = S.h z j i := nJ.mono fun z hz => ⟨M.told z, M.N.2 z hz, dt z hz, LCC10.real_symm (M.h.2 z hz)⟩
  have hs : ∀ v : Event → Space, S.F.g (spot v e) = mix (S.N (spot v e)) 0 (S.h (spot v e)) ∧ 0 < S.N (spot v e) ∧ 0 < (Matrix.of (S.h (spot v e))).det := fun v => ⟨M.told _, M.N.2 (spot v e) he, dt (spot v e) he⟩
  have a := dens_told w K (F := S.F) S.l hg ((n1 M he).differentiableAt (by simp)) (fun i j => (h1 M he i j).differentiableAt (by simp)) fun j => hs (S.F.v j)
  have b := dens_told w K (F := { S.F with v := Function.update S.F.v j v' }) S.l hg ((n1 M he).differentiableAt (by simp)) (fun i j => (h1 M he i j).differentiableAt (by simp)) fun i => hs (Function.update S.F.v j v' i)
  rw [a, b]
  have c : jets S.N S.h S.l { S.F with v := Function.update S.F.v j v' } e = jets S.N S.h S.l S.F e := rfl
  rw [c, sub_sub_sub_cancel_left, ← Finset.sum_sub_distrib, Finset.sum_eq_single j]
  · simp only [Function.update_self]; rw [neg_sub]; rfl
  · intro i _ hi; simp only [Function.update_of_ne hi]; exact sub_self _
  · intro h; exact absurd (Finset.mem_univ j) h
end places

/-- the first change under a change of places, event by event; and the part of it that a cut-off's slope in time brings -/
noncomputable def Iv (K : Fin k → Kind) (S : Story k) (j : Fin k) (V : Event → Space) (e : Event) : ℝ := fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, dash V e), emb (V e))
noncomputable def Bv (K : Fin k → Kind) (S : Story k) (j : Fin k) (V : Event → Space) (e : Event) : ℝ := fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, V e), 0)

section firstv
variable (hK : Stuff K A) (M : Fits w J A S) {V : Event → Space} (hV : LCC3.Bump J V)
omit hV in
lemma dash_cont (hV : ContDiff ℝ ∞ V) : Continuous fun e => dash V e := by
  have : (fun e => dash V e) = fun e => fderiv ℝ V e (Pi.single 0 1) := funext fun e => dash_eq (hV.differentiable (by simp) e)
  rw [this]; exact (hV.continuous_fderiv (by simp)).clm_apply continuous_const
include hK M in
lemma qv_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (qv K S j) e := (par_ca M hK he j).prodMk (spot_ca M he j)
include hK M in
lemma dbit_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e)) e :=
  ContinuousAt.comp (g := fderiv ℝ (Bit S (K j).f)) (f := qv K S j) (((BitF_at M he j).fderiv_right (m := 0) (by simp)).continuousAt) (qv_ca hK M he j)
include hK M hV in
lemma Iv_nice (j : Fin k) : (Continuous (Iv K S j V) ∧ HasCompactSupport (Iv K S j V)) ∧ Continuous (Bv K S j V) ∧ HasCompactSupport (Bv K S j V) := by
  have zI : ∀ e, e ∉ tsupport V → Iv K S j V e = 0 := fun e he => by
    have z := near0 he
    have z1 : dash V e = 0 := by rw [dash_eq (hV.1.differentiable (by simp) e), z.fderiv_eq]; simp
    unfold Iv; rw [z1, z.self_of_nhds, map_zero]; exact map_zero _
  have zB : ∀ e, e ∉ tsupport V → Bv K S j V e = 0 := fun e he => by
    unfold Bv; rw [image_eq_zero_of_notMem_tsupport he]; exact map_zero _
  have cI : Continuous fun e => (((0, 0, dash V e), emb (V e)) : (ℝ × ℝ × Space) × Event) := (continuous_const.prodMk (continuous_const.prodMk (dash_cont hV.1))).prodMk (emb.continuous.comp hV.1.continuous)
  have cB : Continuous fun e => (((0, 0, V e), 0) : (ℝ × ℝ × Space) × Event) := (continuous_const.prodMk (continuous_const.prodMk hV.1.continuous)).prodMk continuous_const
  have glue : ∀ {f : Event → ℝ}, (∀ e ∈ tsupport V, ContinuousAt f e) → (∀ e, e ∉ tsupport V → f e = 0) → Continuous f ∧ HasCompactSupport f := fun {f} h z => by
    refine ⟨continuous_iff_continuousAt.2 fun e => ?_, HasCompactSupport.intro hV.2.1.isCompact z⟩
    by_cases q : e ∈ tsupport V
    · exact h e q
    · exact continuousAt_const.congr (by filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds q] with y hy using (z y hy).symm)
  exact ⟨glue (fun e he => (dbit_ca hK M (hV.2.2 e he) j).clm_apply cI.continuousAt) zI, glue (fun e he => (dbit_ca hK M (hV.2.2 e he) j).clm_apply cB.continuousAt) zB⟩
include hK M hV in
theorem first_v (oJ : IsOpen J) (j : Fin k) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) (-∫ e, Iv K S j V e) 0 := by
  have dV : ∀ e, DifferentiableAt ℝ V e := fun e => (hV.1.differentiable (by simp)) e
  have v := vary (Φ := Bit S (K j).f) (q := qv K S j) (δ := fun e => ((0, 0, dash V e), emb (V e))) (C := tsupport V)
    (f := fun s e => -(LCC11.dens w K { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l e - LCC11.dens w K S.F S.l e)) hV.2.1
    (fun e he => (qv_ca hK M (hV.2.2 e he) j).continuousWithinAt)
    ((continuous_const.prodMk (continuous_const.prodMk (dash_cont hV.1))).prodMk (emb.continuous.comp hV.1.continuous)).continuousOn
    (fun e he => BitF_at M (hV.2.2 e he) j) (Eventually.of_forall fun s e => ⟨fun he => ?_, fun he => ?_⟩)
  · have h' := v.neg
    have e1 : (-fun s : ℝ => ∫ e, -(LCC11.dens w K { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l e - LCC11.dens w K S.F S.l e)) = fun s => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l := by
      funext s; show -∫ e, _ = LCC12.change w K S.F S.l _ S.l; unfold LCC12.change; rw [← integral_neg]; simp only [neg_neg]
    rw [e1] at h'
    refine h'.congr_deriv (congrArg Neg.neg ?_)
    refine setIntegral_eq_integral_of_forall_compl_eq_zero (f := Iv K S j V) fun e he => ?_
    have z := near0 he
    have z1 : dash V e = 0 := by rw [dash_eq (dV e), z.fderiv_eq]; simp
    unfold Iv; rw [z1, z.self_of_nhds, map_zero]; exact map_zero _
  · have eJ := hV.2.2 e he
    rw [densF_v M oJ eJ j, neg_neg, dash_add ((M.v j).1 e eJ |>.differentiableAt (by simp)) (dV e)]
    congr 2
    refine Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) ?_
    · show (K j).M (place e) = (K j).M (place e) + s * 0; ring
    · show (K j).m (place e) = (K j).m (place e) + s * 0; ring
    · show spot (fun z => S.F.v j z + s • V z) e = spot (S.F.v j) e + s • emb (V e)
      rw [spot_emb, spot_emb, map_add, map_smul, add_assoc]
  · rw [dens_far w K S.F S.l j, sub_self, neg_zero]
    exact (near0 he).mono fun z hz => by simp only [hz, smul_zero, add_zero]
omit hV in
lemma Iv_cut (t0 : ℝ) (n : ℕ) (hV : ContDiff ℝ ∞ V) (j : Fin k) (e : Event) :
    Iv K S j (fun e => chi t0 n e • V e) e = cof (((n : ℝ) + 1) * (e 0 - t0)) * Iv K S j V e + ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) * Bv K S j V e := by
  set c1 := ((n : ℝ) + 1) * deriv cof (((n : ℝ) + 1) * (e 0 - t0)) with hc1
  have dc := (chi_cd t0 n).differentiable (by simp) e
  have dV := hV.differentiable (by simp) e
  have d : dash (fun e => chi t0 n e • V e) e = chi t0 n e • dash V e + c1 • V e := by
    rw [dash_eq (dc.fun_smul dV), dash_eq dV, fderiv_fun_smul dc dV]
    simp only [add_apply, smul_apply, ContinuousLinearMap.smulRight_apply, chi_slope, ite_true]; rw [hc1]
  have a : (((0, 0, dash (fun e => chi t0 n e • V e) e), emb (chi t0 n e • V e)) : (ℝ × ℝ × Space) × Event) = chi t0 n e • ((0, 0, dash V e), emb (V e)) + c1 • ((0, 0, V e), 0) := by
    rw [d, map_smul]
    refine Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) ?_
    · show (0 : ℝ) = chi t0 n e * 0 + c1 * 0; ring
    · show (0 : ℝ) = chi t0 n e * 0 + c1 * 0; ring
    · show chi t0 n e • emb (V e) = chi t0 n e • emb (V e) + c1 • (0 : Event); rw [smul_zero, add_zero]
  unfold Iv Bv
  rw [a, map_add, map_smul, map_smul]; rfl
include hK M hV in
theorem pass_v (oJ : IsOpen J) (t0 : ℝ) (j : Fin k)
    (h : ∀ n : ℕ, HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • (chi t0 n e • V e) } S.l) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) 0 0 := by
  obtain ⟨I, B⟩ := Iv_nice hK M hV j
  have z : ∫ e, Iv K S j V e = 0 := no_weight t0 I.1 I.2 B.1 B.2 fun n => by
    have a := first_v hK M (bump_mono sdiff_subset (cut_bump hV t0 n)) oJ j
    have b := a.unique (h n)
    rw [neg_eq_zero] at b
    rw [← b]
    exact integral_congr_ae (ae_of_all _ fun e => (Iv_cut t0 n hV.1 j e).symm)
  have a := first_v hK M hV oJ j
  rwa [z, neg_zero] at a
end firstv

/-! ### one moment, then finitely many -/
lemma Fits_mono {J' : Set ℝ} (h : J' ⊆ J) (M : Fits w J A S) : Fits w J' A S where
  told := M.told
  N := ⟨fun e he => M.N.1 e (h he), fun e he => M.N.2 e (h he)⟩
  h := ⟨fun e he => M.h.1 e (h he), fun e he => M.h.2 e (h he)⟩
  l := fun e he => M.l e (h he)
  y := fun e he => M.y e (h he)
  P := fun e he => M.P e (h he)
  even := ⟨fun e he => M.even.1 e (h he), fun e he => M.even.2.1 e (h he), fun e he => M.even.2.2 e (h he)⟩
  keep := ⟨fun e he => M.keep.1 e (h he), fun e he => M.keep.2.1 e (h he), fun e he => M.keep.2.2 e (h he)⟩
  v := fun j => ⟨fun e he => (M.v j).1 e (h he), fun i e he => (M.v j).2 i e (h he)⟩
  slow := fun j e he => M.slow j e (h he)
  glued := M.glued
  thr := fun e he => M.thr e (h he)
lemma tab_bump {H : Event → Tab} (h : ∀ a b, LCC3.Bump J fun e => H e a b) : LCC3.Bump J fun e => ((fun a b => H e a b) : TT) := by
  let C : Set Event := ⋃ a, ⋃ b, tsupport fun e => H e a b
  have cC : IsCompact C := isCompact_iUnion fun a => isCompact_iUnion fun b => (h a b).2.1
  have z : ∀ e, e ∉ C → ((fun a b => H e a b) : TT) = 0 := fun e he => by
    funext a b
    exact image_eq_zero_of_notMem_tsupport (f := fun e => H e a b) fun q => he (mem_iUnion.2 ⟨a, mem_iUnion.2 ⟨b, q⟩⟩)
  refine ⟨contDiff_pi.2 fun a => contDiff_pi.2 fun b => (h a b).1, HasCompactSupport.intro cC z, fun e he => ?_⟩
  have : e ∈ C := closure_minimal (fun x hx => by by_contra q; exact hx (z x q)) cC.isClosed he
  obtain ⟨a, ha⟩ := mem_iUnion.1 this; obtain ⟨b, hb⟩ := mem_iUnion.1 ha
  exact (h a b).2.2 e hb
/-- a change of one field, written as a change of all: if the action is stationary under it as long as it is cut off around t0, it is so without the cut -/
lemma one_kind (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S) (t0 : ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {p : E → Chg} (cp : ContDiff ℝ ∞ p) (sp : ∀ (r : ℝ) x, p (r • x) = r • p x)
    {F : (Event → E) → ℝ → World k} {L : (Event → E) → ℝ → Event → Space} (hF : ∀ g s, F g s = chF S.F (fun e => p (g e)) s) (hL : ∀ g s, L g s = chL S.l (fun e => p (g e)) s) {g : Event → E} (hg : LCC3.Bump J g)
    (st : ∀ n : ℕ, HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F (fun e => chi t0 n e • g e) s) (L (fun e => chi t0 n e • g e) s)) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F g s) (L g s)) 0 0 := by
  have p0 : p 0 = 0 := by have := sp 0 0; rwa [zero_smul, zero_smul] at this
  have a := pass hA hK M t0 (bump_map cp p0 hg) fun n => by
    have := st n
    simp only [hF, hL, sp] at this
    exact this
  simp only [hF, hL]; exact a
macro "one_field" : tactic => `(tactic| (refine world_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ <;> first | rfl | (funext e; simp [chF]; done) | (funext e; ext a b; simp [chF]; done)))
macro "one_line" : tactic => `(tactic| (intro r x; simp [Prod.smul_mk]))

section kinds
variable (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S) (t0 : ℝ) (st : LCC12.Steady w K (J \ {t0}) S.F S.l)
include hA hK M st
lemma one_g (H : Event → Tab) (hs : ∀ e, (H e).IsSymm) (hb : ∀ a b, LCC3.Bump J fun e => H e a b) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with g := fun e => S.F.g e + s • H e } S.l) 0 0 :=
  one_kind (g := fun e => ((fun a b => H e a b) : TT)) hA hK M t0 (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with g := fun e => S.F.g e + s • Matrix.of (g e) }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (tab_bump hb) fun n =>
    st.metric (fun e => chi t0 n e • H e) (fun e => by have := hs e; unfold Matrix.IsSymm at this ⊢; rw [Matrix.transpose_smul, this]) fun a b => cut_bump (hb a b) t0 n
lemma one_y (g : Event → ℝ) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with y := fun e => S.F.y e + s * g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : ℝ => ((0, (x, 0, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with y := fun e => S.F.y e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.y _ (cut_bump hg t0 n)
lemma one_nu (g : Event → ℝ) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with nu := fun e => S.F.nu e + s * g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : ℝ => ((0, (0, x, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with nu := fun e => S.F.nu e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.nu _ (cut_bump hg t0 n)
lemma one_kap (g : Event → ℝ) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with kap := fun e => S.F.kap e + s * g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : ℝ => ((0, (0, 0, x, 0), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with kap := fun e => S.F.kap e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.kap _ (cut_bump hg t0 n)
lemma one_mu (g : Event → ℝ) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with mu := fun e => S.F.mu e + s * g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : ℝ => ((0, (0, 0, 0, x), 0, 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with mu := fun e => S.F.mu e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.mu _ (cut_bump hg t0 n)
lemma one_P (g : Event → Space) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with P := fun e => S.F.P e + s • g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : Space => ((0, 0, (x, 0, 0, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with P := fun e => S.F.P e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.P _ (cut_bump hg t0 n)
lemma one_Q (g : Event → Space) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with Q := fun e => S.F.Q e + s • g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : Space => ((0, 0, (0, x, 0, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Q := fun e => S.F.Q e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.Q _ (cut_bump hg t0 n)
lemma one_Z (g : Event → Space) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with Z := fun e => S.F.Z e + s • g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : Space => ((0, 0, (0, 0, x, 0), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Z := fun e => S.F.Z e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.Z _ (cut_bump hg t0 n)
lemma one_Xi (g : Event → Space) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with Xi := fun e => S.F.Xi e + s • g e } S.l) 0 0 :=
  one_kind hA hK M t0 (p := fun x : Space => ((0, 0, (0, 0, 0, x), 0) : Chg)) (by fun_prop) (by one_line) (F := fun g s => { S.F with Xi := fun e => S.F.Xi e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg fun n => st.Xi _ (cut_bump hg t0 n)
lemma one_l (g : Event → Space) (hg : LCC3.Bump J g) : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l S.F fun e => S.l e + s • g e) 0 0 :=
  one_kind hA hK M t0 (p := fun x : Space => ((0, 0, 0, x) : Chg)) (by fun_prop) (by one_line) (F := fun _ _ => S.F) (L := fun g s e => S.l e + s • g e)
    (fun g s => by one_field) (fun g s => rfl) hg fun n => st.helper _ (cut_bump hg t0 n)
/-- ONE MOMENT -/
theorem steady_one (oJ : IsOpen J) : LCC12.Steady w K J S.F S.l :=
  ⟨one_g hA hK M t0 st, one_y hA hK M t0 st, one_nu hA hK M t0 st, one_kap hA hK M t0 st, one_mu hA hK M t0 st, one_P hA hK M t0 st, one_Q hA hK M t0 st, one_Z hA hK M t0 st, one_Xi hA hK M t0 st,
    fun j _ hV => pass_v hK M hV oJ t0 j fun n => st.v j _ (cut_bump hV t0 n), one_l hA hK M t0 st⟩
end kinds
end LCC19.Whole

namespace LCC19
open LCC1 LCC2 LCC3 LCC13 Whole
theorem x10 : X10 := by
  intro k w K J Z A S oJ fZ hA hK M st
  refine { M with obeys := ?_ }
  induction Z, fZ using Set.Finite.induction_on generalizing J with
  | empty => rwa [sdiff_empty] at st
  | @insert a Z _ fZ ih =>
    refine ih _ oJ M ?_
    refine steady_one hA hK (Fits_mono sdiff_subset M) a ?_ (oJ.sdiff fZ.isClosed)
    have : (J \ Z) \ {a} = J \ insert a Z := by ext t; simp only [Set.mem_sdiff, mem_insert_iff, mem_singleton_iff]; tauto
    rwa [this]
end LCC19
#print axioms LCC19.x10
