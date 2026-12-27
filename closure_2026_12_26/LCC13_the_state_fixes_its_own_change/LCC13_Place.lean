import LCC13_Two4
/-! The places of matter: what the action says when only they are changed; and how the momentum's change differs between two motions in one state. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- how a sum over matter changes in time: each bit keeps its rest mass -/
theorem Sum_ddt' (oJ : IsOpen J) (hA : 0 < A) (ht : t ∈ J) {m : Space → ℝ} (cm : Continuous m) (gm : Glued A fun e => m (place e)) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) :
    HasDerivAt (fun s => Sum A s fun e => m (place e) * f e) (Sum A t fun e => m (place e) * D 0 f e) t := by
  obtain ⟨δ, δ0, hδ⟩ := Metric.isOpen_iff.1 oJ t ht
  have sub : Icc (t - δ / 2) (t + δ / 2) ⊆ J := fun s hs => hδ (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2])
  have cp : Continuous fun e : Event => m (place e) := cm.comp place_cont
  obtain ⟨B, -, hB⟩ := glued_bdd hA (isCompact_Icc (a := t - δ / 2) (b := t + δ / 2)) sub (f := fun e => m (place e) * D 0 f e) (fun e he => cp.continuousAt.mul (D_ca (hf e he) 0)) (fun e i => by have := gm e i; have h := gf.D 0 e i; simp only at this ⊢; rw [this, h])
  have nb : Icc (t - δ / 2) (t + δ / 2) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have cs : ∀ s ∈ J, Cs s fun e => m (place e) * f e := fun s hs e he => cp.continuousAt.mul (hf e (by rwa [he])).continuousAt
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (cube A)) (F := fun s x => m (place (Fin.cons s x)) * f (Fin.cons s x)) (F' := fun s x => m (place (Fin.cons s x)) * D 0 f (Fin.cons s x)) (x₀ := t) (bound := fun _ => B) nb ?_ ?_ ?_ ?_ ?_ ?_).2
  · filter_upwards [oJ.mem_nhds ht] with s hs using (cs s hs).cont.aestronglyMeasurable
  · exact (cs t ht).int
  · have : Cs t fun e => m (place e) * D 0 f e := fun e he => cp.continuousAt.mul (D_ca (hf e (by rwa [he])) 0)
    exact this.cont.aestronglyMeasurable
  · exact Eventually.of_forall fun x s hs => hB _ hs
  · exact integrableOn_const (LCC9.cube_compact A).measure_lt_top.ne
  · refine Eventually.of_forall fun x s hs => ?_
    have a := D_line ((hf (Fin.cons s x) (sub hs)).differentiableAt (by simp)) 0
    have b : (fun r : ℝ => f (Fin.cons s x + r • (Pi.single 0 1 : Event))) = fun r => f (Fin.cons (s + r) x) := funext fun r => by
      congr 1; funext c; refine Fin.cases ?_ (fun m => ?_) c <;> simp
    rw [b] at a
    have c := HasDerivAt.comp_sub_const (x := s) (a := s) (f := fun r => f (Fin.cons (s + r) x)) (by rw [sub_self]; exact a)
    refine (c.const_mul (m (place (Fin.cons s x)))).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)
    show m (place (Fin.cons r x)) * f (Fin.cons r x) = m (place (Fin.cons s x)) * f (Fin.cons (s + (r - s)) x); rw [add_sub_cancel]; rfl

/-! ### a bit of matter, as a function of where it is and how fast -/
noncomputable def Bit (S : Story k) (f : ℝ) (q : (ℝ × ℝ × Space) × Event) : ℝ := Lump q.1.1 q.1.2.1 f (S.N q.2) (S.h q.2) (S.N q.2 * S.F.y q.2) (S.N q.2 * S.F.kap q.2) q.1.2.2
noncomputable def qv (K : Fin k → Kind) (S : Story k) (j : Fin k) (e : Event) : (ℝ × ℝ × Space) × Event := (par1 K S j e, spot (S.F.v j) e)
lemma Bit_c1 (M : Motion w K J A S) (f : ℝ) {q : (ℝ × ℝ × Space) × Event} (h : q.2 0 ∈ J) (s : sq (S.h q.2) q.1.2.2 < S.N q.2 ^ 2) : ContDiffAt ℝ 1 (Bit S f) q := by
  have cN : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.N q.2) q := ContDiffAt.comp (g := S.N) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (n1 M h) contDiffAt_snd
  have cy : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.F.y q.2) q := ContDiffAt.comp (g := S.F.y) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (M.y _ h) contDiffAt_snd
  have ck : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.F.kap q.2) q := ContDiffAt.comp (g := S.F.kap) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q (M.even.2.1 _ h) contDiffAt_snd
  have ch : ∀ i j, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.h q.2 i j) q := fun i j => ContDiffAt.comp (g := fun z => S.h z i j) (f := fun q : (ℝ × ℝ × Space) × Event => q.2) q ((M.h2 h i j).of_le (by norm_num)) contDiffAt_snd
  have cu : ∀ i : Fin 3, ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.2.2 i) q := fun i => (((EuclideanSpace.proj i : Space →L[ℝ] ℝ) ∘L ContinuousLinearMap.snd ℝ ℝ Space ∘L ContinuousLinearMap.snd ℝ ℝ (ℝ × Space) ∘L ContinuousLinearMap.fst ℝ (ℝ × ℝ × Space) Event).contDiff).contDiffAt
  have cs : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => S.N q.2 ^ 2 - sq (S.h q.2) q.1.2.2) q := by
    unfold sq; exact (cN.pow 2).sub (ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => ((ch i j).mul (cu i)).mul (cu j))
  have cM : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.1) q := contDiffAt_fst.fst
  have cm : ContDiffAt ℝ 1 (fun q : (ℝ × ℝ × Space) × Event => q.1.2.1) q := contDiffAt_fst.snd.fst
  unfold Bit Lump
  exact (cM.mul (cs.sqrt (sub_pos.2 s).ne')).add (cm.mul ((contDiffAt_const.mul (cN.mul cy)).add (cN.mul ck)))

section one
variable (M : Motion w K J A S)
include M
lemma slow' {e : Event} (he : e 0 ∈ J) (j : Fin k) : sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) < S.N (spot (S.F.v j) e) ^ 2 := M.slow j e he
lemma Bit_at {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContDiffAt ℝ 1 (Bit S (K j).f) (qv K S j e) := Bit_c1 M _ (q := qv K S j e) he (slow' M he j)
/-- the action when only the places v j are changed -/
lemma dens_v (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) (j : Fin k) (v' : Event → Space) :
    LCC11.dens w K { S.F with v := Function.update S.F.v j v' } S.l e - LCC11.dens w K S.F S.l e = -(Bit S (K j).f (((K j).M (place e), (K j).m (place e), dash v' e), spot v' e) - Bit S (K j).f (qv K S j e)) := by
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have hg : ∀ᶠ z in 𝓝 e, S.F.g z = mix (S.N z) 0 (S.h z) ∧ 0 < S.N z ∧ 0 < (Matrix.of (S.h z)).det ∧ ∀ i j, S.h z i j = S.h z j i := nJ.mono fun z hz => ⟨M.told z, M.N.2 z hz, M.det hz, M.symm hz⟩
  have hs : ∀ v : Event → Space, S.F.g (spot v e) = mix (S.N (spot v e)) 0 (S.h (spot v e)) ∧ 0 < S.N (spot v e) ∧ 0 < (Matrix.of (S.h (spot v e))).det := fun v => ⟨M.told _, M.N.2 (spot v e) he, M.det (e := spot v e) he⟩
  have a := dens_told w K (F := S.F) S.l hg ((n1 M he).differentiableAt (by simp)) (fun i j => (M.h2 he i j).differentiableAt (by simp)) fun j => hs (S.F.v j)
  have b := dens_told w K (F := { S.F with v := Function.update S.F.v j v' }) S.l hg ((n1 M he).differentiableAt (by simp)) (fun i j => (M.h2 he i j).differentiableAt (by simp)) fun i => hs (Function.update S.F.v j v' i)
  rw [a, b]
  have c : jets S.N S.h S.l { S.F with v := Function.update S.F.v j v' } e = jets S.N S.h S.l S.F e := rfl
  rw [c, sub_sub_sub_cancel_left, ← Finset.sum_sub_distrib, Finset.sum_eq_single j]
  · simp only [Function.update_self]; rw [neg_sub]; rfl
  · intro i _ hi; simp only [Function.update_of_ne hi]; exact sub_self _
  · intro h; exact absurd (Finset.mem_univ j) h
omit M in
lemma dens_far (w : Law) (K : Fin k → Kind) (F : World k) (l : Event → Space) (j : Fin k) {v' : Event → Space} {e : Event} (h : v' =ᶠ[𝓝 e] F.v j) : LCC11.dens w K { F with v := Function.update F.v j v' } l e = LCC11.dens w K F l e := by
  have a : ∀ i, spot (Function.update F.v j v' i) e = spot (F.v i) e := fun i => by
    by_cases hi : i = j
    · subst hi; rw [Function.update_self]; unfold spot; rw [h.self_of_nhds]
    · rw [Function.update_of_ne hi]
  have b : ∀ i, pace (Function.update F.v j v' i) e = pace (F.v i) e := fun i => by
    by_cases hi : i = j
    · subst hi; rw [Function.update_self]; unfold pace; congr 1; funext m; exact D_near (h.mono fun z hz => by simp only [hz]) 0
    · rw [Function.update_of_ne hi]
  unfold LCC11.dens LCC9.dens LCC3.dens
  simp only [a, b]
omit M in
lemma dash_eq {V : Event → Space} {e : Event} (h : DifferentiableAt ℝ V e) : dash V e = fderiv ℝ V e (Pi.single 0 1) := by
  ext i
  exact congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) ((EuclideanSpace.proj i : Space →L[ℝ] ℝ).hasFDerivAt.comp e h.hasFDerivAt).fderiv
omit M in
lemma dash_add {v V : Event → Space} {e : Event} (h : DifferentiableAt ℝ v e) (h' : DifferentiableAt ℝ V e) (s : ℝ) : dash (fun z => v z + s • V z) e = dash v e + s • dash V e := by
  have q : DifferentiableAt ℝ (fun z => s • V z) e := h'.const_smul s
  rw [dash_eq h, dash_eq h', dash_eq (h.fun_add q), fderiv_fun_add h q, fderiv_fun_const_smul h' s]; rfl
/-- the change of the places alone does not change the action to first order -/
theorem first_v (oJ : IsOpen J) (hK : Stuff K A) (j : Fin k) {V : Event → Space} (hV : LCC3.Bump J V) : ∫ e, fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, dash V e), emb (V e)) = 0 := by
  have cV : Continuous V := hV.1.continuous
  have dV : ∀ e, DifferentiableAt ℝ V e := fun e => (hV.1.differentiable (by simp)) e
  have cd : Continuous fun e => dash V e := by
    have : (fun e => dash V e) = fun e => fderiv ℝ V e (Pi.single 0 1) := funext fun e => dash_eq (dV e)
    rw [this]; exact (hV.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have v := vary (Φ := Bit S (K j).f) (q := qv K S j) (δ := fun e => ((0, 0, dash V e), emb (V e))) (C := tsupport V)
    (f := fun s e => -(LCC11.dens w K { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l e - LCC11.dens w K S.F S.l e)) hV.2.1
    (fun e he => ((par1_ca hK M (hV.2.2 e he) j).prodMk (M.spot_ca (hV.2.2 e he) j)).continuousWithinAt)
    ((continuous_const.prodMk (continuous_const.prodMk cd)).prodMk (emb.continuous.comp cV)).continuousOn
    (fun e he => Bit_at M (hV.2.2 e he) j) (Eventually.of_forall fun s e => ⟨fun he => ?_, fun he => ?_⟩)
  · have h := M.obeys.v j V hV
    have h' := h.neg
    have e1 : (-fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) = fun s => ∫ e, -(LCC11.dens w K { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l e - LCC11.dens w K S.F S.l e) := by
      funext s; show -LCC12.change w K S.F S.l _ S.l = _; unfold LCC12.change; rw [← integral_neg]
    rw [e1, neg_zero] at h'
    have u := v.unique h'
    refine (setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => ?_).symm.trans u
    have z := near0 he
    have z1 : dash V e = 0 := by rw [dash_eq (dV e), z.fderiv_eq]; simp
    rw [z1, z.self_of_nhds, map_zero]; exact map_zero _
  · have eJ := hV.2.2 e he
    rw [dens_v M oJ eJ j, neg_neg, dash_add ((M.v j).1 e eJ |>.differentiableAt (by simp)) (dV e)]
    congr 2
    refine Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) ?_
    · show (K j).M (place e) = (K j).M (place e) + s * 0; ring
    · show (K j).m (place e) = (K j).m (place e) + s * 0; ring
    · show spot (fun z => S.F.v j z + s • V z) e = spot (S.F.v j) e + s • emb (V e)
      rw [spot_emb, spot_emb, map_add, map_smul, add_assoc]
  · rw [dens_far w K S.F S.l j, sub_self, neg_zero]
    exact (near0 he).mono fun z hz => by simp only [hz, smul_zero, add_zero]
end one
end LCC13
