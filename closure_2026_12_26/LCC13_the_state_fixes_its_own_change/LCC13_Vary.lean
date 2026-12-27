import LCC13_First
/-! The first change of the action under any smooth bounded change of all fields but the places of matter: it is zero for every motion. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near dens_local spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-! ### the metric of a change -/
lemma ng00 (F : World k) (f : Event → Fld) (s : ℝ) (z : Event) : (nudge F f s).g z 0 0 = F.g z 0 0 + s * -(f z).1.1 := by
  show (F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) 0 0 = _; rw [Matrix.add_apply, Matrix.smul_apply, blk00, smul_eq_mul]
lemma ngss (F : World k) (f : Event → Fld) (s : ℝ) (z : Event) (i j : Fin 3) : (nudge F f s).g z i.succ j.succ = F.g z i.succ j.succ + s * half (f z).1.2 i j := by
  show (F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) i.succ j.succ = _; rw [Matrix.add_apply, Matrix.smul_apply, blkss, smul_eq_mul]
lemma ng0s (F : World k) (f : Event → Fld) (s : ℝ) (z : Event) (i : Fin 3) : (nudge F f s).g z 0 i.succ = F.g z 0 i.succ := by
  show (F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) 0 i.succ = _; rw [Matrix.add_apply, Matrix.smul_apply, blk0s]; simp
lemma ngs0 (F : World k) (f : Event → Fld) (s : ℝ) (z : Event) (i : Fin 3) : (nudge F f s).g z i.succ 0 = F.g z i.succ 0 := by
  show (F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) i.succ 0 = _; rw [Matrix.add_apply, Matrix.smul_apply, blks0]; simp
lemma half_symm (X : Shape) (i j : Fin 3) : half X i j = half X j i := by unfold half; ring
lemma half_zero : half 0 = 0 := by funext i j; simp [half]
lemma ng_zero (F : World k) {f : Event → Fld} (s : ℝ) {z : Event} (h : f z = 0) : (nudge F f s).g z = F.g z := by
  refine tab_ext ?_ (fun j => ng0s F f s z j) (fun i => ngs0 F f s z i) fun i j => ?_
  · rw [ng00, h]; simp
  · rw [ngss, h]; simp [half_zero]

/-- where nothing is changed the action is the same -/
lemma far (w : Law) (K : Fin k → Kind) {F : World k} {l : Event → Space} {f : Event → Fld} {e : Event} (hf : f =ᶠ[𝓝 e] fun _ => 0) (hs : ∀ j, f (spot (F.v j) e) = 0) (s : ℝ) :
    LCC11.dens w K (nudge F f s) (nudgeL l f s) e = LCC11.dens w K F l e := by
  have hg : (nudge F f s).g =ᶠ[𝓝 e] F.g := hf.mono fun y hy => ng_zero F s hy
  have sl : slopes (nudge F f s).g e = slopes F.g e := by funext c i j; exact D_near (hg.mono fun y hy => by simp only [hy]) c
  have L : spread (nudgeL l f s) e = spread l e := by
    unfold LCC9.spread; exact Finset.sum_congr rfl fun i _ => D_near (hf.mono fun y hy => by simp [nudgeL, hy]) _
  have D9 : LCC9.dens { w with lam := 0 } K (nudge F f s) e = LCC9.dens { w with lam := 0 } K F e := by
    have h0 := hf.self_of_nhds
    refine dens9_local hg ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ (fun j => Eventually.of_forall fun _ => rfl) (fun j => ⟨ng_zero F s (hs j), ?_, ?_⟩)
    · exact hf.mono fun y hy => by simp [nudge, hy]
    · exact hf.mono fun y hy => by simp [nudge, hy]
    · exact hf.mono fun y hy => by simp [nudge, hy]
    · exact hf.mono fun y hy => by simp [nudge, hy]
    · simp [nudge, h0]
    · simp [nudge, h0]
    · simp [nudge, h0]
    · simp [nudge, h0]
    · simp [nudge, hs j]
    · simp [nudge, hs j]
  unfold LCC11.dens LCC11.lift
  rw [D9, sl, L, hg.self_of_nhds]

/-! ### a small change leaves the clock running and the slices measuring -/
lemma plain_nudge (M : Motion w K J A S) {f : Event → Fld} (hf : LCC3.Bump J f) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z, z 0 ∈ J → Plain ((nudge S.F f s).g z) := by
  have key : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z ∈ tsupport f, (nudge S.F f s).g z 0 0 < 0 ∧ 0 < (Matrix.of fun i j : Fin 3 => (nudge S.F f s).g z i.succ j.succ).det := by
    refine hf.2.1.isCompact.eventually_forall_of_forall_eventually (x₀ := (0 : ℝ)) (P := fun s z => (nudge S.F f s).g z 0 0 < 0 ∧ 0 < (Matrix.of fun i j : Fin 3 => (nudge S.F f s).g z i.succ j.succ).det) fun z hz => ?_
    have zJ := hf.2.2 z hz
    have p := M.plain zJ
    have g : ∀ a b, ContinuousAt (fun q : ℝ × Event => S.F.g q.2 a b) (0, z) := fun a b => ContinuousAt.comp (g := fun z => S.F.g z a b) (f := fun q : ℝ × Event => q.2) (M.g2 zJ a b).continuousAt continuousAt_snd
    have cf : ContinuousAt (fun q : ℝ × Event => f q.2) (0, z) := (hf.1.continuous.comp continuous_snd).continuousAt
    have c1 : ContinuousAt (fun q : ℝ × Event => (nudge S.F f q.1).g q.2 0 0) (0, z) := by
      simp only [ng00]; exact (g 0 0).add (continuousAt_fst.mul (cf.fst.fst.neg))
    have ch : ∀ i j, ContinuousAt (fun q : ℝ × Event => half (f q.2).1.2 i j) (0, z) := fun i j => by
      have a : ∀ i j, ContinuousAt (fun q : ℝ × Event => (f q.2).1.2 i j) (0, z) := fun i j => continuousAt_pi.1 (continuousAt_pi.1 cf.fst.snd i) j
      unfold half; exact ((a i j).add (a j i)).div_const 2
    have cs : ∀ i j : Fin 3, ContinuousAt (fun q : ℝ × Event => (nudge S.F f q.1).g q.2 i.succ j.succ) (0, z) := fun i j => by
      simp only [ngss]; exact (g _ _).add (continuousAt_fst.mul (ch i j))
    have c2 : ContinuousAt (fun q : ℝ × Event => (Matrix.of fun i j : Fin 3 => (nudge S.F f q.1).g q.2 i.succ j.succ).det) (0, z) := by
      simp only [Matrix.det_fin_three, Matrix.of_apply]; fun_prop
    refine (c1.eventually_lt continuousAt_const ?_).and (continuousAt_const.eventually_lt c2 ?_)
    · simp only [ng00]; simpa using p.run
    · simp only [ngss]; simpa using p.det
  filter_upwards [key] with s hs z hz
  by_cases h : z ∈ tsupport f
  · refine ⟨fun i => ⟨?_, ?_⟩, (hs z h).1, (hs z h).2, fun i j => ?_⟩
    · rw [ng0s]; exact ((M.plain hz).off i).1
    · rw [ngs0]; exact ((M.plain hz).off i).2
    · rw [ngss, ngss, half_symm, (M.plain hz).symm i j]
  · rw [ng_zero S.F s (image_eq_zero_of_notMem_tsupport h)]; exact M.plain hz

/-! ### the density along a change -/
/-- `vary` for a density with a part for each kind of matter -/
lemma vary2 {Q Z : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [NormedAddCommGroup Z] [NormedSpace ℝ Z] {Φ : Q → ℝ} {Λ : Fin k → Z → ℝ} {q δ : Event → Q} {z ζ : Fin k → Event → Z} {C : Set Event} (hC : IsCompact C)
    (cq : ContinuousOn q C) (cδ : ContinuousOn δ C) (cz : ∀ j, ContinuousOn (z j) C) (cζ : ∀ j, ContinuousOn (ζ j) C) (hΦ : ∀ e ∈ C, ContDiffAt ℝ 1 Φ (q e)) (hΛ : ∀ j, ∀ e ∈ C, ContDiffAt ℝ 1 (Λ j) (z j e))
    {f : ℝ → Event → ℝ} (h1 : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, (e ∈ C → f s e = (Φ (q e + s • δ e) - ∑ j, Λ j (z j e + s • ζ j e)) - (Φ (q e) - ∑ j, Λ j (z j e))) ∧ (e ∉ C → f s e = 0)) :
    HasDerivAt (fun s => ∫ e, f s e) (∫ e in C, (fderiv ℝ Φ (q e) (δ e) - ∑ j, fderiv ℝ (Λ j) (z j e) (ζ j e))) 0 := by
  have v := vary (Q := Q × (Fin k → Z)) (Φ := fun x => Φ x.1 - ∑ j, Λ j (x.2 j)) (q := fun e => (q e, fun j => z j e)) (δ := fun e => (δ e, fun j => ζ j e)) hC (cq.prodMk (continuousOn_pi.2 cz)) (cδ.prodMk (continuousOn_pi.2 cζ))
    (fun e he => (ContDiffAt.comp (g := Φ) (f := fun x : Q × (Fin k → Z) => x.1) _ (hΦ e he) contDiffAt_fst).sub (ContDiffAt.sum fun j _ => ContDiffAt.comp (g := Λ j) (f := fun x : Q × (Fin k → Z) => x.2 j) _ (hΛ j e he) (by fun_prop))) h1
  refine v.congr_deriv (setIntegral_congr_fun hC.measurableSet fun e he => ?_)
  have a := HasFDerivAt.comp (g := Φ) (f := fun x : Q × (Fin k → Z) => x.1) (q e, fun j => z j e) ((hΦ e he).differentiableAt (by simp)).hasFDerivAt hasFDerivAt_fst
  have b := fun j => HasFDerivAt.comp (g := Λ j) (f := fun x : Q × (Fin k → Z) => x.2 j) (q e, fun j => z j e) ((hΛ j e he).differentiableAt (by simp)).hasFDerivAt ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin k => Z) j ∘L ContinuousLinearMap.snd ℝ Q _).hasFDerivAt)
  have u := (a.sub (HasFDerivAt.fun_sum (u := Finset.univ) fun j _ => b j)).fderiv
  refine (congrArg (fun L => L (δ e, fun j => ζ j e)) u).trans ?_
  simp only [sub_apply, sum_apply, ContinuousLinearMap.comp_apply]
  rfl

lemma dens_nudge (oJ : IsOpen J) (M : Motion w K J A S) {f : Event → Fld} (hf : LCC3.Bump J f) :
    ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, e 0 ∈ J → LCC11.dens w K (nudge S.F f s) (nudgeL S.l f s) e =
      Act w (hat (raw S.F S.l e + s • look (f e, slop f e))) - ∑ j, Lumq (K j).f ((par1 K S j e, raw1 S.F (spot (S.F.v j) e)) + s • ((0 : ℝ × ℝ × Space), look1 (f (spot (S.F.v j) e)))) := by
  filter_upwards [plain_nudge M hf] with s hs e he
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have df : DifferentiableAt ℝ f e := (hf.1.differentiable (by simp)).differentiableAt
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => half (f z).1.2 i j) e := fun i j => by
    have a : ∀ i j, DifferentiableAt ℝ (fun z => (f z).1.2 i j) e := fun i j => differentiableAt_pi.1 (differentiableAt_pi.1 df.fst.snd i) j
    have q := (DifferentiableAt.fun_add (a i j) (a j i)).mul_const ((2 : ℝ)⁻¹)
    unfold half; simpa only [div_eq_mul_inv] using q
  have dg : ∀ a b, DifferentiableAt ℝ (fun z => (nudge S.F f s).g z a b) e := fun a b => by
    have g := fun a b => (M.g2 he a b).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp only [ng00]; exact (g _ _).add ((df.fst.fst.neg).const_mul s)
    · simp only [ng0s]; exact g _ _
    · simp only [ngs0]; exact g _ _
    · simp only [ngss]; exact (g _ _).add ((dh i j).const_mul s)
  rw [dens_raw w K (F := nudge S.F f s) (nudgeL S.l f s) (nJ.mono fun z hz => hs z hz) dg fun j => hs _ he, raw_nudge M he df s]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  show Lumq (K j).f (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e), raw1 (nudge S.F f s) (spot (S.F.v j) e)) = _
  rw [raw1_nudge]
  congr 1
  refine Prod.ext ?_ rfl
  show par1 K S j e = par1 K S j e + s • (0 : ℝ × ℝ × Space)
  rw [smul_zero, add_zero]

end LCC13
