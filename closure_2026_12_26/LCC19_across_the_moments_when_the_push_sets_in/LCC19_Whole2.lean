import LCC19_Whole
import LCC19_Cut
import LCC13_Slip
/-! THE FIRST CHANGE OF THE ACTION under any smooth bounded change of all fields but the places of matter, all ten parts of the metric free: a sum over space-time of what is read of the change and of its slopes. Only what `Fits` asks is used. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Whole
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 hof mix real_det)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- all fields changed by s times f, but for the places of matter -/
noncomputable def chF (F : World k) (f : Event → Chg) (s : ℝ) : World k where
  g e := F.g e + s • Matrix.of (f e).1
  y e := F.y e + s * (f e).2.1.1
  nu e := F.nu e + s * (f e).2.1.2.1
  kap e := F.kap e + s * (f e).2.1.2.2.1
  mu e := F.mu e + s * (f e).2.1.2.2.2
  P e := F.P e + s • (f e).2.2.1.1
  Q e := F.Q e + s • (f e).2.2.1.2.1
  Z e := F.Z e + s • (f e).2.2.1.2.2.1
  Xi e := F.Xi e + s • (f e).2.2.1.2.2.2
  v := F.v
noncomputable def chL (l : Event → Space) (f : Event → Chg) (s : ℝ) (e : Event) : Space := l e + s • (f e).2.2.2

/-- what the action reads of a change and of its slopes -/
noncomputable def see : Chg × (Fin 4 → Chg) →L[ℝ] Big :=
  { toFun := fun p => ((p.1.1, fun c => (p.2 c).1), ((p.1.2.1.1, fun i => (p.2 i.succ).2.1.1), (p.1.2.1.2.1, fun i => (p.2 i.succ).2.1.2.1), (p.1.2.1.2.2.1, fun i => (p.2 i.succ).2.1.2.2.1), (p.1.2.1.2.2.2, fun i => (p.2 i.succ).2.1.2.2.2)), p.1.2.2.1, ∑ i, (p.2 i.succ).2.2.2 i)
    map_add' := fun p p' => by
      refine Prod.ext rfl (Prod.ext rfl (Prod.ext rfl ?_))
      simp only [Prod.snd_add, Pi.add_apply, PiLp.add_apply, Finset.sum_add_distrib]
    map_smul' := fun r p => by
      refine Prod.ext rfl (Prod.ext rfl (Prod.ext rfl ?_))
      simp only [Prod.smul_snd, Pi.smul_apply, PiLp.smul_apply, smul_eq_mul, Finset.mul_sum, RingHom.id_apply]
    cont := by fun_prop }
lemma see_eq (p : Chg × (Fin 4 → Chg)) : see p = ((p.1.1, fun c => (p.2 c).1), ((p.1.2.1.1, fun i => (p.2 i.succ).2.1.1), (p.1.2.1.2.1, fun i => (p.2 i.succ).2.1.2.1), (p.1.2.1.2.2.1, fun i => (p.2 i.succ).2.1.2.2.1), (p.1.2.1.2.2.2, fun i => (p.2 i.succ).2.1.2.2.2)), p.1.2.2.1, ∑ i, (p.2 i.succ).2.2.2 i) := rfl
noncomputable def see1 : Chg →L[ℝ] TT × ℝ × ℝ :=
  { toFun := fun f => (f.1, f.2.1.1, f.2.1.2.2.1)
    map_add' := fun _ _ => rfl
    map_smul' := fun _ _ => rfl
    cont := by fun_prop }
lemma see1_eq (f : Chg) : see1 f = (f.1, f.2.1.1, f.2.1.2.2.1) := rfl
/-- all slopes of a change -/
noncomputable def slo (f : Event → Chg) (e : Event) (c : Fin 4) : Chg := fderiv ℝ f e (Pi.single c 1)
lemma slo_of {f : Event → Chg} {e : Event} (h : DifferentiableAt ℝ f e) (L : Chg →L[ℝ] ℝ) (c : Fin 4) : D c (fun z => L (f z)) e = L (slo f e c) :=
  congrArg (fun M => M (Pi.single c 1)) (L.hasFDerivAt.comp e h.hasFDerivAt).fderiv
lemma slo_cont {f : Event → Chg} (h : ContDiff ℝ ∞ f) : Continuous (slo f) := continuous_pi fun _ => ((h.continuous_fderiv (by simp)).clm_apply continuous_const)
lemma slo_zero {f : Event → Chg} {e : Event} (h : f =ᶠ[𝓝 e] fun _ => 0) : slo f e = 0 := by
  funext c; unfold slo; rw [h.fderiv_eq]; simp
lemma see_zero : see ((0 : Chg), (0 : Fin 4 → Chg)) = 0 := ContinuousLinearMap.map_zero see

/-! ### what `Fits` gives -/
section fits
variable (M : Fits w J A S)
include M
lemma n1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 S.N e := M.N.1 e he
lemma h1 {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.h z i j) e := (contDiffAt_pi.1 (contDiffAt_pi.1 (M.h.1 e he) i) j).of_le (by norm_num)
lemma l1 {e : Event} (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.l z i) e := contDiffAt_euclidean.1 (M.l e he) i
lemma g00 (e : Event) : S.F.g e 0 0 = -(S.N e) ^ 2 := by rw [M.told]; simp
lemma gss (e : Event) (i j : Fin 3) : S.F.g e i.succ j.succ = S.h e i j := by rw [M.told]; simp
lemma g0s (e : Event) (i : Fin 3) : S.F.g e 0 i.succ = 0 := by rw [M.told]; simp
lemma gs0 (e : Event) (i : Fin 3) : S.F.g e i.succ 0 = 0 := by rw [M.told]; simp
lemma g1 {e : Event} (he : e 0 ∈ J) (a b : Fin 4) : ContDiffAt ℝ 1 (fun z => S.F.g z a b) e := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [g00 M]; exact ((n1 M he).pow 2).neg
  · simp only [g0s M]; exact contDiffAt_const
  · simp only [gs0 M]; exact contDiffAt_const
  · simp only [gss M]; exact h1 M he i j
lemma runs {e : Event} (he : e 0 ∈ J) : Runs (S.F.g e) := by
  have d := real_det (M.h.2 e he); have n := M.N.2 e he
  rw [M.told]
  refine ⟨?_, ?_⟩
  · rw [LCC10.mix_det]; have := mul_pos (pow_pos n 2) d; linarith
  · rw [LCC10.mix_inv n.ne' 0 (LCC10.qi_inv d), LCC10.inm00]; have := inv_pos.2 (pow_pos n 2); linarith
lemma real {e : Event} (he : e 0 ∈ J) : Real3 fun i j => S.F.g e i.succ j.succ := by
  have : (fun i j => S.F.g e i.succ j.succ) = S.h e := by funext i j; exact gss M e i j
  rw [this]; exact M.h.2 e he
lemma den_cd {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (Den w) (big S.F S.l e) := Den_cd (x := big S.F S.l e) (runs M he) (real M he) (M.thr e he)
lemma mat_cd {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContDiffAt ℝ 1 (Mat (K j).f) (par1 K S j e, there S.F (spot (S.F.v j) e)) := by
  refine Mat_cd _ (z := (par1 K S j e, there S.F (spot (S.F.v j) e))) (runs M (e := spot (S.F.v j) e) he) ?_
  have s := M.slow j e he
  show 0 < -pair (S.F.g (spot (S.F.v j) e)) (Fin.cons 1 fun i : Fin 3 => dash (S.F.v j) e i) (Fin.cons 1 fun i : Fin 3 => dash (S.F.v j) e i)
  have p : pair (S.F.g (spot (S.F.v j) e)) (Fin.cons 1 fun i : Fin 3 => dash (S.F.v j) e i) (Fin.cons 1 fun i : Fin 3 => dash (S.F.v j) e i)
      = -(S.N (spot (S.F.v j) e)) ^ 2 + ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e := by
    simp only [pair, Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, g00 M, g0s M, gs0 M, gss M, dash]
    simp only [Fin.sum_univ_three]; ring
  rw [p]; linarith
lemma vc {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (S.F.v j) e := ((M.v j).1 e he).continuousAt
lemma spot_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (spot (S.F.v j)) e := by
  have : spot (S.F.v j) = fun e => e + emb (S.F.v j e) := funext fun e => spot_emb _ _
  rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp (vc M he j))
lemma dash_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (dash (S.F.v j)) e :=
  (PiLp.continuous_toLp 2 _).continuousAt.comp (continuousAt_pi.2 fun i => ((M.v j).2 i e he).continuousAt)
lemma glue_v (j : Fin k) : Glued A (S.F.v j) := M.glued.2.2.2.2.2.2.2.2.2.2.2 j
lemma par_ca (hK : Stuff K A) {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (par1 K S j) e :=
  ((hK.smooth j).1.comp place_cont).continuousAt.prodMk (((hK.smooth j).2.comp place_cont).continuousAt.prodMk (dash_ca M he j))
lemma big_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (big S.F S.l) e := by
  have g := fun a b => (g1 M he a b).continuousAt
  have dg := fun a b c => D_ca (g1 M he a b) c
  have sp : ContinuousAt (spread S.l) e := by
    unfold LCC9.spread; exact tendsto_finsetSum _ fun i _ => D_ca (l1 M he i) i.succ
  have pr : ∀ {f : Event → ℝ}, ContDiffAt ℝ 1 f e → ContinuousAt (nb f) e := fun h => h.continuousAt.prodMk (continuousAt_pi.2 fun i => D_ca h i.succ)
  exact ((continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => g a b).prodMk (continuousAt_pi.2 fun c => continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => dg a b c)).prodMk
    (((pr (M.y e he)).prodMk ((pr (M.even.1 e he)).prodMk ((pr (M.even.2.1 e he)).prodMk (pr (M.even.2.2 e he))))).prodMk (((M.P e he).prodMk ((M.keep.1 e he).continuousAt.prodMk ((M.keep.2.1 e he).continuousAt.prodMk (M.keep.2.2 e he).continuousAt))).prodMk sp))
lemma there_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (there S.F) e :=
  (continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => (g1 M he a b).continuousAt).prodMk ((M.y e he).continuousAt.prodMk (M.even.2.1 e he).continuousAt)
lemma mat_ca (hK : Stuff K A) {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (fun e => (par1 K S j e, there S.F (spot (S.F.v j) e))) e :=
  (par_ca M hK he j).prodMk (ContinuousAt.comp (g := there S.F) (f := spot (S.F.v j)) (there_ca M (e := spot (S.F.v j) e) he) (spot_ca M he j))
lemma dden_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (fun e => fderiv ℝ (Den w) (big S.F S.l e)) e :=
  ContinuousAt.comp (g := fderiv ℝ (Den w)) (f := big S.F S.l) (((den_cd M he).fderiv_right (m := 0) (by simp)).continuousAt) (big_ca M he)
lemma dmat_ca (hK : Stuff K A) {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (fun e => fderiv ℝ (Mat (K j).f) (par1 K S j e, there S.F (spot (S.F.v j) e))) e :=
  ContinuousAt.comp (g := fderiv ℝ (Mat (K j).f)) (f := fun e => (par1 K S j e, there S.F (spot (S.F.v j) e))) (((mat_cd M he j).fderiv_right (m := 0) (by simp)).continuousAt) (mat_ca M hK he j)
/-- the bounded piece of space-time where a bounded change is felt -/
lemma felt (hA : 0 < A) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (hf : LCC3.Bump J f) :
    ∃ C : Set Event, IsCompact C ∧ (∀ e ∈ C, e 0 ∈ J) ∧ ∀ e, e ∉ C → (f =ᶠ[𝓝 e] fun _ => 0) ∧ ∀ j, f (spot (S.F.v j) e) = 0 := by
  have cs := hf.2.1.isCompact
  let I : Set ℝ := (fun e : Event => e 0) '' tsupport f
  have cI : IsCompact I := cs.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hf.2.2 e h
  obtain ⟨R, hR⟩ := cs.exists_bound_of_continuousOn (f := fun e : Event => e) continuousOn_id
  choose B B0 hB using fun j => glued_bdd hA cI IJ (f := S.F.v j) (fun e he => vc M he j) (glue_v M j)
  have R0 : ∀ e ∈ tsupport f, ∀ i : Fin 3, |e i.succ| ≤ R := fun e he i => (norm_le_pi_norm e i.succ).trans (hR e he)
  have BB : ∀ j, B j ≤ ∑ j, B j := fun j => Finset.single_le_sum (f := B) (fun j _ => B0 j) (Finset.mem_univ j)
  have B1 : 0 ≤ ∑ j, B j := Finset.sum_nonneg fun j _ => B0 j
  refine ⟨room I (R + ∑ j, B j), room_compact cI _, fun e he => IJ he.1, fun e he => ?_⟩
  by_cases h : e 0 ∈ I
  · have : ¬ ∀ i : Fin 3, |e i.succ| ≤ R + ∑ j, B j := fun q => he ⟨h, q⟩
    push Not at this
    obtain ⟨i, hi⟩ := this
    refine ⟨near0 fun q => ?_, fun j => image_eq_zero_of_notMem_tsupport fun q => ?_⟩
    · linarith [R0 e q i]
    · have a := R0 _ q i
      have b : |S.F.v j e i| ≤ B j := (PiLp.norm_apply_le (S.F.v j e) i).trans (hB j e h)
      rw [spot_place] at a
      have := abs_sub_abs_le_abs_sub (e i.succ) (-(S.F.v j e i)); rw [sub_neg_eq_add, abs_neg] at this
      linarith [BB j]
  · exact ⟨near0 fun q => h ⟨e, q, rfl⟩, fun j => image_eq_zero_of_notMem_tsupport fun q => h ⟨_, q, spot_time _ e⟩⟩
end fits

/-! ### a small change leaves the clock running -/
lemma runs_iff (g : Tab) : Runs g ↔ g.det < 0 ∧ 0 < g.adjugate 0 0 := by
  unfold Runs; refine and_congr_right fun d => ?_
  rw [Matrix.inv_def, Ring.inverse_eq_inv', Matrix.smul_apply, smul_eq_mul]
  have q : g.det⁻¹ < 0 := inv_lt_zero.2 d
  constructor
  · intro h; by_contra z; push Not at z; nlinarith [mul_nonneg_of_nonpos_of_nonpos q.le z]
  · intro h; exact mul_neg_of_neg_of_pos q h
lemma runs_open : IsOpen {g : Tab | Runs g} := by
  simp only [runs_iff]
  exact (isOpen_lt continuous_id.matrix_det continuous_const).inter (isOpen_lt continuous_const (continuous_id.matrix_adjugate.matrix_elem 0 0))
lemma g_zero (F : World k) {f : Event → Chg} (s : ℝ) {z : Event} (h : f z = 0) : (chF F f s).g z = F.g z := by
  show F.g z + s • Matrix.of (f z).1 = F.g z
  rw [h]; ext a b; show F.g z a b + s * 0 = F.g z a b; ring
lemma runs_near (M : Fits w J A S) {f : Event → Chg} (hf : LCC3.Bump J f) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z, z 0 ∈ J → Runs ((chF S.F f s).g z) := by
  have key : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z ∈ tsupport f, Runs ((chF S.F f s).g z) := by
    refine hf.2.1.isCompact.eventually_forall_of_forall_eventually (x₀ := (0 : ℝ)) (P := fun s z => Runs ((chF S.F f s).g z)) fun z hz => ?_
    have zJ := hf.2.2 z hz
    have g : ∀ a b, ContinuousAt (fun q : ℝ × Event => S.F.g q.2 a b) (0, z) := fun a b => ContinuousAt.comp (g := fun z => S.F.g z a b) (f := fun q : ℝ × Event => q.2) (g1 M zJ a b).continuousAt continuousAt_snd
    have cf : ContinuousAt (fun q : ℝ × Event => f q.2) (0, z) := (hf.1.continuous.comp continuous_snd).continuousAt
    have c : ContinuousAt (fun q : ℝ × Event => (chF S.F f q.1).g q.2) (0, z) := continuousAt_pi.2 fun a => continuousAt_pi.2 fun b => by
      show ContinuousAt (fun q : ℝ × Event => S.F.g q.2 a b + q.1 * (f q.2).1 a b) (0, z)
      exact (g a b).add (continuousAt_fst.mul (continuousAt_pi.1 (continuousAt_pi.1 cf.fst a) b))
    refine c.eventually_mem (runs_open.mem_nhds ?_)
    show Runs (S.F.g z + (0 : ℝ) • Matrix.of (f z).1)
    rw [zero_smul, add_zero]; exact runs M zJ
  filter_upwards [key] with s hs z hz
  by_cases h : z ∈ tsupport f
  · exact hs z h
  · rw [g_zero S.F s (image_eq_zero_of_notMem_tsupport h)]; exact runs M hz

/-! ### the density along a change -/
lemma far (w : Law) (K : Fin k → Kind) {F : World k} {l : Event → Space} {f : Event → Chg} {e : Event} (hf : f =ᶠ[𝓝 e] fun _ => 0) (hs : ∀ j, f (spot (F.v j) e) = 0) (s : ℝ) :
    LCC11.dens w K (chF F f s) (chL l f s) e = LCC11.dens w K F l e := by
  have hg : (chF F f s).g =ᶠ[𝓝 e] F.g := hf.mono fun y hy => g_zero F s hy
  have sl : slopes (chF F f s).g e = slopes F.g e := by funext c i j; exact D_near (hg.mono fun y hy => by simp only [hy]) c
  have L : spread (chL l f s) e = spread l e := by
    unfold LCC9.spread; exact Finset.sum_congr rfl fun i _ => D_near (hf.mono fun y hy => by simp [chL, hy]) _
  have D9 : LCC9.dens { w with lam := 0 } K (chF F f s) e = LCC9.dens { w with lam := 0 } K F e := by
    have h0 := hf.self_of_nhds
    refine LCC10.dens9_local hg ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ (fun j => Eventually.of_forall fun _ => rfl) (fun j => ⟨g_zero F s (hs j), ?_, ?_⟩)
    · exact hf.mono fun y hy => by simp [chF, hy]
    · exact hf.mono fun y hy => by simp [chF, hy]
    · exact hf.mono fun y hy => by simp [chF, hy]
    · exact hf.mono fun y hy => by simp [chF, hy]
    · simp [chF, h0]
    · simp [chF, h0]
    · simp [chF, h0]
    · simp [chF, h0]
    · simp [chF, hs j]
    · simp [chF, hs j]
  unfold LCC11.dens LCC11.lift
  rw [D9, sl, L, hg.self_of_nhds]
lemma there_ch (F : World k) (f : Event → Chg) (s : ℝ) (z : Event) : there (chF F f s) z = there F z + s • see1 (f z) := rfl
lemma big_ch (M : Fits w J A S) {f : Event → Chg} {e : Event} (he : e 0 ∈ J) (df : DifferentiableAt ℝ f e) (s : ℝ) : big (chF S.F f s) (chL S.l f s) e = big S.F S.l e + s • see (f e, slo f e) := by
  have key : ∀ {F G : Event → ℝ} (L : Chg →L[ℝ] ℝ), DifferentiableAt ℝ F e → (∀ z, G z = F z + s * L (f z)) → ∀ c, D c G e = D c F e + s * L (slo f e c) := fun {F G} L hF h c => by
    have a : HasD c (fun z => F z + s * L (f z)) (D c F e + s * D c (fun z => L (f z)) e) e := (hof hF).add ((hof (L.differentiableAt.comp e df)).cmul s)
    rw [show G = _ from funext h, a.v, slo_of df]
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  let fs := ContinuousLinearMap.fst; let sn := ContinuousLinearMap.snd
  let pr1 : Fin 4 → Fin 4 → (TT →L[ℝ] ℝ) := fun i j => ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) j ∘L ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => Fin 4 → ℝ) i
  have pg := fun a b : Fin 4 => key (F := fun z => S.F.g z a b) (G := fun z => (chF S.F f s).g z a b) (pr1 a b ∘L fs ℝ TT _) ((g1 M he a b).differentiableAt o) (fun z => rfl)
  have py := key (F := S.F.y) (G := (chF S.F f s).y) (fs ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) ((M.y e he).differentiableAt o) fun z => rfl
  have pn := key (F := S.F.nu) (G := (chF S.F f s).nu) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) ((M.even.1 e he).differentiableAt o) fun z => rfl
  have pk := key (F := S.F.kap) (G := (chF S.F f s).kap) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) ((M.even.2.1 e he).differentiableAt o) fun z => rfl
  have pm := key (F := S.F.mu) (G := (chF S.F f s).mu) (sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) ((M.even.2.2 e he).differentiableAt o) fun z => rfl
  have pl := fun i : Fin 3 => key (F := fun z => S.l z i) (G := fun z => chL S.l f s z i) (EuclideanSpace.proj i ∘L sn ℝ (Space × Space × Space × Space) Space ∘L sn ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) ((l1 M he i).differentiableAt o) fun z => rfl
  rw [see_eq]
  refine Prod.ext (Prod.ext rfl ?_) (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => py i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pn i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pk i.succ)) (Prod.ext rfl (funext fun i => pm i.succ))))) (Prod.ext rfl ?_))
  · funext c a b; exact pg a b c
  · show spread (chL S.l f s) e = spread S.l e + s * ∑ i, (slo f e i.succ).2.2.2 i
    unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => pl i i.succ
lemma dens_ch (M : Fits w J A S) {f : Event → Chg} (hf : LCC3.Bump J f) :
    ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, e 0 ∈ J → LCC11.dens w K (chF S.F f s) (chL S.l f s) e =
      Den w (big S.F S.l e + s • see (f e, slo f e)) - ∑ j, Mat (K j).f ((par1 K S j e, there S.F (spot (S.F.v j) e)) + s • ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e)))) := by
  filter_upwards [runs_near M hf] with s hs e he
  have df : ContDiffAt ℝ 1 f e := hf.1.contDiffAt.of_le (by simp)
  rw [dens_big w K (chF S.F f s) (chL S.l f s) (fun a b => ?_) (hs e he), big_ch M he (df.differentiableAt (by simp))]
  · congr 1
    refine Finset.sum_congr rfl fun j _ => ?_
    show Mat (K j).f (par1 K S j e, there (chF S.F f s) (spot (S.F.v j) e)) = _
    rw [there_ch]
    congr 1
    refine Prod.ext ?_ rfl
    show par1 K S j e = par1 K S j e + s • (0 : ℝ × ℝ × Space)
    rw [smul_zero, add_zero]
  · show ContDiffAt ℝ 1 (fun z => S.F.g z a b + s * (f z).1 a b) e
    exact (g1 M he a b).add (contDiffAt_const.mul (contDiffAt_pi.1 (contDiffAt_pi.1 df.fst a) b))

/-- the first change, event by event; and the part of it that a cut-off's slope in time brings -/
noncomputable def Ia (w : Law) (K : Fin k → Kind) (S : Story k) (f : Event → Chg) (e : Event) : ℝ :=
  fderiv ℝ (Den w) (big S.F S.l e) (see (f e, slo f e)) - ∑ j, fderiv ℝ (Mat (K j).f) (par1 K S j e, there S.F (spot (S.F.v j) e)) ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e)))
noncomputable def Ba (w : Law) (S : Story k) (f : Event → Chg) (e : Event) : ℝ := fderiv ℝ (Den w) (big S.F S.l e) (see ((0 : Chg), Pi.single 0 (f e)))

section first
variable (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S) {f : Event → Chg} (hf : LCC3.Bump J f)
include hA hK M hf
lemma Ia_nice : Continuous (Ia w K S f) ∧ HasCompactSupport (Ia w K S f) := by
  obtain ⟨C, cC, CJ, C0⟩ := felt M hA hf
  have z : ∀ e, e ∉ C → Ia w K S f e = 0 := fun e he => by
    unfold Ia; rw [slo_zero (C0 e he).1, (C0 e he).1.self_of_nhds, see_zero, map_zero, zero_sub, neg_eq_zero]
    exact Finset.sum_eq_zero fun j _ => by rw [(C0 e he).2 j, map_zero]; exact map_zero _
  refine ⟨continuous_iff_continuousAt.2 fun e => ?_, HasCompactSupport.intro cC z⟩
  by_cases h : e ∈ C
  · have eJ := CJ e h
    refine ((dden_ca M eJ).clm_apply (see.continuous.comp (hf.1.continuous.prodMk (slo_cont hf.1))).continuousAt).sub (tendsto_finsetSum _ fun j _ => ?_)
    exact (dmat_ca M hK eJ j).clm_apply (continuousAt_const.prodMk (see1.continuous.continuousAt.comp (f := fun e => f (spot (S.F.v j) e)) (hf.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (spot_ca M eJ j))))
  · exact continuousAt_const.congr (by filter_upwards [cC.isClosed.isOpen_compl.mem_nhds h] with y hy using (z y hy).symm)
omit hA hK in
lemma Ba_nice : Continuous (Ba w S f) ∧ HasCompactSupport (Ba w S f) := by
  have z : ∀ e, e ∉ tsupport f → Ba w S f e = 0 := fun e he => by
    unfold Ba; rw [image_eq_zero_of_notMem_tsupport he, Pi.single_zero, see_zero, map_zero]
  refine ⟨continuous_iff_continuousAt.2 fun e => ?_, HasCompactSupport.intro hf.2.1.isCompact z⟩
  by_cases h : e ∈ tsupport f
  · have p : Continuous fun e : Event => (Pi.single 0 (f e) : Fin 4 → Chg) := continuous_pi fun c => by
      by_cases hc : c = 0
      · subst hc; simpa using hf.1.continuous
      · simp only [Pi.single_eq_of_ne hc]; exact continuous_const
    have q : Continuous fun e : Event => see ((0 : Chg), (Pi.single 0 (f e) : Fin 4 → Chg)) := see.continuous.comp (continuous_const.prodMk p)
    exact (dden_ca M (hf.2.2 e h)).clm_apply q.continuousAt
  · exact continuousAt_const.congr (by filter_upwards [(isClosed_tsupport f).isOpen_compl.mem_nhds h] with y hy using (z y hy).symm)
/-- THE FIRST CHANGE OF THE ACTION -/
theorem first_all : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F f s) (chL S.l f s)) (∫ e, Ia w K S f e) 0 := by
  obtain ⟨C, cC, CJ, C0⟩ := felt M hA hf
  have v := vary2 (Φ := Den w) (Λ := fun j => Mat (K j).f) (q := big S.F S.l) (δ := fun e => see (f e, slo f e)) (z := fun j e => (par1 K S j e, there S.F (spot (S.F.v j) e))) (ζ := fun j e => ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e))))
    (f := fun s e => LCC11.dens w K (chF S.F f s) (chL S.l f s) e - LCC11.dens w K S.F S.l e) cC (fun e he => (big_ca M (CJ e he)).continuousWithinAt) (see.continuous.comp (hf.1.continuous.prodMk (slo_cont hf.1))).continuousOn
    (fun j e he => (mat_ca M hK (CJ e he) j).continuousWithinAt)
    (fun j e he => (continuousAt_const.prodMk (see1.continuous.continuousAt.comp (f := fun e => f (spot (S.F.v j) e)) (hf.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (spot_ca M (CJ e he) j)))).continuousWithinAt)
    (fun e he => den_cd M (CJ e he)) (fun j e he => mat_cd M (CJ e he) j) (by
      filter_upwards [dens_ch (K := K) M hf] with s hs e
      refine ⟨fun he => ?_, fun he => ?_⟩
      · have eJ := CJ e he
        rw [hs e eJ, dens_big w K S.F S.l (g1 M eJ) (runs M eJ)]; rfl
      · rw [far w K (C0 e he).1 (C0 e he).2 s, sub_self])
  refine v.congr_deriv ?_
  exact setIntegral_eq_integral_of_forall_compl_eq_zero (f := Ia w K S f) fun e he => by
    unfold Ia; rw [slo_zero (C0 e he).1, (C0 e he).1.self_of_nhds, see_zero, map_zero, zero_sub, neg_eq_zero]
    exact Finset.sum_eq_zero fun j _ => by rw [(C0 e he).2 j, map_zero]; exact map_zero _
end first
end LCC19.Whole
