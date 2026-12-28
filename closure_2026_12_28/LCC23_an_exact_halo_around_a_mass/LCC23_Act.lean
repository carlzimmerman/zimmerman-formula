import LCC22_Act
import LCC23_Sum
/-! THE ACTION of a round world at rest in all of endless space: it does not change to first order when the fields, and the helper, are changed anywhere. The centre needs care: the pieces of the density grow like 1/r there, and are summed all the same. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC22
open LCC1 LCC3 LCC21
open LCC2 hiding far
open LCC13 hiding far
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread)
open LCC10 (hof)
open LCC19.Whole (Big TT Chg Den Mat Mat_cd Den_cd big there see see_eq see1 slo slo_of slo_cont slo_zero see_zero chF chL there_ch g_zero Runs runs_open dens_big tab_bump)

lemma c1_rad {G G' : ℝ → ℝ} (cG : Continuous G') (h : ∀ r, 0 < r → HasDerivAt G (G' r) r) {r : ℝ} (hr : 0 < r) : ContDiffAt ℝ 1 G r := by
  refine contDiffAt_one_iff.2 ⟨fun r => ContinuousLinearMap.smulRight (1 : ℝ →L[ℝ] ℝ) (G' r), Ioi 0, Ioi_mem_nhds hr, ?_, fun r hr => (h r hr).hasFDerivAt⟩
  exact Continuous.continuousOn (by fun_prop)
lemma place_cd : ContDiff ℝ ∞ place := contDiff_euclidean.2 fun i => contDiff_apply ℝ ℝ i.succ
lemma far_cd {e : Event} (h : 0 < far e) : ContDiffAt ℝ 1 far e :=
  ((contDiffAt_norm ℝ (norm_pos_iff.1 h)).comp e place_cd.contDiffAt).of_le (by simp)
lemma still_spot (e : Event) : spot (fun _ => (0 : Space)) e = e := by rw [spot_emb, map_zero, add_zero]
lemma still_dash (e : Event) : dash (fun _ => (0 : Space)) e = 0 := by
  rw [dash_eq (differentiableAt_const _)]; simp

variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
lemma N_cd {r : ℝ} (h : 0 < r) : ContDiffAt ℝ 1 b.N r := c1_rad (by have := E.cN; have := E.cx; fun_prop) E.dN h
lemma B_cd {r : ℝ} (h : 0 < r) : ContDiffAt ℝ 1 b.B r := c1_rad (by have := E.cB; have := E.cu; fun_prop) E.dB h
lemma y_cd {r : ℝ} (h : 0 < r) : ContDiffAt ℝ 1 b.y r := c1_rad (by have := E.cy; have := E.cx; have := E.cz; fun_prop) E.dy h
lemma g_cd {e : Event} (h : 0 < far e) (i j : Fin 4) : ContDiffAt ℝ 1 (fun z => b.story.F.g z i j) e := by
  have n := (N_cd E h).comp e (far_cd h); have B := ((B_cd E h).comp e (far_cd h)).pow 2
  simp only [story_g, sg_apply]
  split_ifs
  · fin_cases i
    · exact (n.pow 2).neg
    · exact B
    · exact B
    · exact B
  · exact contDiffAt_const
lemma g_c (i j : Fin 4) : Continuous fun z => b.story.F.g z i j := by
  have n := E.cN.comp far_c; have B := (E.cB.comp far_c).pow 2
  simp only [story_g, sg_apply]
  split_ifs
  · fin_cases i
    · exact (n.pow 2).neg
    · exact B
    · exact B
    · exact B
  · exact continuous_const
lemma runs0 (e : Event) : Runs (b.story.F.g e) := by
  obtain ⟨n, X⟩ := pos2 E (far e)
  rw [story_g]; exact ⟨sg_neg n X X, sg_i00 n X X⟩
lemma runs_near {J : Set ℝ} {f : Event → Chg} (hf : LCC3.Bump J f) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z, Runs ((chF b.story.F f s).g z) := by
  have key : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z ∈ tsupport f, Runs ((chF b.story.F f s).g z) := by
    refine hf.2.1.isCompact.eventually_forall_of_forall_eventually (x₀ := (0 : ℝ)) (P := fun s z => Runs ((chF b.story.F f s).g z)) fun z hz => ?_
    have cf : Continuous fun q : ℝ × Event => f q.2 := hf.1.continuous.comp continuous_snd
    have c : Continuous fun q : ℝ × Event => (chF b.story.F f q.1).g q.2 := continuous_pi fun i => continuous_pi fun j => by
      show Continuous fun q : ℝ × Event => b.story.F.g q.2 i j + q.1 * (f q.2).1 i j
      exact ((g_c E i j).comp continuous_snd).add (continuous_fst.mul (continuous_apply_apply i j |>.comp cf.fst))
    refine c.continuousAt.eventually_mem (runs_open.mem_nhds ?_)
    show Runs (b.story.F.g z + (0 : ℝ) • Matrix.of (f z).1)
    rw [zero_smul, add_zero]; exact runs0 E z
  filter_upwards [key] with s hs z
  by_cases h : z ∈ tsupport f
  · exact hs z h
  · rw [g_zero _ s (image_eq_zero_of_notMem_tsupport h)]; exact runs0 E z
lemma big_ch {f : Event → Chg} {e : Event} (h : 0 < far e) (df : DifferentiableAt ℝ f e) (s : ℝ) : big (chF b.story.F f s) (chL b.story.l f s) e = big b.story.F b.story.l e + s • see (f e, slo f e) := by
  have key : ∀ {F G : Event → ℝ} (L : Chg →L[ℝ] ℝ), DifferentiableAt ℝ F e → (∀ z, G z = F z + s * L (f z)) → ∀ c, D c G e = D c F e + s * L (slo f e c) := fun {F G} L hF h c => by
    have a : HasD c (fun z => F z + s * L (f z)) (D c F e + s * D c (fun z => L (f z)) e) e := (hof hF).add ((hof (L.differentiableAt.comp e df)).cmul s)
    rw [show G = _ from funext h, a.v, slo_of df]
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  let fs := ContinuousLinearMap.fst; let sn := ContinuousLinearMap.snd
  let pr1 : Fin 4 → Fin 4 → (TT →L[ℝ] ℝ) := fun i j => ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) j ∘L ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => Fin 4 → ℝ) i
  have pg := fun i j : Fin 4 => key (F := fun z => b.story.F.g z i j) (G := fun z => (chF b.story.F f s).g z i j) (pr1 i j ∘L fs ℝ TT _) ((g_cd E h i j).differentiableAt o) (fun z => rfl)
  have py := key (F := b.story.F.y) (G := (chF b.story.F f s).y) (fs ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) (((y_cd E h).comp e (far_cd h)).differentiableAt o) fun z => rfl
  have pn := key (F := b.story.F.nu) (G := (chF b.story.F f s).nu) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) (differentiableAt_const _) fun z => rfl
  have pk := key (F := b.story.F.kap) (G := (chF b.story.F f s).kap) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) (differentiableAt_const _) fun z => rfl
  have pm := key (F := b.story.F.mu) (G := (chF b.story.F f s).mu) (sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) (differentiableAt_const _) fun z => rfl
  have pl := fun i : Fin 3 => key (F := fun z => b.story.l z i) (G := fun z => chL b.story.l f s z i) (EuclideanSpace.proj i ∘L sn ℝ (Space × Space × Space × Space) Space ∘L sn ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ TT _) (differentiableAt_const _) fun z => rfl
  rw [see_eq]
  refine Prod.ext (Prod.ext rfl ?_) (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => py i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pn i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pk i.succ)) (Prod.ext rfl (funext fun i => pm i.succ))))) (Prod.ext rfl ?_))
  · funext c i j; exact pg i j c
  · show spread (chL b.story.l f s) e = spread b.story.l e + s * ∑ i, (slo f e i.succ).2.2.2 i
    unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => pl i i.succ
/-- the density of the world, off the centre -/
lemma dens0 {e : Event} (h : 0 < far e) : LCC11.dens w b.stuff b.story.F b.story.l e = Den w (big b.story.F b.story.l e) - La (b.M (far e)) (b.m (far e)) (there b.story.F e) := by
  rw [dens_big w b.stuff b.story.F b.story.l (g_cd E h) (runs0 E e), Fin.sum_univ_one]
  show _ - Mat 1 ((b.M (far e), b.m (far e), dash (fun _ => (0 : Space)) e), there b.story.F (spot (fun _ => (0 : Space)) e)) = _
  rw [still_spot, still_dash]; rfl
lemma dens_ch {J : Set ℝ} {f : Event → Chg} (hf : LCC3.Bump J f) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, 0 < far e → LCC11.dens w b.stuff (chF b.story.F f s) (chL b.story.l f s) e - LCC11.dens w b.stuff b.story.F b.story.l e =
    1 * (Den w (big b.story.F b.story.l e + s • see (f e, slo f e)) - Den w (big b.story.F b.story.l e))
      - b.M (far e) * (La 1 0 (there b.story.F e + s • see1 (f e)) - La 1 0 (there b.story.F e)) - b.m (far e) * (La 0 1 (there b.story.F e + s • see1 (f e)) - La 0 1 (there b.story.F e)) := by
  filter_upwards [runs_near E hf] with s hs e h
  have df : ContDiffAt ℝ 1 f e := hf.1.contDiffAt.of_le (by simp)
  have a : LCC11.dens w b.stuff (chF b.story.F f s) (chL b.story.l f s) e = Den w (big b.story.F b.story.l e + s • see (f e, slo f e)) - La (b.M (far e)) (b.m (far e)) (there b.story.F e + s • see1 (f e)) := by
    rw [dens_big w b.stuff (chF b.story.F f s) (chL b.story.l f s) (fun i j => ?_) (hs e), big_ch E h (df.differentiableAt (by simp)), Fin.sum_univ_one]
    · show _ - Mat 1 ((b.M (far e), b.m (far e), dash (fun _ => (0 : Space)) e), there (chF b.story.F f s) (spot (fun _ => (0 : Space)) e)) = _
      rw [still_spot, still_dash, there_ch]; rfl
    · show ContDiffAt ℝ 1 (fun z => b.story.F.g z i j + s * (f z).1 i j) e
      exact (g_cd E h i j).add (contDiffAt_const.mul (contDiffAt_pi.1 (contDiffAt_pi.1 df.fst i) j))
  rw [a, dens0 E h, La_split (b.M (far e)) (b.m (far e)) (there b.story.F e + s • see1 (f e)), La_split (b.M (far e)) (b.m (far e)) (there b.story.F e)]
  ring

/-! ### everything stays in a bounded set, off the centre -/
lemma sg_c (i j : Fin 4) : Continuous fun r : ℝ => sg (b.N r) (b.B r ^ 2) (b.B r ^ 2) i j := by
  have n := E.cN; have B := E.cB
  simp only [sg_apply]
  split_ifs
  · fin_cases i
    · exact (n.pow 2).neg
    · exact B.pow 2
    · exact B.pow 2
    · exact B.pow 2
  · exact continuous_const
lemma bB_c : Continuous fun p : ℝ × Space => bB b x u z p.1 p.2 := by
  have n := E.cN; have B := E.cB; have y := E.cy; have hx := E.cx; have hu := E.cu; have hz := E.cz; have hF := E.cF; have Q := E.cQ; have Z := E.cZ; have X := E.cX
  have B0 : ∀ p : ℝ × Space, b.B p.1 ^ 3 ≠ 0 := fun p => pow_ne_zero 3 (E.pos p.1).2.ne'
  have P : Continuous fun p : ℝ × Space => b.P p.1 • p.2 := by simp only [E.P]; fun_prop (disch := assumption)
  have s1 : Continuous fun p : ℝ × Space => ((fun i j => sg (b.N p.1) (b.B p.1 ^ 2) (b.B p.1 ^ 2) i j) : TT) := continuous_pi fun i => continuous_pi fun j => (sg_c E i j).comp continuous_fst
  have s2 : Continuous fun p : ℝ × Space => bk (b.N p.1) (b.B p.1 ^ 2) (fun i => x p.1 * p.2 i) (fun i => -(u p.1 * p.2 i)) := continuous_pi fun c => continuous_pi fun i => continuous_pi fun j => by
    unfold bk
    by_cases q : i = j
    · simp only [q, ite_true]
      fin_cases c <;> fin_cases j <;> simp <;> fun_prop
    · simp only [q, ite_false]; exact continuous_const
  unfold bB rB
  refine (s1.prodMk s2).prodMk (Continuous.prodMk ?_ (Continuous.prodMk (P.prodMk ?_) continuous_const)) <;> fun_prop
lemma there_c : Continuous fun r : ℝ => (((fun i j => sg (b.N r) (b.B r ^ 2) (b.B r ^ 2) i j), b.y r, 0) : TT × ℝ × ℝ) :=
  (continuous_pi fun i => continuous_pi fun j => sg_c E i j).prodMk (E.cy.prodMk continuous_const)
end
end LCC23
