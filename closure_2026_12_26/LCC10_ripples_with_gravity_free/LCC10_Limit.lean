import LCC10_Expand
/-! S2: the action of small and short ripples is the limit of the whole action. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb spot_emb dens_local)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-! ### tools -/
section tools
/-- what comes evenly is continuous -/
lemma lim_cont {ι X : Type*} [TopologicalSpace X] {R : ι → X → ℝ} {R0 : X → ℝ} {F : Filter ι} [F.NeBot] {Ks : Set X} (h : ∀ x ∈ Ks, Tendsto (fun q : ι × X => R q.1 q.2) (F ×ˢ 𝓝[Ks] x) (𝓝 (R0 x))) : ContinuousOn R0 Ks := by
  intro x hx
  refine Metric.tendsto_nhds.2 fun ε hε => ?_
  have a := Metric.tendsto_nhds.1 (h x hx) (ε / 2) (half_pos hε)
  have a' : ∀ᶠ y in 𝓝[Ks] x, ∀ᶠ n in F, dist (R n y) (R0 x) < ε / 2 := (Filter.eventually_swap_iff.1 a).curry
  filter_upwards [a', self_mem_nhdsWithin] with y hy hyK
  have t : Tendsto (fun n => R n y) F (𝓝 (R0 y)) := (h y hyK).comp (tendsto_id.prodMk (tendsto_const_pure.mono_right (pure_le_nhdsWithin hyK)))
  have := le_of_tendsto (t.dist tendsto_const_nhds) (hy.mono fun n hn => hn.le)
  linarith

variable {C : Set Event}
/-- sums of slopes give nothing when the fields differ only in a bounded piece -/
lemma net0 {F F' : Fin 4 → Event → ℝ} (hC : IsCompact C) (h : ∀ c, ∀ e ∈ C, ContDiffAt ℝ 1 (F c) e) (h' : ∀ c, ∀ e ∈ C, ContDiffAt ℝ 1 (F' c) e) (off : ∀ c, ∀ e ∉ C, F' c e = F c e) :
    Integrable (fun e => ∑ c, D c (F' c) e - ∑ c, D c (F c) e) ∧ ∫ e, (∑ c, D c (F' c) e - ∑ c, D c (F c) e) = 0 := by
  have g := fun c => glue (f := fun e => F' c e - F c e) (n := 1) (U := C) hC Subset.rfl (fun e he => (h' c e he).sub (h c e he)) (fun e he => by simp [off c e he])
  have n := fun c : Fin 4 => no_net (μ := volume) (g c).1 (g c).2 (Pi.single c 1)
  have e : (fun e => ∑ c, D c (F' c) e - ∑ c, D c (F c) e) = fun e => ∑ c : Fin 4, fderiv ℝ (fun e => F' c e - F c e) e (Pi.single c 1) := by
    funext e; rw [← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun c _ => ?_
    by_cases he : e ∈ C
    · exact (((hof ((h' c e he).differentiableAt (by simp))).sub (hof ((h c e he).differentiableAt (by simp)))).v (c := c)).symm
    · have o : ∀ᶠ z in 𝓝 e, z ∉ C := hC.isClosed.isOpen_compl.mem_nhds he
      have z : fderiv ℝ (fun e => F' c e - F c e) e = 0 := by
        rw [(show (fun e => F' c e - F c e) =ᶠ[𝓝 e] fun _ => 0 from o.mono fun z hz => by simp only [off c z hz, sub_self]).fderiv_eq]; simp
      rw [z, D_near (o.mono fun z hz => off c z hz) c]; simp
  rw [e]
  exact ⟨integrable_finsetSum _ fun c _ => (n c).1, by rw [integral_finsetSum _ fun c _ => (n c).1]; exact Finset.sum_eq_zero fun c _ => (n c).2⟩

lemma int_back (x0 : Space) {l : ℝ} (hl : 0 < l) {f : Event → ℝ} (h : Integrable f) : Integrable fun ξ => f (back x0 l ξ) := by
  have dt : (backL l).det = l ^ 5 := by
    have : ((backL l : Event →L[ℝ] Event) : Event →ₗ[ℝ] Event) = Matrix.toLin' (Matrix.diagonal (zoom l)) := by
      ext v c; simp only [ContinuousLinearMap.coe_coe, backL, ContinuousLinearMap.coe_pi', LinearMap.comp_apply, LinearMap.single_apply, FunLike.coe_smul, Pi.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Matrix.toLin'_apply, Matrix.mulVec_diagonal]
    rw [ContinuousLinearMap.det, this, LinearMap.det_toLin', Matrix.det_diagonal, Fin.prod_univ_succ]; simp; ring
  have im : back x0 l '' univ = univ := by rw [image_univ]; exact range_eq_univ.2 fun e => ⟨_, back_glass x0 hl.ne' e⟩
  have inj : InjOn (back x0 l) univ := fun a _ b _ h => by rw [← glass_back x0 hl.ne' a, h, glass_back x0 hl.ne']
  have k := integrableOn_image_iff_integrableOn_abs_det_fderiv_smul volume MeasurableSet.univ (fun ξ _ => (back_d x0 l ξ).hasFDerivWithinAt) inj f
  rw [im] at k
  have k' := k.1 h.integrableOn
  simp only [dt, abs_of_pos (pow_pos hl 5), smul_eq_mul, integrableOn_univ] at k'
  have := k'.const_mul (l ^ 5)⁻¹
  refine this.congr (ae_of_all _ fun ξ => ?_)
  have := (pow_pos hl 5).ne'
  simp only; field_simp

/-- a piece of space-time, and all places within 1 of it at the same time -/
def fat (C : Set Event) : Set Event := (fun q : Event × (Fin 3 → ℝ) => (Fin.cons (q.1 0) fun i : Fin 3 => q.1 i.succ + q.2 i : Event)) '' (C ×ˢ Metric.closedBall 0 1)
lemma fat_compact (hC : IsCompact C) : IsCompact (fat C) := by
  refine (hC.prod (isCompact_closedBall _ _)).image (continuous_pi fun c => ?_)
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [Fin.cons_zero]; fun_prop
  · simp only [Fin.cons_succ]; fun_prop
lemma fat_sub : C ⊆ fat C := fun e he => ⟨(e, 0), ⟨he, by simp⟩, by funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp⟩
lemma fat_time {J : Set ℝ} (h : C ⊆ {e | e 0 ∈ J}) : fat C ⊆ {e | e 0 ∈ J} := by rintro _ ⟨⟨e, z⟩, ⟨he, _⟩, rfl⟩; exact (h he : e 0 ∈ J)
lemma fat_spot {v : Event → Space} {ξ : Event} (h : ξ ∉ fat C) (hv : ‖v ξ‖ ≤ 1) : spot v ξ ∉ C := fun hc => h ⟨(spot v ξ, fun i => -v ξ i), ⟨hc, by
  rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg zero_le_one]
  exact fun i => by rw [norm_neg]; exact (PiLp.norm_apply_le (v ξ) i).trans hv⟩, by
  funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp [spot]⟩

variable {k : ℕ} {w : Law} {K : Fin k → Kind}
/-- the density on record reads the fields near e and where the bits of e stand -/
lemma dens9_local {F F' : World k} {e : Event} (hg : F'.g =ᶠ[𝓝 e] F.g) (hy : F'.y =ᶠ[𝓝 e] F.y) (hn : F'.nu =ᶠ[𝓝 e] F.nu) (hk : F'.kap =ᶠ[𝓝 e] F.kap) (hm : F'.mu =ᶠ[𝓝 e] F.mu)
    (hP : F'.P e = F.P e) (hQ : F'.Q e = F.Q e) (hZ : F'.Z e = F.Z e) (hX : F'.Xi e = F.Xi e) (hv : ∀ j, F'.v j =ᶠ[𝓝 e] F.v j)
    (hs : ∀ j, F'.g (spot (F.v j) e) = F.g (spot (F.v j) e) ∧ F'.y (spot (F.v j) e) = F.y (spot (F.v j) e) ∧ F'.kap (spot (F.v j) e) = F.kap (spot (F.v j) e)) :
    LCC9.dens w K F' e = LCC9.dens w K F e := by
  have L : ∀ V, LCC9.lift F'.g V e = LCC9.lift F.g V e := fun V => by
    unfold LCC9.lift along; rw [hg.self_of_nhds]; congr 1
    exact Finset.sum_congr rfl fun i _ => by rw [D_near (F := fun z => lapse (F.g z)) (F' := fun z => lapse (F'.g z)) (hg.mono fun z hz => by simp only [hz])]
  unfold LCC9.dens
  rw [dens_local hg hy hn hk hm hP hQ hZ hX hv hs, L, L, hg.self_of_nhds, hy.self_of_nhds, hk.self_of_nhds, hP, hQ]
end tools

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {H : Home} {x0 : Space} {R : ℝ} {b : Space} {G G' : Rip k} {J : Set ℝ} {C : Set Event} {l r : ℝ} {ξ : Event}
/-- G' is G off C -/
def Same (C : Set Event) (G G' : Rip k) : Prop := ∀ e, e ∉ C → G'.a e = G.a e ∧ G'.b e = G.b e ∧ G'.s e = G.s e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e

/-! ### the leftover sum of slopes -/
noncomputable def curlF (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) : Fin 4 → Event → ℝ :=
  Fin.cons (fun z => -(Fo N h z * ∑ i, vD V z i.succ i)) fun i z => Fo N h z * (vD V z 0 i + V z i * (∑ j, vD V z j.succ j) - ∑ j, V z j * vD V z j.succ i)
lemma curlF_eq (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (e : Event) : curl N V h e = ∑ c, D c (curlF N V h c) e := by rw [Fin.sum_univ_succ]; rfl
lemma curlF_cd {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {e : Event} (hN : ContDiffAt ℝ ∞ N e) (hV : ∀ i, ContDiffAt ℝ ∞ (fun z => V z i) e) (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e)
    (n0 : 0 < N e) (d0 : 0 < (Matrix.of (h e)).det) (c : Fin 4) : ContDiffAt ℝ 1 (curlF N V h c) e := by
  have F : ContDiffAt ℝ ∞ (Fo N h) e := (cd_root hh d0).div hN n0.ne'
  have v : ∀ c i, ContDiffAt ℝ ∞ (fun z => vD V z c i) e := fun c i => D_cd' (hV i) c (by simp)
  refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  refine Fin.cases ?_ (fun i => ?_) c
  · exact (F.mul (ContDiffAt.sum fun i _ => v _ i)).neg
  · exact F.mul (((v 0 i).add ((hV i).mul (ContDiffAt.sum fun j _ => v _ j))).sub (ContDiffAt.sum fun j _ => (hV j).mul (v _ i)))

lemma same_near (hC : IsCompact C) (hl : l ≠ 0) {e : Event} (he : glass x0 l e ∉ C) : ∀ᶠ z in 𝓝 e, glass x0 l z ∉ C :=
  (glass_cd x0 l).continuous.continuousAt.eventually (hC.isClosed.isOpen_compl.mem_nhds he)

/-- the leftover gives nothing -/
lemma curl_net (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (A : Pre w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') (s : Same C G G') (hl : 0 < l) (o : ∀ ξ ∈ C, Ok H x0 R G l r ξ ∧ Ok H x0 R G' l r ξ) :
    (Integrable fun e => curl (tN H x0 G' l r) (tV x0 G' l r) (th H x0 G' l r) e - curl (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) e) ∧
    ∫ e, (curl (tN H x0 G' l r) (tV x0 G' l r) (th H x0 G' l r) e - curl (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) e) = 0 := by
  simp only [curlF_eq]
  have l0 := hl.ne'
  have cdd : ∀ {G : Rip k}, Smooth J G → (∀ ξ ∈ C, Ok H x0 R G l r ξ) → ∀ c, ∀ e ∈ back x0 l '' C, ContDiffAt ℝ 1 (curlF (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) c) e := by
    rintro G S o c _ ⟨ξ, hξ, rfl⟩
    obtain ⟨a, b, d⟩ := t_cd (r := r) A S l0 (o ξ hξ).ball (hCJ hξ)
    refine curlF_cd a b d ?_ ?_ c
    · have := (o ξ hξ).n; simpa only [tN, short, place_back, glass_back x0 l0] using this
    · have := (o ξ hξ).d
      have e : th H x0 G l r (back x0 l ξ) = fun i m => H.h (x0 + l • place ξ) i m + r * l ^ 2 * G.s ξ i m := by funext i m; simp only [th, short, place_back, glass_back x0 l0, Pi.add_apply, Pi.smul_apply, smul_eq_mul]; ring
      rw [e]; exact this
  refine net0 (hC.image_of_continuousOn (by have := back_cont x0; exact (this.comp (continuous_const.prodMk continuous_id)).continuousOn)) (cdd S fun ξ h => (o ξ h).1) (cdd S' fun ξ h => (o ξ h).2) fun c e he => ?_
  have g : glass x0 l e ∉ C := fun h => he ⟨_, h, back_glass x0 l0 e⟩
  have near := same_near (x0 := x0) hC l0 g
  have n : ∀ᶠ z in 𝓝 e, tN H x0 G' l r z = tN H x0 G l r z ∧ tV x0 G' l r z = tV x0 G l r z ∧ th H x0 G' l r z = th H x0 G l r z := near.mono fun z hz => by
    obtain ⟨a, b, c, _⟩ := s _ hz; simp only [tN, tV, th, short, a, b, c, and_self]
  have v : ∀ c i, vD (tV x0 G' l r) e c i = vD (tV x0 G l r) e c i := fun c i => D_near (n.mono fun z hz => by simp only [hz.2.1]) c
  obtain ⟨n1, n2, n3⟩ := n.self_of_nhds
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [curlF, Fin.cons_zero, Fo, v, n1, n3]
  · simp only [curlF, Fin.cons_succ, Fo, v, n1, n2, n3]

/-- off the fat piece the action does not change -/
lemma off_fat (hC : IsCompact C) (s : Same C G G') (hl : 0 < l) (hd : ∀ j e, e 0 ∈ (fun e : Event => e 0) '' C → ‖(r * l) • G.x j e‖ ≤ 1) (hξ : ξ ∉ fat C) :
    LCC9.dens w K (stand H (short x0 l G') r) (back x0 l ξ) = LCC9.dens w K (stand H (short x0 l G) r) (back x0 l ξ) := by
  have l0 := hl.ne'
  have g : glass x0 l (back x0 l ξ) ∉ C := by rw [glass_back x0 l0]; exact fun h => hξ (fat_sub h)
  have near := same_near (x0 := x0) hC l0 g
  have N : ∀ᶠ z in 𝓝 (back x0 l ξ), (short x0 l G').a z = (short x0 l G).a z ∧ (short x0 l G').b z = (short x0 l G).b z ∧ (short x0 l G').s z = (short x0 l G).s z ∧ (short x0 l G').u z = (short x0 l G).u z ∧ (short x0 l G').p z = (short x0 l G).p z ∧ ∀ j, (short x0 l G').x j z = (short x0 l G).x j z :=
    near.mono fun z hz => by obtain ⟨a, b, c, d, e, f⟩ := s _ hz; simp only [short, a, b, c, d, e, f, and_self, implies_true]
  have sp : ∀ j, glass x0 l (spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ)) ∉ C := fun j => by
    rw [spot_back l0, glass_back x0 l0]
    by_cases t : ξ 0 ∈ (fun e : Event => e 0) '' C
    · exact fat_spot hξ (hd j ξ t)
    · exact fun h => t ⟨_, h, rfl⟩
  refine dens9_local ?_ ?_ (Eventually.of_forall fun _ => rfl) ?_ (Eventually.of_forall fun _ => rfl) ?_ rfl rfl rfl (fun j => ?_) (fun j => ?_)
  · filter_upwards [N] with z hz; simp only [stand, hz.1, hz.2.1, hz.2.2.1]
  · filter_upwards [N] with z hz; simp only [stand, hz.1, hz.2.2.2.1]
  · filter_upwards [N] with z hz; simp only [stand, hz.1]
  · simp only [stand, N.self_of_nhds.2.2.2.2.1]
  · filter_upwards [N] with z hz; simp only [stand, hz.2.2.2.2.2 j]
  · have h := sp j
    have q : (stand H (short x0 l G) r).v j = fun e => r • (short x0 l G).x j e := rfl
    rw [q]
    generalize spot (fun e => r • (short x0 l G).x j e) (back x0 l ξ) = E at h ⊢
    obtain ⟨a, b, c, d, _⟩ := s _ h
    simp only [stand, short, a, b, c, d, and_self]

/-- THE CHANGE OF THE WHOLE ACTION, SEEN IN THE GLASS -/
lemma shift_eq (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (A : Pre w K H x0 R b) (S : Smooth J G) (S' : Smooth J G') (s : Same C G G') (hl : 0 < l) (hd : ∀ j e, e 0 ∈ (fun e : Event => e 0) '' C → ‖(r * l) • G.x j e‖ ≤ 1)
    (o : ∀ ξ ∈ fat C, Ok H x0 R G l r ξ ∧ Ok H x0 R G' l r ξ) (ci : IntegrableOn (fun ξ => dn w K H x0 G' l r ξ - dn w K H x0 G l r ξ) (fat C)) :
    shift w K H (short x0 l G) (short x0 l G') r = l ^ 5 * ∫ ξ in fat C, (dn w K H x0 G' l r ξ - dn w K H x0 G l r ξ) := by
  have fC := fat_compact hC
  obtain ⟨i1, z1⟩ := curl_net hC hCJ A S S' s hl fun ξ h => o ξ (fat_sub h)
  set κ : Event → ℝ := fun e => curl (tN H x0 G' l r) (tV x0 G' l r) (th H x0 G' l r) e - curl (tN H x0 G l r) (tV x0 G l r) (th H x0 G l r) e with hκ
  have z2 : ∫ ξ, κ (back x0 l ξ) = 0 := by
    have := sum_back x0 hl κ; rw [z1] at this; exact (mul_eq_zero.1 this.symm).resolve_left (pow_pos hl 5).ne'
  have i2 := int_back x0 hl i1
  have pt : ∀ ξ, LCC9.dens w K (stand H (short x0 l G') r) (back x0 l ξ) - LCC9.dens w K (stand H (short x0 l G) r) (back x0 l ξ)
      = (fat C).indicator (fun ξ => dn w K H x0 G' l r ξ - dn w K H x0 G l r ξ) ξ + κ (back x0 l ξ) / (16 * Real.pi * w.c.G) := fun ξ => by
    by_cases h : ξ ∈ fat C
    · rw [indicator_of_mem h, dens_form A S hl (fat_time hCJ h) (o ξ h).1, dens_form A S' hl (fat_time hCJ h) (o ξ h).2]; simp only [hκ]; ring
    · rw [indicator_of_notMem h, off_fat hC s hl hd h]
      have g : glass x0 l (back x0 l ξ) ∉ C := by rw [glass_back x0 hl.ne']; exact fun k => h (fat_sub k)
      have near := same_near (x0 := x0) hC hl.ne' g
      have cz : κ (back x0 l ξ) = 0 := by
        simp only [hκ, curlF_eq]
        rw [sub_eq_zero]
        refine Finset.sum_congr rfl fun c _ => D_near ?_ c
        have nn := near.eventually_nhds
        filter_upwards [nn] with e hn
        have n : ∀ᶠ z in 𝓝 e, tN H x0 G' l r z = tN H x0 G l r z ∧ tV x0 G' l r z = tV x0 G l r z ∧ th H x0 G' l r z = th H x0 G l r z := hn.mono fun z hz => by
          obtain ⟨a, b, c, _⟩ := s _ hz; simp only [tN, tV, th, short, a, b, c, and_self]
        have v : ∀ c i, vD (tV x0 G' l r) e c i = vD (tV x0 G l r) e c i := fun c i => D_near (n.mono fun z hz => by simp only [hz.2.1]) c
        obtain ⟨n1, n2, n3⟩ := n.self_of_nhds
        refine Fin.cases ?_ (fun i => ?_) c
        · simp only [curlF, Fin.cons_zero, Fo, v, n1, n3]
        · simp only [curlF, Fin.cons_succ, Fo, v, n1, n2, n3]
      rw [cz]; simp
  unfold shift
  rw [sum_back x0 hl]; congr 1
  simp only [pt]
  rw [integral_add ((integrable_indicator_iff fC.measurableSet).2 ci) (i2.div_const _), integral_indicator fC.measurableSet, integral_div, z2]; simp

/-! ### where all this holds -/
lemma bound (hC : IsCompact C) (hCJ : C ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (S : Smooth J G) : ∃ B, 0 ≤ B ∧ ∀ j e, e 0 ∈ (fun e : Event => e 0) '' C → ‖G.x j e‖ ≤ B := by
  have T : IsCompact ((fun e : Event => e 0) '' C) := hC.image (continuous_apply 0)
  refine T.induction_on (p := fun s => ∃ B, 0 ≤ B ∧ ∀ j e, e 0 ∈ s → ‖G.x j e‖ ≤ B) ⟨0, le_rfl, by simp⟩ (fun s t st ⟨B, b0, h⟩ => ⟨B, b0, fun j e he => h j e (st he)⟩) (fun s t ⟨B, b0, h⟩ ⟨B', b0', h'⟩ => ⟨max B B', le_max_of_le_left b0, fun j e he => ?_⟩) fun t ht => ?_
  · rcases he with he | he
    · exact (h j e he).trans (le_max_left _ _)
    · exact (h' j e he).trans (le_max_right _ _)
  · obtain ⟨e, he, rfl⟩ := ht
    obtain ⟨δ, d0, hδ⟩ := Metric.nhds_basis_closedBall.mem_iff.1 (oJ.mem_nhds (hCJ he))
    have I : Icc (e 0 - δ) (e 0 + δ) ⊆ J := by rw [← Real.closedBall_eq_Icc]; exact hδ
    choose B hB using fun j => S.near j _ _ I
    refine ⟨Icc (e 0 - δ) (e 0 + δ), mem_nhdsWithin_of_mem_nhds (by rw [← Real.closedBall_eq_Icc]; exact Metric.closedBall_mem_nhds _ d0), ∑ j, |B j|, Finset.sum_nonneg fun j _ => abs_nonneg _, fun j z hz => ?_⟩
    exact ((hB j z hz).trans (le_abs_self _)).trans (Finset.single_le_sum (f := fun j => |B j|) (fun j _ => abs_nonneg _) (Finset.mem_univ j))

/-- for l near l0 and small r all is well on a bounded piece -/
lemma start_at (l0 : ℝ) {Ks : Set Event} (hK : IsCompact Ks) (hKJ : Ks ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (A : Pre w K H x0 R b) (S : Smooth J G)  (hb0 : ∀ ξ ∈ Ks, x0 + l0 • place ξ ∈ Metric.ball x0 R ∧ Gd w H (x0 + l0 • place ξ)) :
    ∀ᶠ q : ℝ × ℝ in 𝓝 (l0, 0), ∀ ξ ∈ Ks, Ok H x0 R G q.1 q.2 ξ ∧ Gd w H (x0 + q.1 • place ξ) ∧ ContinuousAt (dn w K H x0 G q.1 q.2) ξ := by
    refine hK.eventually_forall_of_forall_eventually fun ξ hξ => ?_
    have hJ : ξ 0 ∈ J := hKJ hξ
    obtain ⟨o, g⟩ := hb0 ξ hξ
    have hh := fun i m => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ o).1 i) m
    have ss := fun i m => contDiffAt_pi.1 (contDiffAt_pi.1 (S.s ξ hJ) i) m
    -- the numbers in another order
    have cl : Continuous fun z : (ℝ × ℝ) × Event => ((z.1.1, z.2) : ℝ × Event) := by fun_prop
    have cx : Continuous fun z : (ℝ × ℝ) × Event => x0 + z.1.1 • place z.2 := (at_ca x0).comp cl
    have cm : Continuous fun z : (ℝ × ℝ) × Event => (((z.1.1, z.2), z.1.2) : (ℝ × Event) × ℝ) := by fun_prop
    have via : ∀ {E : Type} [TopologicalSpace E] {F : (ℝ × Event) × ℝ → E}, ContinuousAt F ((l0, ξ), 0) → ContinuousAt (fun z : (ℝ × ℝ) × Event => F ((z.1.1, z.2), z.1.2)) ((l0, 0), ξ) := fun {E} _ {F} h =>
      ContinuousAt.comp (g := F) (f := fun z : (ℝ × ℝ) × Event => (((z.1.1, z.2), z.1.2) : (ℝ × Event) × ℝ)) h cm.continuousAt
    have cs : ∀ {E : Type} [TopologicalSpace E] {F : Space → E}, ContinuousAt F (x0 + l0 • place ξ) → ContinuousAt (fun z : (ℝ × ℝ) × Event => F (x0 + z.1.1 • place z.2)) ((l0, 0), ξ) := fun {E} _ {F} h =>
      ContinuousAt.comp (g := F) (f := fun z : (ℝ × ℝ) × Event => x0 + z.1.1 • place z.2) h cx.continuousAt
    have ce : ∀ {F : Event → ℝ}, ContinuousAt F ξ → ContinuousAt (fun z : (ℝ × ℝ) × Event => F z.2) ((l0, 0), ξ) := fun {F} h =>
      ContinuousAt.comp (g := F) (f := fun z : (ℝ × ℝ) × Event => z.2) h continuousAt_snd
    have e1 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), x0 + z.1.1 • place z.2 ∈ Metric.ball x0 R ∧ Gd w H (x0 + z.1.1 • place z.2) := cx.continuousAt.eventually (p := fun x => x ∈ Metric.ball x0 R ∧ Gd w H x) (by show ∀ᶠ x in 𝓝 (x0 + l0 • place ξ), _; exact good_near A o g)
    have e2 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), 0 < H.N (x0 + z.1.1 • place z.2) + z.1.2 * G.a z.2 := by
      refine continuousAt_const.eventually_lt ((cs (A.N _ o).1.continuousAt).add ((by fun_prop : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.2) ((l0, 0), ξ)).mul (ce (S.a ξ hJ).continuousAt))) ?_
      simpa using (A.N _ o).2
    have e3 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), 0 < (Matrix.of fun i m => H.h (x0 + z.1.1 • place z.2) i m + z.1.2 * z.1.1 ^ 2 * G.s z.2 i m).det := by
      refine det_near (h := fun z : (ℝ × ℝ) × Event => fun i m => H.h (x0 + z.1.1 • place z.2) i m + z.1.2 * z.1.1 ^ 2 * G.s z.2 i m) (fun i m => (cs (F := fun x => H.h x i m) (hh i m).continuousAt).add ((by fun_prop : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.2 * z.1.1 ^ 2) ((l0, 0), ξ)).mul (ce (F := fun z => G.s z i m) (ss i m).continuousAt))) ?_
      have := g.d0; simpa [hv] using this
    have e4 : ∀ j, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), 0 < rN H x0 G j ((z.1.1, z.2), z.1.2) := fun j => continuousAt_const.eventually_lt (via (rN_cd j A S o hJ).continuousAt) (by simp only [rN_zero j]; exact (A.N _ o).2)
    have e5 : ∀ j, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), 0 < (Matrix.of (rh H x0 G j ((z.1.1, z.2), z.1.2))).det := fun j => by
      refine det_near (h := fun z : (ℝ × ℝ) × Event => rh H x0 G j ((z.1.1, z.2), z.1.2)) (fun i m => via (F := fun q => rh H x0 G j q i m) (rh_cd j A S o hJ i m).continuousAt) ?_
      have e : rh H x0 G j ((l0, ξ), 0) = H.h (x0 + l0 • place ξ) := by funext i m; simp [rh, sig_zero]
      simp only [e]; have := g.d0; simpa [hv] using this
    have e0 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), z.2 0 ∈ J := (by fun_prop : Continuous fun z : (ℝ × ℝ) × Event => z.2 0).continuousAt.eventually (oJ.mem_nhds hJ)
    have pp := pv_ca A S o hJ
    have p1 : ContinuousAt (fun z : (ℝ × ℝ) × Event => (pv H x0 G (z.1.1, z.2), z.1.2)) ((l0, 0), ξ) := (ContinuousAt.comp (g := pv H x0 G) (f := fun z : (ℝ × ℝ) × Event => (z.1.1, z.2)) pp cl.continuousAt).prodMk (by fun_prop)
    have p2 : ContinuousAt (fun z : (ℝ × ℝ) × Event => (pv H x0 G (z.1.1, z.2), z.1.2 * z.1.1)) ((l0, 0), ξ) := (ContinuousAt.comp (g := pv H x0 G) (f := fun z : (ℝ × ℝ) × Event => (z.1.1, z.2)) pp cl.continuousAt).prodMk (by fun_prop)
    have e6 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), ContinuousAt (Phi1 w H.nu H.kap H.mu) (pv H x0 G (z.1.1, z.2), z.1.2) := p1.eventually (((Phi1_cd (nu := H.nu) (k := H.kap) (l := l0) g (jv G ξ)).eventually (by simp)).mono fun q h => h.continuousAt)
    have e7 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), ContinuousAt Phi2 (pv H x0 G (z.1.1, z.2), z.1.2 * z.1.1) := by
      refine p2.eventually ?_
      simp only [zero_mul]; exact ((Phi2_cd (l := l0) g.d0 (jv G ξ)).eventually (by simp)).mono fun q h => h.continuousAt
    have e8 : ∀ j, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((l0, 0), ξ), ContinuousAt (lA H x0 G j) ((z.1.1, z.2), z.1.2) ∧ ContinuousAt (lB (K j).f H x0 G j) ((z.1.1, z.2), z.1.2) := fun j => by
      have q : ∀ᶠ q in 𝓝 (((l0, ξ), 0) : (ℝ × Event) × ℝ), ContinuousAt (lA H x0 G j) q ∧ ContinuousAt (lB (K j).f H x0 G j) q := (((lA_cd j A S o hJ).eventually (by simp)).mono fun q h => h.continuousAt).and (((lB_cd j (K j).f A S o hJ).eventually (by simp)).mono fun q h => h.continuousAt)
      exact (cm.tendsto ((l0, 0), ξ)).eventually q
    filter_upwards [e0, e1, e2, e3, eventually_all.2 e4, eventually_all.2 e5, e6, e7, eventually_all.2 e8] with z h0 h1 h2 h3 h4 h5 h6 h7 h8
    obtain ⟨⟨l, r⟩, ζ⟩ := z
    refine ⟨⟨h1.1, h2, h3, h4, h5⟩, h1.2, ?_⟩
    have li : ContinuousAt (fun ζ : Event => ((l, ζ) : ℝ × Event)) ζ := by fun_prop
    have P := ContinuousAt.comp (g := pv H x0 G) (f := fun ζ : Event => ((l, ζ) : ℝ × Event)) (pv_ca A S h1.1 h0) li
    have c1 : ContinuousAt (fun ζ : Event => Phi1 w H.nu H.kap H.mu (pv H x0 G (l, ζ), r)) ζ := ContinuousAt.comp (g := Phi1 w H.nu H.kap H.mu) (f := fun ζ : Event => (pv H x0 G (l, ζ), r)) h6 (P.prodMk continuousAt_const)
    have c2 : ContinuousAt (fun ζ : Event => Phi2 (pv H x0 G (l, ζ), r * l)) ζ := ContinuousAt.comp (g := Phi2) (f := fun ζ : Event => (pv H x0 G (l, ζ), r * l)) h7 (P.prodMk continuousAt_const)
    have c3 : ∀ j, ContinuousAt (fun ζ : Event => lA H x0 G j ((l, ζ), r)) ζ := fun j => ContinuousAt.comp (g := lA H x0 G j) (f := fun ζ : Event => (((l, ζ), r) : (ℝ × Event) × ℝ)) (h8 j).1 (by fun_prop)
    have c4 : ∀ j, ContinuousAt (fun ζ : Event => lB (K j).f H x0 G j ((l, ζ), r)) ζ := fun j => ContinuousAt.comp (g := lB (K j).f H x0 G j) (f := fun ζ : Event => (((l, ζ), r) : (ℝ × Event) × ℝ)) (h8 j).2 (by fun_prop)
    have c5 := fun j => ContinuousAt.comp (g := fun q : ℝ × Event => (K j).M (x0 + q.1 • place q.2)) (f := fun ζ : Event => ((l, ζ) : ℝ × Event)) (M_ca A h1.1 j).1 li
    have c6 := fun j => ContinuousAt.comp (g := fun q : ℝ × Event => (K j).m (x0 + q.1 • place q.2)) (f := fun ζ : Event => ((l, ζ) : ℝ × Event)) (M_ca A h1.1 j).2 li
    exact (c1.sub ((continuousAt_const.mul c2).div_const _)).sub (tendsto_finsetSum _ fun j _ => ((c5 j).mul (c3 j)).add ((c6 j).mul (c4 j)))
/-- for small l and r all is well on a bounded piece -/
lemma start {Ks : Set Event} (hK : IsCompact Ks) (hKJ : Ks ⊆ {e | e 0 ∈ J}) (oJ : IsOpen J) (A : Pre w K H x0 R b) (S : Smooth J G) :
    ∃ ε > 0, ∀ l r : ℝ, |l| < ε → |r| < ε → ∀ ξ ∈ Ks, Ok H x0 R G l r ξ ∧ Gd w H (x0 + l • place ξ) ∧ ContinuousAt (dn w K H x0 G l r) ξ := by
  have ev := start_at 0 hK hKJ oJ A S fun ξ _ => by
    have x1 : x0 + (0 : ℝ) • place ξ = x0 := by simp
    rw [x1]; exact ⟨Metric.mem_ball_self A.R0, good_x0 A⟩
  obtain ⟨ε, e0, h⟩ := Metric.eventually_nhds_iff.1 ev
  refine ⟨ε, e0, fun l r hl hr => h (y := (l, r)) ?_⟩
  rw [Prod.dist_eq]; exact max_lt (by simpa [Real.dist_eq] using hl) (by simpa [Real.dist_eq] using hr)
end LCC10
