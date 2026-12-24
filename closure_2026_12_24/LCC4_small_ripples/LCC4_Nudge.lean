import LCC4_Rip
import LCC3_Others
/-! A world with the ripple, changed in all its fields at once. Outside a bounded piece nothing changes; inside, near the uniform world, the density is an explicit smooth function (`model`), the push's flux being below its threshold. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

/-- a change of all fields -/
structure Test (k : ℕ) where
  H : Event → Tab
  (y nu kap mu : Event → ℝ)
  (P Q Z Xi : Event → Space)
  V : Fin k → Event → Space

structure Good {k : ℕ} (T : Set ℝ) (t : Test k) : Prop where
  symm : ∀ e, (t.H e).IsSymm
  H : ∀ i j, Bump T fun e => t.H e i j
  y : Bump T t.y
  nu : Bump T t.nu
  kap : Bump T t.kap
  mu : Bump T t.mu
  P : Bump T t.P
  Q : Bump T t.Q
  Z : Bump T t.Z
  Xi : Bump T t.Xi
  V : ∀ j, Bump T (t.V j)

noncomputable def nudge {k : ℕ} (F : World k) (t : Test k) (s : ℝ) : World k where
  g e := F.g e + s • t.H e
  y e := F.y e + s * t.y e
  nu e := F.nu e + s * t.nu e
  kap e := F.kap e + s * t.kap e
  mu e := F.mu e + s * t.mu e
  P e := F.P e + s • t.P e
  Q e := F.Q e + s • t.Q e
  Z e := F.Z e + s • t.Z e
  Xi e := F.Xi e + s • t.Xi e
  v j e := F.v j e + s • t.V j e

lemma nudge_zero {k : ℕ} (F : World k) (t : Test k) : nudge F t 0 = F := by simp [nudge]
lemma stir_zero {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) : stir F a G 0 = F := by simp [stir]

/-- a displacement in the slice -/
noncomputable def emb : Space →L[ℝ] Event := LinearMap.toContinuousLinearMap
  { toFun := fun u => Fin.cons 0 fun i : Fin 3 => u i
    map_add' := fun u v => by funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp
    map_smul' := fun q u => by funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp }
lemma emb_zero (u : Space) : emb u 0 = 0 := rfl
lemma emb_succ (u : Space) (i : Fin 3) : emb u i.succ = u i := rfl
lemma emb_norm (u : Space) : ‖emb u‖ ≤ ‖u‖ := by
  rw [pi_norm_le_iff_of_nonneg (norm_nonneg _)]
  intro c
  refine Fin.cases ?_ (fun i => ?_) c
  · rw [emb_zero, norm_zero]; exact norm_nonneg _
  · rw [emb_succ]; exact PiLp.norm_apply_le u i
lemma spot_emb (v : Event → Space) (e : Event) : spot v e = e + emb (v e) := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [spot, emb_zero]
  · simp [spot, emb_succ]
lemma along_emb {F : Event → ℝ} (u : Space) (e : Event) : fderiv ℝ F e (emb u) = ∑ i : Fin 3, u i * D i.succ F e := by
  have : emb u = ∑ i : Fin 3, u i • (Pi.single i.succ 1 : Event) := by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · simp [emb_zero, Finset.sum_apply]
    · simp [emb_succ, Finset.sum_apply, Pi.single_apply]
  rw [this, map_sum]; simp only [map_smul, smul_eq_mul]; rfl

/-! ### where nothing changes -/

lemma Good.box {k : ℕ} {T : Set ℝ} {t : Test k} (h : Good T t) : ∃ K : Set Event, IsCompact K ∧ (∀ e ∈ K, e 0 ∈ T) ∧ ∀ e ∉ K,
    t.H e = 0 ∧ t.y e = 0 ∧ t.nu e = 0 ∧ t.kap e = 0 ∧ t.mu e = 0 ∧ t.P e = 0 ∧ t.Q e = 0 ∧ t.Z e = 0 ∧ t.Xi e = 0 ∧ ∀ j, t.V j e = 0 := by
  let K1 : Set Event := ⋃ i, ⋃ j, tsupport fun e => t.H e i j
  let K2 : Set Event := ⋃ j, tsupport (t.V j)
  have c1 : IsCompact K1 := isCompact_iUnion fun i => isCompact_iUnion fun j => (h.H i j).2.1
  have c2 : IsCompact K2 := isCompact_iUnion fun j => (h.V j).2.1
  refine ⟨K1 ∪ (tsupport t.y ∪ (tsupport t.nu ∪ (tsupport t.kap ∪ (tsupport t.mu ∪ (tsupport t.P ∪ (tsupport t.Q ∪ (tsupport t.Z ∪ (tsupport t.Xi ∪ K2)))))))),
    c1.union (h.y.2.1.isCompact.union (h.nu.2.1.isCompact.union (h.kap.2.1.isCompact.union (h.mu.2.1.isCompact.union (h.P.2.1.isCompact.union (h.Q.2.1.isCompact.union (h.Z.2.1.isCompact.union (h.Xi.2.1.isCompact.union c2)))))))), ?_, ?_⟩
  · rintro e (he | he | he | he | he | he | he | he | he | he)
    · obtain ⟨i, j, he⟩ : ∃ i j, e ∈ tsupport fun e => t.H e i j := by simpa [K1] using he
      exact (h.H i j).2.2 e he
    · exact h.y.2.2 e he
    · exact h.nu.2.2 e he
    · exact h.kap.2.2 e he
    · exact h.mu.2.2 e he
    · exact h.P.2.2 e he
    · exact h.Q.2.2 e he
    · exact h.Z.2.2 e he
    · exact h.Xi.2.2 e he
    · obtain ⟨j, he⟩ : ∃ j, e ∈ tsupport (t.V j) := by simpa [K2] using he
      exact (h.V j).2.2 e he
  · intro e he
    simp only [mem_union, not_or] at he
    obtain ⟨n1, n2, n3, n4, n5, n6, n7, n8, n9, n10⟩ := he
    have z := fun {E : Type} [NormedAddCommGroup E] {φ : Event → E} (n : e ∉ tsupport φ) => image_eq_zero_of_notMem_tsupport n
    refine ⟨?_, z n2, z n3, z n4, z n5, z n6, z n7, z n8, z n9, fun j => z fun q => n10 (mem_iUnion.2 ⟨j, q⟩)⟩
    ext i j
    exact image_eq_zero_of_notMem_tsupport (f := fun e => t.H e i j) fun q => n1 (mem_iUnion.2 ⟨i, mem_iUnion.2 ⟨j, q⟩⟩)

section
variable {k : ℕ} {w : Law} {K : Fin k → Kind}

lemma D_near {F F' : Event → ℝ} {e : Event} (h : F' =ᶠ[𝓝 e] F) (c : Fin 4) : D c F' e = D c F e := by unfold D; rw [h.fderiv_eq]

/-- the density reads the fields near e and where the bits of e stand -/
lemma dens_local {F F' : World k} {e : Event} (hg : F'.g =ᶠ[𝓝 e] F.g) (hy : F'.y =ᶠ[𝓝 e] F.y) (hn : F'.nu =ᶠ[𝓝 e] F.nu) (hk : F'.kap =ᶠ[𝓝 e] F.kap) (hm : F'.mu =ᶠ[𝓝 e] F.mu)
    (hP : F'.P e = F.P e) (hQ : F'.Q e = F.Q e) (hZ : F'.Z e = F.Z e) (hX : F'.Xi e = F.Xi e) (hv : ∀ j, F'.v j =ᶠ[𝓝 e] F.v j)
    (hs : ∀ j, F'.g (spot (F.v j) e) = F.g (spot (F.v j) e) ∧ F'.y (spot (F.v j) e) = F.y (spot (F.v j) e) ∧ F'.kap (spot (F.v j) e) = F.kap (spot (F.v j) e)) :
    dens w K F' e = dens w K F e := by
  have s : slopes F'.g e = slopes F.g e := by funext c i j; exact D_near (hg.mono fun z hz => by simp only [hz]) c
  have l : ∀ {φ φ' : Event → ℝ} (V : Space), φ' =ᶠ[𝓝 e] φ → along V φ' e = along V φ e := fun V h => by unfold along; simp only [D_near h]
  have p : ∀ j, spot (F'.v j) e = spot (F.v j) e := fun j => by rw [spot_emb, spot_emb, (hv j).self_of_nhds]
  have q : ∀ j, pace (F'.v j) e = pace (F.v j) e := fun j => by
    unfold pace; congr 1; funext i; exact D_near ((hv j).mono fun z hz => by simp only [hz]) 0
  unfold dens
  simp only [s, p, q, hg.self_of_nhds, hy.self_of_nhds, hn.self_of_nhds, hk.self_of_nhds, hm.self_of_nhds, hP, hQ, hZ, hX, l _ hy, l _ hn, l _ hk, l _ hm, (hs _).1, (hs _).2.1, (hs _).2.2]
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {t : Test k}

/-- the uniform world the ripple stands on -/
noncomputable abbrev base (k : ℕ) (a nu mu : ℝ → ℝ) : World k := uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu

/-- a bounded piece of space-time outside which a test changes nothing, whatever small height the ripple has -/
lemma outside (hG : Smooth T G) (ht : Good T t) : ∃ K : Set Event, IsCompact K ∧ (∀ e ∈ K, e 0 ∈ T) ∧
    (∀ e ∉ K, ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) ∧
    ∀ᶠ r in 𝓝 (0 : ℝ), ∀ s, ∀ e ∉ K, dens w (spread M m st) (nudge (stir (base k a nu mu) a G r) t s) e - dens w (spread M m st) (stir (base k a nu mu) a G r) e = 0 := by
  obtain ⟨K0, hK, hKT, hz⟩ := ht.box
  obtain ⟨R, hR⟩ := hK.isBounded.exists_norm_le
  let I : Set ℝ := (fun e : Event => e 0) '' K0
  have cI : IsCompact I := hK.image (continuous_apply 0)
  have IT : I ⊆ T := by rintro _ ⟨e, he, rfl⟩; exact hKT e he
  obtain ⟨L, hL⟩ := hG.bound I IT cI
  refine ⟨{e | e 0 ∈ I} ∩ Metric.closedBall 0 (R + 1), (isCompact_closedBall _ _).inter_left (cI.isClosed.preimage (continuous_apply 0)), fun e he => IT he.1, fun e he => ?_, ?_⟩
  · have n0 : e ∉ K0 := fun h => he ⟨⟨e, h, rfl⟩, by rw [mem_closedBall_zero_iff]; linarith [hR e h]⟩
    filter_upwards [hK.isClosed.isOpen_compl.mem_nhds n0] with z h using hz z h
  have small : ∀ᶠ r in 𝓝 (0 : ℝ), |r| * (|L| + 1) < 1 := by
    have : Continuous fun r : ℝ => |r| * (|L| + 1) := by fun_prop
    exact this.continuousAt.eventually_lt continuousAt_const (by simp)
  filter_upwards [small] with r hr s e he
  have n0 : e ∉ K0 := fun h => he ⟨⟨e, h, rfl⟩, by rw [mem_closedBall_zero_iff]; linarith [hR e h]⟩
  have n1 : ∀ j, spot ((stir (base k a nu mu) a G r).v j) e ∉ K0 := fun j h => by
    have t0 : spot ((stir (base k a nu mu) a G r).v j) e 0 = e 0 := rfl
    have i0 : e 0 ∈ I := ⟨_, h, t0⟩
    refine he ⟨i0, ?_⟩
    rw [mem_closedBall_zero_iff]
    have h2 := hR _ h
    rw [spot_emb] at h2
    have h3 : ‖emb ((stir (base k a nu mu) a G r).v j e)‖ ≤ |r| * (|L| + 1) := by
      refine (emb_norm _).trans ?_
      have : (stir (base k a nu mu) a G r).v j e = r • G.v j e := by simp [stir, uniform]
      rw [this, norm_smul, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left ((hL j e i0).trans ((le_abs_self L).trans (by linarith))) (abs_nonneg r)
    have h4 : ‖e‖ ≤ ‖e + emb ((stir (base k a nu mu) a G r).v j e)‖ + ‖emb ((stir (base k a nu mu) a G r).v j e)‖ := by
      have := norm_sub_le (e + emb ((stir (base k a nu mu) a G r).v j e)) (emb ((stir (base k a nu mu) a G r).v j e))
      rwa [add_sub_cancel_right] at this
    linarith
  have near : ∀ᶠ z in 𝓝 e, z ∉ K0 := hK.isClosed.isOpen_compl.mem_nhds n0
  rw [sub_eq_zero]
  refine dens_local ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · filter_upwards [near] with z h; simp only [nudge, (hz z h).1, smul_zero, add_zero]
  · filter_upwards [near] with z h; simp only [nudge, (hz z h).2.1, mul_zero, add_zero]
  · filter_upwards [near] with z h; simp only [nudge, (hz z h).2.2.1, mul_zero, add_zero]
  · filter_upwards [near] with z h; simp only [nudge, (hz z h).2.2.2.1, mul_zero, add_zero]
  · filter_upwards [near] with z h; simp only [nudge, (hz z h).2.2.2.2.1, mul_zero, add_zero]
  · simp only [nudge, (hz e n0).2.2.2.2.2.1, smul_zero, add_zero]
  · simp only [nudge, (hz e n0).2.2.2.2.2.2.1, smul_zero, add_zero]
  · simp only [nudge, (hz e n0).2.2.2.2.2.2.2.1, smul_zero, add_zero]
  · simp only [nudge, (hz e n0).2.2.2.2.2.2.2.2.1, smul_zero, add_zero]
  · intro j; filter_upwards [near] with z h; simp only [nudge, (hz z h).2.2.2.2.2.2.2.2.2 j, smul_zero, add_zero]
  · intro j
    obtain ⟨h1, h2, -, h4, -⟩ := hz _ (n1 j)
    refine ⟨?_, ?_, ?_⟩
    · simp only [nudge]; rw [h1, smul_zero, add_zero]
    · simp only [nudge]; rw [h2, mul_zero, add_zero]
    · simp only [nudge]; rw [h4, mul_zero, add_zero]

/-! ### the density, written out -/

abbrev Z := ℝ × ℝ × Event
/-- where the bit that belongs to e stands -/
noncomputable def there (v V : Event → Space) (z : Z) : Event := z.2.2 + z.1 • emb (v z.2.2) + z.2.1 • emb (V z.2.2)
/-- the metric with ripple and change, read at the place x of the same time -/
noncomputable def gat (a : ℝ → ℝ) (G : Ripple k) (t : Test k) (z : Z) (x : Event) : Tab := met (a (z.2.2 0)) (bend a G.A G.B G.C x) (t.H x) z.1 z.2.1
noncomputable def kat (a : ℝ → ℝ) (G : Ripple k) (t : Test k) (z : Z) : Slopes := slo (a (z.2.2 0)) (deriv a (z.2.2 0)) (slopes (bend a G.A G.B G.C) z.2.2) (slopes t.H z.2.2) z.1 z.2.1
/-- a pair of fields, r φ + s ψ -/
def two (φ ψ : Event → ℝ) (z : Z) (x : Event) : ℝ := z.1 * φ x + z.2.1 * ψ x
/-- (r P + s P') . grad (r φ + s ψ) -/
noncomputable def drift (P P' : Event → Space) (φ ψ : Event → ℝ) (z : Z) : ℝ := ∑ i : Fin 3, (z.1 * P z.2.2 i + z.2.1 * P' z.2.2 i) * (z.1 * D i.succ φ z.2.2 + z.2.1 * D i.succ ψ z.2.2)
noncomputable def pushes (nu mu : ℝ → ℝ) (G : Ripple k) (t : Test k) (z : Z) : ℝ :=
  drift G.P t.P G.y t.y z + two G.y t.y z z.2.2 * (nu (z.2.2 0) + two G.nu t.nu z z.2.2) + two G.kap t.kap z z.2.2 * (mu (z.2.2 0) + two G.mu t.mu z z.2.2)
    + drift G.Q t.Q G.kap t.kap z + drift G.Z t.Z G.nu t.nu z + drift G.Xi t.Xi G.mu t.mu z
noncomputable def speed (v V : Event → Space) (z : Z) : Fin 4 → ℝ := Fin.cons 1 fun i : Fin 3 => z.1 * D 0 (fun x => v x i) z.2.2 + z.2.1 * D 0 (fun x => V x i) z.2.2
noncomputable def bitz (M m st : ℝ) (a : ℝ → ℝ) (G : Ripple k) (t : Test k) (j : Fin k) (z : Z) : ℝ :=
  M * √(-pair (gat a G t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z))
    + m * (st * two G.y t.y z (there (G.v j) (t.V j) z) + two G.kap t.kap z (there (G.v j) (t.V j) z)) * lapse (gat a G t z (there (G.v j) (t.V j) z))
noncomputable def model (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (t : Test k) (z : Z) : ℝ :=
  (Lag (gat a G t z z.2.2) (kat a G t z) - w.lam * (vol (gat a G t z z.2.2) * Theta (gat a G t z z.2.2) (kat a G t z) ^ 2) - 2 * w.Lam * vol (gat a G t z z.2.2)) / (16 * Real.pi * w.c.G)
  + vol (gat a G t z z.2.2) * pushes nu mu G t z - ∑ j, bitz (M j) (m j) (st j) a G t j z

lemma cd_D {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) (c : Fin 4) : ContDiffAt ℝ ∞ (D c F) e := by
  have : ContDiffAt ℝ ∞ (fun x => fderiv ℝ F x (Pi.single c 1)) e := (h.fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
  exact this

lemma bend_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hG : Smooth T G) {e : Event} (he : e 0 ∈ T) (i j : Fin 4) : ContDiffAt ℝ ∞ (fun e => bend a G.A G.B G.C e i j) e := by
  unfold bend
  have A := hG.A e he; have B := hG.B e he; have C := hG.C e he
  split_ifs
  · exact (contDiffAt_const.mul A).neg
  · exact cd_D B j
  · exact cd_D B i
  · exact (contDiffAt_const.mul ((time_cd (hT _ he)).pow 2)).mul C
  · exact contDiffAt_const

lemma D_line {F0 F1 F2 : Event → ℝ} {e : Event} (h0 : DifferentiableAt ℝ F0 e) (h1 : DifferentiableAt ℝ F1 e) (h2 : DifferentiableAt ℝ F2 e) (r s : ℝ) (c : Fin 4) :
    D c (fun z => F0 z + r * F1 z + s * F2 z) e = D c F0 e + r * D c F1 e + s * D c F2 e := by
  unfold D; rw [((h0.hasFDerivAt.fun_add (h1.hasFDerivAt.const_mul r)).fun_add (h2.hasFDerivAt.const_mul s)).fderiv]; simp

lemma at_coord {V : Event → Space} {e : Event} {n : WithTop ℕ∞} (h : ContDiffAt ℝ n V e) (i : Fin 3) : ContDiffAt ℝ n (fun z => V z i) e :=
  (EuclideanSpace.proj i : Space →L[ℝ] ℝ).contDiff.contDiffAt.comp e h

/-- the density of the changed world is the explicit function, as long as the flux is below the threshold -/
lemma dens_model (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (ht : Good T t) {e : Event} (he : e 0 ∈ T) (r s : ℝ)
    (low : (w.par ((nudge (stir (base k a nu mu) a G r) t s).mu e)).W (len ((nudge (stir (base k a nu mu) a G r) t s).g e) ((nudge (stir (base k a nu mu) a G r) t s).P e)) = 0) :
    dens w (spread M m st) (nudge (stir (base k a nu mu) a G r) t s) e = model w M m st a nu mu G t (r, s, e) := by
  have dif : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → DifferentiableAt ℝ F e := fun h => h.differentiableAt (by simp)
  have dc : ∀ x : ℝ, DifferentiableAt ℝ (fun _ : Event => x) e := fun x => differentiableAt_const _
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  have dn := (time_cd (hn _ he)).differentiableAt (by simp)
  have dm := (time_cd (hm _ he)).differentiableAt (by simp)
  have sl : slopes (nudge (stir (base k a nu mu) a G r) t s).g e = kat a G t (r, s, e) := by
    funext c i j
    have h0 := time_at (even_time (N := fun _ => 1) (hasDerivAt_const _ _) da i j)
    have h1 : D c (fun z : Event => even 1 (a (z 0)) i j) e = evk 1 (a (e 0)) 0 (deriv a (e 0)) c i j := congrFun (congrFun (congrFun (even_slopes (N := fun _ => 1) (hasDerivAt_const _ _) da) c) i) j
    have h2 := D_line h0.differentiableAt (dif (bend_cd hT hG he i j)) (dif ((ht.H i j).1.contDiffAt)) r s c
    rw [h1] at h2; exact h2
  have ly : ∀ i : Fin 3, D i.succ (nudge (stir (base k a nu mu) a G r) t s).y e = r * D i.succ G.y e + s * D i.succ t.y e := fun i => by
    have h := D_line (dc 0) (dif (hG.y e he)) (dif (ht.y.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have lk : ∀ i : Fin 3, D i.succ (nudge (stir (base k a nu mu) a G r) t s).kap e = r * D i.succ G.kap e + s * D i.succ t.kap e := fun i => by
    have h := D_line (dc 0) (dif (hG.kap e he)) (dif (ht.kap.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have ln : ∀ i : Fin 3, D i.succ (nudge (stir (base k a nu mu) a G r) t s).nu e = r * D i.succ G.nu e + s * D i.succ t.nu e := fun i => by
    have h := D_line dn (dif (hG.nu e he)) (dif (ht.nu.1.contDiffAt)) r s i.succ
    rw [timeline nu, zero_add] at h; exact h
  have lm : ∀ i : Fin 3, D i.succ (nudge (stir (base k a nu mu) a G r) t s).mu e = r * D i.succ G.mu e + s * D i.succ t.mu e := fun i => by
    have h := D_line dm (dif (hG.mu e he)) (dif (ht.mu.1.contDiffAt)) r s i.succ
    rw [timeline mu, zero_add] at h; exact h
  have sp : ∀ j, spot ((nudge (stir (base k a nu mu) a G r) t s).v j) e = there (G.v j) (t.V j) (r, s, e) := fun j => by
    rw [spot_emb]; simp only [nudge, stir, uniform, there, zero_add, map_add, map_smul, add_assoc]
  have pc : ∀ j, pace ((nudge (stir (base k a nu mu) a G r) t s).v j) e = speed (G.v j) (t.V j) (r, s, e) := fun j => by
    unfold pace speed; congr 1; funext i
    have h := D_line (dc 0) (dif (at_coord (hG.v j e he) i)) (dif (at_coord ((ht.V j).1.contDiffAt) i)) r s 0
    rw [show D 0 (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h
    rw [← h]; simp [nudge, stir, uniform]
  have g0 : (nudge (stir (base k a nu mu) a G r) t s).g e = gat a G t (r, s, e) e := rfl
  have gs : ∀ j, (nudge (stir (base k a nu mu) a G r) t s).g (there (G.v j) (t.V j) (r, s, e)) = gat a G t (r, s, e) (there (G.v j) (t.V j) (r, s, e)) := fun j => by
    have : (there (G.v j) (t.V j) (r, s, e)) 0 = e 0 := by simp [there, emb_zero]
    simp only [nudge, stir, uniform, gat, met, this]
  have ys : ∀ x, (nudge (stir (base k a nu mu) a G r) t s).y x = two G.y t.y (r, s, e) x := fun x => by simp [nudge, stir, uniform, two]
  have ks : ∀ x, (nudge (stir (base k a nu mu) a G r) t s).kap x = two G.kap t.kap (r, s, e) x := fun x => by simp [nudge, stir, uniform, two]
  have ns : (nudge (stir (base k a nu mu) a G r) t s).nu e = nu (e 0) + two G.nu t.nu (r, s, e) e := by simp [nudge, stir, uniform, two, add_assoc]
  have ms : (nudge (stir (base k a nu mu) a G r) t s).mu e = mu (e 0) + two G.mu t.mu (r, s, e) e := by simp [nudge, stir, uniform, two, add_assoc]
  unfold dens
  rw [low, sub_zero]
  simp only [sl, sp, pc, gs, ys, ks, ns, ms, g0]
  unfold model pushes drift along
  simp only [ly, lk, ln, lm]
  congr 2
  simp only [nudge, stir, uniform, zero_add, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]

/-- near the uniform world the flux is below the threshold -/
lemma below (hthr : Continuous w.thr) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), (w.par ((nudge (stir (base k a nu mu) a G z.1.1) t z.1.2).mu z.2)).W
      (len ((nudge (stir (base k a nu mu) a G z.1.1) t z.1.2).g z.2) ((nudge (stir (base k a nu mu) a G z.1.1) t z.1.2).P z.2)) = 0 := by
  let F := fun z : (ℝ × ℝ) × Event => nudge (stir (base k a nu mu) a G z.1.1) t z.1.2
  have q2 : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {φ : Event → E}, ContDiffAt ℝ ∞ φ e → ContinuousAt (fun z : (ℝ × ℝ) × Event => φ z.2) ((0, 0), e) := fun h =>
    ContinuousAt.comp (f := fun z : (ℝ × ℝ) × Event => z.2) (x := ((0, 0), e)) h.continuousAt continuousAt_snd
  have c1 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.1) ((0, 0), e) := by fun_prop
  have c2 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.2) ((0, 0), e) := by fun_prop
  have cP : ∀ i : Fin 3, ContinuousAt (fun z => (F z).P z.2 i) ((0, 0), e) := fun i => by
    have : (fun z => (F z).P z.2 i) = fun z : (ℝ × ℝ) × Event => z.1.1 * G.P z.2 i + z.1.2 * t.P z.2 i := by funext z; simp [F, nudge, stir, uniform]
    rw [this]; exact (c1.mul (q2 (at_coord (hG.P e he) i))).add (c2.mul (q2 (at_coord (ht.P.1.contDiffAt) i)))
  have cg : ∀ i j, ContinuousAt (fun z => (F z).g z.2 i j) ((0, 0), e) := fun i j => by
    have h0 : ContDiffAt ℝ ∞ (fun x : Event => even 1 (a (x 0)) i j) e := by
      simp only [ev_apply]
      by_cases h : i = j
      · simp only [h, ite_true]
        have b := time_cd (hT _ he)
        fin_cases j
        · exact contDiffAt_const
        all_goals exact b.pow 2
      · simp only [h, ite_false]; exact contDiffAt_const
    exact ((q2 h0).add (c1.mul (q2 (bend_cd hT hG he i j)))).add (c2.mul (q2 ((ht.H i j).1.contDiffAt)))
  have cmu : ContinuousAt (fun z => (F z).mu z.2) ((0, 0), e) := ((q2 (time_cd (hm _ he))).add (c1.mul (q2 (hG.mu e he)))).add (c2.mul (q2 (ht.mu.1.contDiffAt)))
  have cl : ContinuousAt (fun z => len ((F z).g z.2) ((F z).P z.2)) ((0, 0), e) := by
    have : ContinuousAt (fun z => ∑ i : Fin 3, ∑ j : Fin 3, (F z).g z.2 i.succ j.succ * (F z).P z.2 i * (F z).P z.2 j) ((0, 0), e) := by
      simp only [Fin.sum_univ_three]
      have c := fun i j : Fin 3 => ((cg i.succ j.succ).fun_mul (cP i)).fun_mul (cP j)
      exact (((c 0 0).fun_add (c 0 1)).fun_add (c 0 2)).fun_add (((c 1 0).fun_add (c 1 1)).fun_add (c 1 2)) |>.fun_add (((c 2 0).fun_add (c 2 1)).fun_add (c 2 2))
    exact this.sqrt
  have l0 : len ((F ((0, 0), e)).g e) ((F ((0, 0), e)).P e) = 0 := by simp [F, nudge, stir, uniform, len]
  have key : ∀ᶠ z in 𝓝 (((0, 0), e) : (ℝ × ℝ) × Event), w.c.k * len ((F z).g z.2) ((F z).P z.2) < w.thr ((F z).mu z.2) := by
    refine (continuousAt_const.mul cl).eventually_lt (ContinuousAt.comp (f := fun z => (F z).mu z.2) (x := (((0, 0), e) : (ℝ × ℝ) × Event)) hthr.continuousAt cmu) ?_
    change w.c.k * len ((F ((0, 0), e)).g e) ((F ((0, 0), e)).P e) < _
    rw [l0, mul_zero]; exact w.pos _
  filter_upwards [key] with z hz
  set c := w.par ((F z).mu z.2) with hc
  have n0 : 0 ≤ len ((F z).g z.2) ((F z).P z.2) := Real.sqrt_nonneg _
  have kk : c.k = w.c.k := rfl
  have dd : c.D0 = w.thr ((F z).mu z.2) := rfl
  change c.W (len ((F z).g z.2) ((F z).P z.2)) = 0
  unfold Par.W
  rw [intervalIntegral.integral_congr (g := fun _ => 0) (fun x hx => ?_)]
  · simp
  · rw [uIcc_of_le n0] at hx
    refine c.slope_low ?_
    rw [kk, dd]
    exact (mul_le_mul_of_nonneg_left hx.2 w.c.k_pos.le).trans hz.le
end

end LCC4
