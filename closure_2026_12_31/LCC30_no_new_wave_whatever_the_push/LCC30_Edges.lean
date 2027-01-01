import LCC30_Step
import LCC30_Law
/-! T4l: the law of the programs, in a slice of any shape, is a W for which T4s and T4 hold, wherever the state's pulls stand at none of its edges. Statement and proof; written after the frozen pages (DEPARTURES.md).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
open LCC2 (Event D place)
open LCC3 (Law)
open LCC10 (id3 id3_det id3_qi qi cd_qi)

/-- how long the pull p (told by the slopes of a potential) is in a slice of shape h -/
noncomputable def lengthH (h : LCC10.Shape) (p : Space) : ℝ := √(∑ a : Fin 3, ∑ b : Fin 3, (Matrix.of h)⁻¹ a b * p a * p b)
/-- the law of the programs, `lawR`, with every length measured by h -/
noncomputable def lawH (c : Par) (b : ℝ) (κ : Type) [Fintype κ] (h : LCC10.Shape) (p : Option κ → Space) : ℝ :=
  c.W (lengthH h (p none)) + ∑ k, (c.W (lengthH h (p none + p (some k))) - c.W (lengthH h (p none)) - bonus c b * S (lengthH h (p (some k)) / door c))
/-- the pull P stands at no edge of U: the push b that belongs to it is off the edge; or there is none, and the pull is below the threshold (LCC11's demand on its state) -/
def Clear (c : Par) (P : Space) : Prop := ∃ b : Space, (b ≠ 0 ∧ ‖b‖ ≠ c.edge ∧ P = LCC9.calm c b) ∨ (b = 0 ∧ ‖P‖ < LCC9.door c)
/-- T4l. THE LAW OF THE PROGRAMS IS ONE OF THESE W HERE TOO. Where the slice's shape is 1 on the diagonal it is `lawR`; and it is twice differentiable, in shape and pulls together, with second slopes that have no jump, at every state whose pulls stand at none of its edges:
    the threshold and the edge of U for the loose charge's pull and for its sum with each halo's, half the door and the door for each halo's own -/
def T4l : Prop := ∀ (c : Par) (b : ℝ) (κ : Type) [Fintype κ] (p : Option κ → Space), c.D0 < 1 → Clear c (p none) → (∀ k, Clear c (p none + p (some k)) ∧ ‖p (some k)‖ ≠ door c / 2 ∧ ‖p (some k)‖ ≠ door c) →
  lawH c b κ (fun i j => if i = j then 1 else 0) = lawR c b κ ∧ ContDiffAt ℝ 2 (fun q : LCC10.Shape × (Option κ → Space) => lawH c b κ q.1 q.2) ((fun i j => if i = j then 1 else 0), p)

lemma length_id (p : Space) : lengthH id3 p = ‖p‖ := by
  unfold lengthH
  have e : ∀ a b : Fin 3, (Matrix.of id3)⁻¹ a b = id3 a b := fun a b => congrFun (congrFun id3_qi a) b
  simp only [e]; rw [LCC11.quad_id, Real.sqrt_sq (norm_nonneg p)]
lemma quad_cd (P : Space) : ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => ∑ a : Fin 3, ∑ b : Fin 3, (Matrix.of q.1)⁻¹ a b * q.2 a * q.2 b) (id3, P) := by
  have g := fun a b : Fin 3 => cd_qi (n := 2) (h := fun q : LCC10.Shape × Space => q.1) (x := (id3, P)) (fun i j => by fun_prop) (by rw [id3_det]; exact one_pos) a b
  have s : ∀ a : Fin 3, ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => q.2 a) (id3, P) := fun a => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 contDiffAt_snd a
  exact ContDiffAt.sum fun a _ => ContDiffAt.sum fun b _ => ((g a b).mul (s a)).mul (s b)
lemma length_ca (P : Space) : ContinuousAt (fun q : LCC10.Shape × Space => lengthH q.1 q.2) (id3, P) := (quad_cd P).continuousAt.sqrt
/-- U, off its edges -/
lemma U_two (c : Par) (h1 : c.D0 < 1) {P : Space} (h : Clear c P) : ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => c.W (lengthH q.1 q.2)) (id3, P) := by
  obtain ⟨b, hb⟩ := h
  have k := (LCC11.well (w := (⟨c, fun _ => c.D0, fun _ => c.h0, 0, 0⟩ : Law)) (mu := 0) (b := b) (P0 := P) h1 hb).w2
  have g : ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => ((fun a b => qi q.1 a b, fun a => q.2 a) : LCC10.Shape × (Fin 3 → ℝ))) (id3, P) :=
    (contDiffAt_pi.2 fun a => contDiffAt_pi.2 fun b => cd_qi (n := 2) (h := fun q : LCC10.Shape × Space => q.1) (x := (id3, P)) (fun i j => by fun_prop) (by rw [id3_det]; exact one_pos) a b).prodMk
      (contDiffAt_pi.2 fun a => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 contDiffAt_snd a)
  exact ContDiffAt.comp (g := fun x : LCC10.Shape × (Fin 3 → ℝ) => c.W √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j)) (f := fun q : LCC10.Shape × Space => ((fun a b => qi q.1 a b, fun a => q.2 a) : LCC10.Shape × (Fin 3 → ℝ))) _
    (by simp only [id3_qi]; exact k) g
/-- the bonus's step, off its edges -/
lemma S_two {t : ℝ} (h : t ≠ 1 / 2) (h' : t ≠ 1) : ContDiffAt ℝ 2 S t := by
  rcases lt_or_gt_of_ne h with a | a
  · refine contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) ?_
    filter_upwards [Iio_mem_nhds a] with u (hu : u < 1 / 2) using S_low hu.le
  · rcases lt_or_gt_of_ne h' with b | b
    · refine ContDiffAt.congr_of_eventuallyEq (f := fun t : ℝ => 3 * (2 * t - 1) ^ 2 - 2 * (2 * t - 1) ^ 3) (by fun_prop) ?_
      filter_upwards [Ioi_mem_nhds a, Iio_mem_nhds b] with u (hu : 1 / 2 < u) (hu' : u < 1)
      simp only [S, not_le.2 hu, not_le.2 hu', ite_false]
    · refine contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (1 : ℝ)) ?_
      filter_upwards [Ioi_mem_nhds b] with u (hu : 1 < u)
      simp only [S, not_le.2 (by linarith : 1 / 2 < u), hu.le, ite_false, ite_true]
lemma bonus_two (c : Par) {P : Space} (h : ‖P‖ ≠ door c / 2) (h' : ‖P‖ ≠ door c) : ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => S (lengthH q.1 q.2 / door c)) (id3, P) := by
  have d := door_pos c
  rcases lt_or_gt_of_ne h with a | a
  · refine contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) ?_
    have l := (length_ca P).eventually (show ∀ᶠ y in 𝓝 (lengthH id3 P), y < door c / 2 by rw [length_id]; exact gt_mem_nhds a)
    filter_upwards [l] with q hq
    exact S_low (by rw [div_le_iff₀ d]; linarith)
  · have n : 0 < ‖P‖ := by linarith
    have q0 : ∑ a : Fin 3, ∑ b : Fin 3, (Matrix.of id3)⁻¹ a b * P a * P b = ‖P‖ ^ 2 := by
      have e : ∀ a b : Fin 3, (Matrix.of id3)⁻¹ a b = id3 a b := fun a b => congrFun (congrFun id3_qi a) b
      simp only [e]; exact LCC11.quad_id P
    have l : ContDiffAt ℝ 2 (fun q : LCC10.Shape × Space => lengthH q.1 q.2 / door c) (id3, P) := ((quad_cd P).sqrt (by rw [q0]; positivity)).div_const _
    refine ContDiffAt.comp (g := S) (f := fun q : LCC10.Shape × Space => lengthH q.1 q.2 / door c) _ (S_two ?_ ?_) l
    · simp only [length_id]; intro e; rw [div_eq_iff d.ne'] at e; exact h (by linarith)
    · simp only [length_id]; intro e; rw [div_eq_iff d.ne'] at e; exact h' (by linarith)

/-- T4l IS TRUE -/
theorem t4l : T4l := fun c b κ _ p h1 h0 hk => by
  have id : (fun i j => if i = j then 1 else 0 : LCC10.Shape) = id3 := rfl
  rw [id]
  refine ⟨by funext q; unfold lawH lawR; simp only [length_id], ?_⟩
  have e : ∀ (F : (Option κ → Space) →L[ℝ] Space), ContDiffAt ℝ 2 (fun q : LCC10.Shape × (Option κ → Space) => ((q.1, F q.2) : LCC10.Shape × Space)) (id3, p) := fun F => contDiffAt_fst.prodMk (F.contDiff.contDiffAt.comp _ contDiffAt_snd)
  have u : ∀ (F : (Option κ → Space) →L[ℝ] Space), Clear c (F p) → ContDiffAt ℝ 2 (fun q : LCC10.Shape × (Option κ → Space) => c.W (lengthH q.1 (F q.2))) (id3, p) := fun F h =>
    ContDiffAt.comp (g := fun q : LCC10.Shape × Space => c.W (lengthH q.1 q.2)) (f := fun q : LCC10.Shape × (Option κ → Space) => ((q.1, F q.2) : LCC10.Shape × Space)) _ (U_two c h1 h) (e F)
  have s : ∀ (F : (Option κ → Space) →L[ℝ] Space), ‖F p‖ ≠ door c / 2 → ‖F p‖ ≠ door c → ContDiffAt ℝ 2 (fun q : LCC10.Shape × (Option κ → Space) => S (lengthH q.1 (F q.2) / door c)) (id3, p) := fun F h h' =>
    ContDiffAt.comp (g := fun q : LCC10.Shape × Space => S (lengthH q.1 q.2 / door c)) (f := fun q : LCC10.Shape × (Option κ → Space) => ((q.1, F q.2) : LCC10.Shape × Space)) _ (bonus_two c h h') (e F)
  let π : Option κ → (Option κ → Space) →L[ℝ] Space := fun i => ContinuousLinearMap.proj i
  have a0 := u (π none) h0
  have ak := fun k => u (π none + π (some k)) (hk k).1
  have bk := fun k => s (π (some k)) (hk k).2.1 (hk k).2.2
  exact a0.add (ContDiffAt.sum fun k _ => ((ak k).sub a0).sub (contDiffAt_const.mul (bk k)))

/-! ### the demands of T4s can be met -/
/-- flat space and a clock that runs alike everywhere; even pulls P i; streams of matter of speed v j, matter j with charge of kind kd j -/
noncomputable def still {k : ℕ} {ι : Type} (P : ι → Space) (v : Fin k → Space) (kd : Fin k → ι) : State k ι where
  N _ := 1
  h _ := id3
  L _ := 0
  chi i e := ⟪P i, place e⟫
  Y _ _ := 0
  nu _ _ := 0
  kind := kd
  v j e := e 0 • v j
/-- with any pulls, and with any streams slower than light -/
theorem demands_met {k : ℕ} {ι : Type} (w : Law) (h1 : (w.par 0).D0 < 1) (P : ι → Space) (v : Fin k → Space) (hv : ∀ j, ‖v j‖ < 1) (kd : Fin k → ι) :
    NearK w (fun _ => ⟨fun _ => 1, fun _ => 1, 1⟩) (still P v kd) 0 1 v ∧ pulls (still P v kd) 0 = P := by
  have pl : ∀ i, (fun e : Event => ⟪P i, place e⟫) = fun e => ((innerSL ℝ (P i)).comp LCC2.placeL) e := fun i => by funext e; simp [LCC2.placeL_eq]
  have t0 : ∀ (c : ℝ) (e : Event), HasFDerivAt (fun e : Event => e 0 * c) (c • (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ)) e := fun c e =>
    (((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt (x := e)).mul_const c)
  refine ⟨⟨one_pos, fun _ _ => ⟨contDiffAt_const, one_pos⟩, fun _ _ => ⟨contDiffAt_const, ?_⟩, fun _ _ => contDiffAt_const, fun i _ _ => ⟨?_, contDiffAt_const⟩, fun _ _ _ => continuousAt_const, fun _ => ⟨continuousOn_const, continuousOn_const⟩,
    fun j e _ => ?_, fun j => ⟨‖v j‖, fun e _ => ?_⟩, fun j => ⟨fun i => ?_, hv j⟩, ⟨rfl, rfl⟩, h1⟩, ?_⟩
  · show (Matrix.of id3).PosDef
    rw [LCC10.id3_of]; exact Matrix.PosDef.one
  · show ContDiffAt ℝ ∞ (fun e : Event => ⟪P i, place e⟫) _
    rw [pl]; exact ((innerSL ℝ (P i)).comp LCC2.placeL).contDiff.contDiffAt
  · exact (contDiffAt_apply (𝕜 := ℝ) (E := ℝ) (0 : Fin 4) e).smul contDiffAt_const
  · show ‖e 0 • v j‖ ≤ ‖v j‖ * |e 0 - (0 : Event) 0|
    rw [norm_smul, Real.norm_eq_abs, Pi.zero_apply, sub_zero, mul_comm]
  · show D 0 (fun e : Event => (e 0 • v j) i) 0 = v j i
    have : (fun e : Event => (e 0 • v j) i) = fun e => e 0 * v j i := by funext e; simp
    unfold LCC2.D; rw [this, (t0 (v j i) 0).fderiv]; simp
  · funext i; ext a
    show D a.succ (fun e : Event => ⟪P i, place e⟫) 0 = P i a
    have q : place (Pi.single a.succ 1) = EuclideanSpace.single a 1 := by ext j; simp [place, Pi.single_apply]
    unfold LCC2.D; rw [pl, ContinuousLinearMap.fderiv, ContinuousLinearMap.comp_apply, LCC2.placeL_eq, q]; simp [EuclideanSpace.inner_single_right]
end LCC30
