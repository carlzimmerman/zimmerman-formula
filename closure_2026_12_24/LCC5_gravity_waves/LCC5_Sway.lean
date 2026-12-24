import LCC4_Soft
import LCC4_Weak
import LCC4_Total
import LCC5_Tide
/-! The world with a density ripple and a gravity wave, changed in all its fields at once: LCC4_Nudge once more, the wave's bending added to the ripple's. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the bending by ripple and wave together -/
noncomputable def rip {k : ℕ} (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) : Tab := bend a G.A G.B G.C e + tilt a γ e

lemma tilt_0 (a : ℝ → ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) (j : Fin 4) : tilt a γ e 0 j = 0 := rfl
lemma tilt_1 (a : ℝ → ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) (i : Fin 4) : tilt a γ e i 0 = 0 := by refine Fin.cases rfl (fun _ => rfl) i
lemma tilt_s (a : ℝ → ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) (i j : Fin 3) : tilt a γ e i.succ j.succ = a (e 0) ^ 2 * γ e i j := rfl

lemma sway_eq {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (r : ℝ) : sway F a G γ r = { stir F a G r with g := fun e => F.g e + r • rip a G γ e } := by
  have : (fun e => (stir F a G r).g e + r • tilt a γ e) = fun e => F.g e + r • rip a G γ e := by funext e; simp only [stir, rip, smul_add, add_assoc]
  unfold sway; rw [this]
lemma sway_g {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (r : ℝ) (e : Event) : (sway F a G γ r).g e = F.g e + r • rip a G γ e := by rw [sway_eq]
lemma sway_zero {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) : sway F a G γ 0 = F := by simp [sway, stir]

section
variable {k : ℕ} {T : Set ℝ} {a : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ}
lemma tilt_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hγ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => γ z i j) e) {e : Event} (he : e 0 ∈ T) (i j : Fin 4) : ContDiffAt ℝ ∞ (fun e => tilt a γ e i j) e := by
  refine Fin.cases ?_ (fun i => ?_) i
  · simp only [tilt_0]; exact contDiffAt_const
  · refine Fin.cases ?_ (fun j => ?_) j
    · simp only [tilt_1]; exact contDiffAt_const
    · simp only [tilt_s]; exact ((time_cd (hT _ he)).pow 2).mul (hγ i j e he)
lemma rip_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hG : Smooth T G) (hγ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => γ z i j) e) {e : Event} (he : e 0 ∈ T) (i j : Fin 4) : ContDiffAt ℝ ∞ (fun e => rip a G γ e i j) e :=
  (bend_cd hT hG he i j).add (tilt_cd hT hγ he i j)
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ} {t : Test k}

/-- a bounded piece of space-time outside which a test changes nothing, whatever small height the ripple has -/
lemma outsideW (hG : Smooth T G) (ht : Good T t) : ∃ K : Set Event, IsCompact K ∧ (∀ e ∈ K, e 0 ∈ T) ∧
    (∀ e ∉ K, ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) ∧
    ∀ᶠ r in 𝓝 (0 : ℝ), ∀ s, ∀ e ∉ K, dens w (spread M m st) (nudge (sway (base k a nu mu) a G γ r) t s) e - dens w (spread M m st) (sway (base k a nu mu) a G γ r) e = 0 := by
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
  have n1 : ∀ j, spot ((sway (base k a nu mu) a G γ r).v j) e ∉ K0 := fun j h => by
    have t0 : spot ((sway (base k a nu mu) a G γ r).v j) e 0 = e 0 := rfl
    have i0 : e 0 ∈ I := ⟨_, h, t0⟩
    refine he ⟨i0, ?_⟩
    rw [mem_closedBall_zero_iff]
    have h2 := hR _ h
    rw [spot_emb] at h2
    have h3 : ‖emb ((sway (base k a nu mu) a G γ r).v j e)‖ ≤ |r| * (|L| + 1) := by
      refine (emb_norm _).trans ?_
      have : (sway (base k a nu mu) a G γ r).v j e = r • G.v j e := by simp [sway, stir, uniform]
      rw [this, norm_smul, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left ((hL j e i0).trans ((le_abs_self L).trans (by linarith))) (abs_nonneg r)
    have h4 : ‖e‖ ≤ ‖e + emb ((sway (base k a nu mu) a G γ r).v j e)‖ + ‖emb ((sway (base k a nu mu) a G γ r).v j e)‖ := by
      have := norm_sub_le (e + emb ((sway (base k a nu mu) a G γ r).v j e)) (emb ((sway (base k a nu mu) a G γ r).v j e))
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

/-- the metric with ripple and change, read at the place x of the same time -/
noncomputable def gatW (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (t : Test k) (z : Z) (x : Event) : Tab := met (a (z.2.2 0)) (rip a G γ x) (t.H x) z.1 z.2.1
noncomputable def katW (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (t : Test k) (z : Z) : Slopes := slo (a (z.2.2 0)) (deriv a (z.2.2 0)) (slopes (rip a G γ) z.2.2) (slopes t.H z.2.2) z.1 z.2.1
noncomputable def bitzW (M m st : ℝ) (a : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (t : Test k) (j : Fin k) (z : Z) : ℝ :=
  M * √(-pair (gatW a G γ t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z))
    + m * (st * two G.y t.y z (there (G.v j) (t.V j) z) + two G.kap t.kap z (there (G.v j) (t.V j) z)) * lapse (gatW a G γ t z (there (G.v j) (t.V j) z))
noncomputable def modelW (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (t : Test k) (z : Z) : ℝ :=
  (Lag (gatW a G γ t z z.2.2) (katW a G γ t z) - w.lam * (vol (gatW a G γ t z z.2.2) * Theta (gatW a G γ t z z.2.2) (katW a G γ t z) ^ 2) - 2 * w.Lam * vol (gatW a G γ t z z.2.2)) / (16 * Real.pi * w.c.G)
  + vol (gatW a G γ t z z.2.2) * pushes nu mu G t z - ∑ j, bitzW (M j) (m j) (st j) a G γ t j z

/-- the density of the changed world is the explicit function, as long as the flux is below the threshold -/
lemma dens_modelW (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hγ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => γ z i j) e) (ht : Good T t) {e : Event} (he : e 0 ∈ T) (r s : ℝ)
    (low : (w.par ((nudge (sway (base k a nu mu) a G γ r) t s).mu e)).W (len ((nudge (sway (base k a nu mu) a G γ r) t s).g e) ((nudge (sway (base k a nu mu) a G γ r) t s).P e)) = 0) :
    dens w (spread M m st) (nudge (sway (base k a nu mu) a G γ r) t s) e = modelW w M m st a nu mu G γ t (r, s, e) := by
  have dif : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → DifferentiableAt ℝ F e := fun h => h.differentiableAt (by simp)
  have dc : ∀ x : ℝ, DifferentiableAt ℝ (fun _ : Event => x) e := fun x => differentiableAt_const _
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  have dn := (time_cd (hn _ he)).differentiableAt (by simp)
  have dm := (time_cd (hm _ he)).differentiableAt (by simp)
  have sl : slopes (nudge (sway (base k a nu mu) a G γ r) t s).g e = katW a G γ t (r, s, e) := by
    funext c i j
    have h0 := time_at (even_time (N := fun _ => 1) (hasDerivAt_const _ _) da i j)
    have h1 : D c (fun z : Event => even 1 (a (z 0)) i j) e = evk 1 (a (e 0)) 0 (deriv a (e 0)) c i j := congrFun (congrFun (congrFun (even_slopes (N := fun _ => 1) (hasDerivAt_const _ _) da) c) i) j
    have h2 := D_line h0.differentiableAt (dif (rip_cd hT hG hγ he i j)) (dif ((ht.H i j).1.contDiffAt)) r s c
    rw [h1] at h2
    refine Eq.trans ?_ h2
    unfold slopes; congr 1; funext z
    simp only [nudge, sway_g, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; rfl
  have ly : ∀ i : Fin 3, D i.succ (nudge (sway (base k a nu mu) a G γ r) t s).y e = r * D i.succ G.y e + s * D i.succ t.y e := fun i => by
    have h := D_line (dc 0) (dif (hG.y e he)) (dif (ht.y.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have lk : ∀ i : Fin 3, D i.succ (nudge (sway (base k a nu mu) a G γ r) t s).kap e = r * D i.succ G.kap e + s * D i.succ t.kap e := fun i => by
    have h := D_line (dc 0) (dif (hG.kap e he)) (dif (ht.kap.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have ln : ∀ i : Fin 3, D i.succ (nudge (sway (base k a nu mu) a G γ r) t s).nu e = r * D i.succ G.nu e + s * D i.succ t.nu e := fun i => by
    have h := D_line dn (dif (hG.nu e he)) (dif (ht.nu.1.contDiffAt)) r s i.succ
    rw [timeline nu, zero_add] at h; exact h
  have lm : ∀ i : Fin 3, D i.succ (nudge (sway (base k a nu mu) a G γ r) t s).mu e = r * D i.succ G.mu e + s * D i.succ t.mu e := fun i => by
    have h := D_line dm (dif (hG.mu e he)) (dif (ht.mu.1.contDiffAt)) r s i.succ
    rw [timeline mu, zero_add] at h; exact h
  have sp : ∀ j, spot ((nudge (sway (base k a nu mu) a G γ r) t s).v j) e = there (G.v j) (t.V j) (r, s, e) := fun j => by
    rw [spot_emb]; simp only [nudge, sway, stir, uniform, there, zero_add, map_add, map_smul, add_assoc]
  have pc : ∀ j, pace ((nudge (sway (base k a nu mu) a G γ r) t s).v j) e = speed (G.v j) (t.V j) (r, s, e) := fun j => by
    unfold pace speed; congr 1; funext i
    have h := D_line (dc 0) (dif (at_coord (hG.v j e he) i)) (dif (at_coord ((ht.V j).1.contDiffAt) i)) r s 0
    rw [show D 0 (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h
    rw [← h]; simp [nudge, sway, stir, uniform]
  have g0 : (nudge (sway (base k a nu mu) a G γ r) t s).g e = gatW a G γ t (r, s, e) e := by simp only [nudge, sway_g]; rfl
  have gs : ∀ j, (nudge (sway (base k a nu mu) a G γ r) t s).g (there (G.v j) (t.V j) (r, s, e)) = gatW a G γ t (r, s, e) (there (G.v j) (t.V j) (r, s, e)) := fun j => by
    have : (there (G.v j) (t.V j) (r, s, e)) 0 = e 0 := by simp [there, emb_zero]
    simp only [nudge, sway_g, uniform, gatW, met, this]
  have ys : ∀ x, (nudge (sway (base k a nu mu) a G γ r) t s).y x = two G.y t.y (r, s, e) x := fun x => by simp [nudge, sway, stir, uniform, two]
  have ks : ∀ x, (nudge (sway (base k a nu mu) a G γ r) t s).kap x = two G.kap t.kap (r, s, e) x := fun x => by simp [nudge, sway, stir, uniform, two]
  have ns : (nudge (sway (base k a nu mu) a G γ r) t s).nu e = nu (e 0) + two G.nu t.nu (r, s, e) e := by simp [nudge, sway, stir, uniform, two, add_assoc]
  have ms : (nudge (sway (base k a nu mu) a G γ r) t s).mu e = mu (e 0) + two G.mu t.mu (r, s, e) e := by simp [nudge, sway, stir, uniform, two, add_assoc]
  unfold dens
  rw [low, sub_zero]
  simp only [sl, sp, pc, gs, ys, ks, ns, ms, g0]
  unfold modelW pushes drift along
  simp only [ly, lk, ln, lm]
  congr 2
  simp only [nudge, sway, stir, uniform, zero_add, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]

/-- near the uniform world the flux is below the threshold -/
lemma belowW (hthr : Continuous w.thr) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hγ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => γ z i j) e) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), (w.par ((nudge (sway (base k a nu mu) a G γ z.1.1) t z.1.2).mu z.2)).W
      (len ((nudge (sway (base k a nu mu) a G γ z.1.1) t z.1.2).g z.2) ((nudge (sway (base k a nu mu) a G γ z.1.1) t z.1.2).P z.2)) = 0 := by
  let F := fun z : (ℝ × ℝ) × Event => nudge (sway (base k a nu mu) a G γ z.1.1) t z.1.2
  have q2 : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {φ : Event → E}, ContDiffAt ℝ ∞ φ e → ContinuousAt (fun z : (ℝ × ℝ) × Event => φ z.2) ((0, 0), e) := fun h =>
    ContinuousAt.comp (f := fun z : (ℝ × ℝ) × Event => z.2) (x := ((0, 0), e)) h.continuousAt continuousAt_snd
  have c1 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.1) ((0, 0), e) := by fun_prop
  have c2 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.2) ((0, 0), e) := by fun_prop
  have cP : ∀ i : Fin 3, ContinuousAt (fun z => (F z).P z.2 i) ((0, 0), e) := fun i => by
    have : (fun z => (F z).P z.2 i) = fun z : (ℝ × ℝ) × Event => z.1.1 * G.P z.2 i + z.1.2 * t.P z.2 i := by funext z; simp [F, nudge, sway, stir, uniform]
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
    refine (((q2 h0).add (c1.mul (q2 (rip_cd hT hG hγ he i j)))).add (c2.mul (q2 ((ht.H i j).1.contDiffAt)))).congr (Eventually.of_forall fun z => ?_)
    simp only [F, nudge, sway_g, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; rfl
  have cmu : ContinuousAt (fun z => (F z).mu z.2) ((0, 0), e) := ((q2 (time_cd (hm _ he))).add (c1.mul (q2 (hG.mu e he)))).add (c2.mul (q2 (ht.mu.1.contDiffAt)))
  have cl : ContinuousAt (fun z => len ((F z).g z.2) ((F z).P z.2)) ((0, 0), e) := by
    have : ContinuousAt (fun z => ∑ i : Fin 3, ∑ j : Fin 3, (F z).g z.2 i.succ j.succ * (F z).P z.2 i * (F z).P z.2 j) ((0, 0), e) := by
      simp only [Fin.sum_univ_three]
      have c := fun i j : Fin 3 => ((cg i.succ j.succ).fun_mul (cP i)).fun_mul (cP j)
      exact (((c 0 0).fun_add (c 0 1)).fun_add (c 0 2)).fun_add (((c 1 0).fun_add (c 1 1)).fun_add (c 1 2)) |>.fun_add (((c 2 0).fun_add (c 2 1)).fun_add (c 2 2))
    exact this.sqrt
  have l0 : len ((F ((0, 0), e)).g e) ((F ((0, 0), e)).P e) = 0 := by simp [F, nudge, sway, stir, uniform, len]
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

end LCC5
