import LCC6_Statement
import LCC5_SoftW
/-! The world with any ripple at all, changed in all its fields at once: LCC5_Sway once more, the metric's part now any smooth table β. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-- a ripple of LCC4 in all fields but the metric, and any table β in the metric -/
noncomputable def layer {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) (r : ℝ) : World k := { stir F a G r with g := fun e => F.g e + r • β e }
lemma layer_g {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) (r : ℝ) (e : Event) : (layer F a G β r).g e = F.g e + r • β e := rfl
lemma layer_zero {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) : layer F a G β 0 = F := by simp [layer, stir]

/-- what of the ripple R stands outside the shift and the bending of shape -/
noncomputable def core {k : ℕ} (a : ℝ → ℝ) (R : Small k) : Ripple k := ⟨tick R, fun _ => 0, swell a R, R.y, R.nu, R.kap, R.mu, R.P, R.Q, R.Z, R.Xi, R.v⟩
lemma lay_layer {k : ℕ} (F : World k) (a : ℝ → ℝ) (R : Small k) : lay F R = layer F a (core a R) R.h := rfl

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {β : Event → Tab} {t : Test k}

/-- a bounded piece of space-time outside which a test changes nothing, whatever small height the ripple has -/
lemma outsideB (hG : Smooth T G) (ht : Good T t) : ∃ K : Set Event, IsCompact K ∧ (∀ e ∈ K, e 0 ∈ T) ∧
    (∀ e ∉ K, ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) ∧
    ∀ᶠ r in 𝓝 (0 : ℝ), ∀ s, ∀ e ∉ K, dens w (spread M m st) (nudge (layer (base k a nu mu) a G β r) t s) e - dens w (spread M m st) (layer (base k a nu mu) a G β r) e = 0 := by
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
  have n1 : ∀ j, spot ((layer (base k a nu mu) a G β r).v j) e ∉ K0 := fun j h => by
    have t0 : spot ((layer (base k a nu mu) a G β r).v j) e 0 = e 0 := rfl
    have i0 : e 0 ∈ I := ⟨_, h, t0⟩
    refine he ⟨i0, ?_⟩
    rw [mem_closedBall_zero_iff]
    have h2 := hR _ h
    rw [spot_emb] at h2
    have h3 : ‖emb ((layer (base k a nu mu) a G β r).v j e)‖ ≤ |r| * (|L| + 1) := by
      refine (emb_norm _).trans ?_
      have : (layer (base k a nu mu) a G β r).v j e = r • G.v j e := by simp [layer, stir, uniform]
      rw [this, norm_smul, Real.norm_eq_abs]
      exact mul_le_mul_of_nonneg_left ((hL j e i0).trans ((le_abs_self L).trans (by linarith))) (abs_nonneg r)
    have h4 : ‖e‖ ≤ ‖e + emb ((layer (base k a nu mu) a G β r).v j e)‖ + ‖emb ((layer (base k a nu mu) a G β r).v j e)‖ := by
      have := norm_sub_le (e + emb ((layer (base k a nu mu) a G β r).v j e)) (emb ((layer (base k a nu mu) a G β r).v j e))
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
noncomputable def gatB (a : ℝ → ℝ) (β : Event → Tab) (t : Test k) (z : Z) (x : Event) : Tab := met (a (z.2.2 0)) (β x) (t.H x) z.1 z.2.1
noncomputable def katB (a : ℝ → ℝ) (β : Event → Tab) (t : Test k) (z : Z) : Slopes := slo (a (z.2.2 0)) (deriv a (z.2.2 0)) (slopes β z.2.2) (slopes t.H z.2.2) z.1 z.2.1
noncomputable def bitzB (M m st : ℝ) (a : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) (t : Test k) (j : Fin k) (z : Z) : ℝ :=
  M * √(-pair (gatB a β t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z))
    + m * (st * two G.y t.y z (there (G.v j) (t.V j) z) + two G.kap t.kap z (there (G.v j) (t.V j) z)) * lapse (gatB a β t z (there (G.v j) (t.V j) z))
noncomputable def modelB (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) (t : Test k) (z : Z) : ℝ :=
  (Lag (gatB a β t z z.2.2) (katB a β t z) - w.lam * (vol (gatB a β t z z.2.2) * Theta (gatB a β t z z.2.2) (katB a β t z) ^ 2) - 2 * w.Lam * vol (gatB a β t z z.2.2)) / (16 * Real.pi * w.c.G)
  + vol (gatB a β t z z.2.2) * pushes nu mu G t z - ∑ j, bitzB (M j) (m j) (st j) a G β t j z

/-- the density of the changed world is the explicit function, as long as the flux is below the threshold -/
lemma dens_modelB (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : Good T t) {e : Event} (he : e 0 ∈ T) (r s : ℝ)
    (low : (w.par ((nudge (layer (base k a nu mu) a G β r) t s).mu e)).W (len ((nudge (layer (base k a nu mu) a G β r) t s).g e) ((nudge (layer (base k a nu mu) a G β r) t s).P e)) = 0) :
    dens w (spread M m st) (nudge (layer (base k a nu mu) a G β r) t s) e = modelB w M m st a nu mu G β t (r, s, e) := by
  have dif : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → DifferentiableAt ℝ F e := fun h => h.differentiableAt (by simp)
  have dc : ∀ x : ℝ, DifferentiableAt ℝ (fun _ : Event => x) e := fun x => differentiableAt_const _
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  have dn := (time_cd (hn _ he)).differentiableAt (by simp)
  have dm := (time_cd (hm _ he)).differentiableAt (by simp)
  have sl : slopes (nudge (layer (base k a nu mu) a G β r) t s).g e = katB a β t (r, s, e) := by
    funext c i j
    have h0 := time_at (even_time (N := fun _ => 1) (hasDerivAt_const _ _) da i j)
    have h1 : D c (fun z : Event => even 1 (a (z 0)) i j) e = evk 1 (a (e 0)) 0 (deriv a (e 0)) c i j := congrFun (congrFun (congrFun (even_slopes (N := fun _ => 1) (hasDerivAt_const _ _) da) c) i) j
    have h2 := D_line h0.differentiableAt (dif (hβ i j e he)) (dif ((ht.H i j).1.contDiffAt)) r s c
    rw [h1] at h2
    refine Eq.trans ?_ h2
    unfold slopes; congr 1
  have ly : ∀ i : Fin 3, D i.succ (nudge (layer (base k a nu mu) a G β r) t s).y e = r * D i.succ G.y e + s * D i.succ t.y e := fun i => by
    have h := D_line (dc 0) (dif (hG.y e he)) (dif (ht.y.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have lk : ∀ i : Fin 3, D i.succ (nudge (layer (base k a nu mu) a G β r) t s).kap e = r * D i.succ G.kap e + s * D i.succ t.kap e := fun i => by
    have h := D_line (dc 0) (dif (hG.kap e he)) (dif (ht.kap.1.contDiffAt)) r s i.succ
    rw [show D i.succ (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h; exact h
  have ln : ∀ i : Fin 3, D i.succ (nudge (layer (base k a nu mu) a G β r) t s).nu e = r * D i.succ G.nu e + s * D i.succ t.nu e := fun i => by
    have h := D_line dn (dif (hG.nu e he)) (dif (ht.nu.1.contDiffAt)) r s i.succ
    rw [timeline nu, zero_add] at h; exact h
  have lm : ∀ i : Fin 3, D i.succ (nudge (layer (base k a nu mu) a G β r) t s).mu e = r * D i.succ G.mu e + s * D i.succ t.mu e := fun i => by
    have h := D_line dm (dif (hG.mu e he)) (dif (ht.mu.1.contDiffAt)) r s i.succ
    rw [timeline mu, zero_add] at h; exact h
  have sp : ∀ j, spot ((nudge (layer (base k a nu mu) a G β r) t s).v j) e = there (G.v j) (t.V j) (r, s, e) := fun j => by
    rw [spot_emb]; simp only [nudge, layer, stir, uniform, there, zero_add, map_add, map_smul, add_assoc]
  have pc : ∀ j, pace ((nudge (layer (base k a nu mu) a G β r) t s).v j) e = speed (G.v j) (t.V j) (r, s, e) := fun j => by
    unfold pace speed; congr 1; funext i
    have h := D_line (dc 0) (dif (at_coord (hG.v j e he) i)) (dif (at_coord ((ht.V j).1.contDiffAt) i)) r s 0
    rw [show D 0 (fun _ : Event => (0 : ℝ)) e = 0 by simp [D], zero_add] at h
    rw [← h]; simp [nudge, layer, stir, uniform]
  have g0 : (nudge (layer (base k a nu mu) a G β r) t s).g e = gatB a β t (r, s, e) e := by simp only [nudge, layer_g]; rfl
  have gs : ∀ j, (nudge (layer (base k a nu mu) a G β r) t s).g (there (G.v j) (t.V j) (r, s, e)) = gatB a β t (r, s, e) (there (G.v j) (t.V j) (r, s, e)) := fun j => by
    have : (there (G.v j) (t.V j) (r, s, e)) 0 = e 0 := by simp [there, emb_zero]
    simp only [nudge, layer_g, uniform, gatB, met, this]
  have ys : ∀ x, (nudge (layer (base k a nu mu) a G β r) t s).y x = two G.y t.y (r, s, e) x := fun x => by simp [nudge, layer, stir, uniform, two]
  have ks : ∀ x, (nudge (layer (base k a nu mu) a G β r) t s).kap x = two G.kap t.kap (r, s, e) x := fun x => by simp [nudge, layer, stir, uniform, two]
  have ns : (nudge (layer (base k a nu mu) a G β r) t s).nu e = nu (e 0) + two G.nu t.nu (r, s, e) e := by simp [nudge, layer, stir, uniform, two, add_assoc]
  have ms : (nudge (layer (base k a nu mu) a G β r) t s).mu e = mu (e 0) + two G.mu t.mu (r, s, e) e := by simp [nudge, layer, stir, uniform, two, add_assoc]
  unfold dens
  rw [low, sub_zero]
  simp only [sl, sp, pc, gs, ys, ks, ns, ms, g0]
  unfold modelB pushes drift along
  simp only [ly, lk, ln, lm]
  congr 2
  simp only [nudge, layer, stir, uniform, zero_add, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul]

/-- near the uniform world the flux is below the threshold -/
lemma belowB (hthr : Continuous w.thr) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), (w.par ((nudge (layer (base k a nu mu) a G β z.1.1) t z.1.2).mu z.2)).W
      (len ((nudge (layer (base k a nu mu) a G β z.1.1) t z.1.2).g z.2) ((nudge (layer (base k a nu mu) a G β z.1.1) t z.1.2).P z.2)) = 0 := by
  let F := fun z : (ℝ × ℝ) × Event => nudge (layer (base k a nu mu) a G β z.1.1) t z.1.2
  have q2 : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {φ : Event → E}, ContDiffAt ℝ ∞ φ e → ContinuousAt (fun z : (ℝ × ℝ) × Event => φ z.2) ((0, 0), e) := fun h =>
    ContinuousAt.comp (f := fun z : (ℝ × ℝ) × Event => z.2) (x := ((0, 0), e)) h.continuousAt continuousAt_snd
  have c1 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.1) ((0, 0), e) := by fun_prop
  have c2 : ContinuousAt (fun z : (ℝ × ℝ) × Event => z.1.2) ((0, 0), e) := by fun_prop
  have cP : ∀ i : Fin 3, ContinuousAt (fun z => (F z).P z.2 i) ((0, 0), e) := fun i => by
    have : (fun z => (F z).P z.2 i) = fun z : (ℝ × ℝ) × Event => z.1.1 * G.P z.2 i + z.1.2 * t.P z.2 i := by funext z; simp [F, nudge, layer, stir, uniform]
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
    refine (((q2 h0).add (c1.mul (q2 (hβ i j e he)))).add (c2.mul (q2 ((ht.H i j).1.contDiffAt)))).congr (Eventually.of_forall fun z => ?_)
    simp only [F, nudge, layer_g, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; rfl
  have cmu : ContinuousAt (fun z => (F z).mu z.2) ((0, 0), e) := ((q2 (time_cd (hm _ he))).add (c1.mul (q2 (hG.mu e he)))).add (c2.mul (q2 (ht.mu.1.contDiffAt)))
  have cl : ContinuousAt (fun z => len ((F z).g z.2) ((F z).P z.2)) ((0, 0), e) := by
    have : ContinuousAt (fun z => ∑ i : Fin 3, ∑ j : Fin 3, (F z).g z.2 i.succ j.succ * (F z).P z.2 i * (F z).P z.2 j) ((0, 0), e) := by
      simp only [Fin.sum_univ_three]
      have c := fun i j : Fin 3 => ((cg i.succ j.succ).fun_mul (cP i)).fun_mul (cP j)
      exact (((c 0 0).fun_add (c 0 1)).fun_add (c 0 2)).fun_add (((c 1 0).fun_add (c 1 1)).fun_add (c 1 2)) |>.fun_add (((c 2 0).fun_add (c 2 1)).fun_add (c 2 2))
    exact this.sqrt
  have l0 : len ((F ((0, 0), e)).g e) ((F ((0, 0), e)).P e) = 0 := by simp [F, nudge, layer, stir, uniform, len]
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

end LCC6
