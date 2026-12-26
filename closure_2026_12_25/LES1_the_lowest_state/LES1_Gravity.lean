import LES1_Statement
import LCC1_Tools
/-! LES1: gravity's answer to a move (L2), by projection onto the closed space of slopes. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1 LCC1.Par

noncomputable abbrev Vec := Lp Space 2 (volume : Measure Space)

lemma grad_mem {f : Space → ℝ} (h : Test f) : MemLp (gradient f) 2 := h.grad_cont.memLp_of_hasCompactSupport h.grad_supp

/-- slopes of test functions -/
noncomputable def slopes : Submodule ℝ Vec where
  carrier := {g | ∃ f : Space → ℝ, Test f ∧ g =ᵐ[volume] gradient f}
  zero_mem' := ⟨0, ⟨contDiff_const, HasCompactSupport.zero⟩, by
    have : gradient (0 : Space → ℝ) = 0 := by funext x; exact gradient_const x (0:ℝ)
    rw [this]; exact Lp.coeFn_zero _ _ _⟩
  add_mem' := by
    rintro a b ⟨f, hf, ha⟩ ⟨g, hg, hb⟩
    refine ⟨fun x => f x + 1 * g x, ⟨hf.1.add (contDiff_const.mul hg.1), hf.2.add hg.2.mul_left⟩, ?_⟩
    filter_upwards [Lp.coeFn_add a b, ha, hb] with x h1 h2 h3
    rw [h1, Pi.add_apply, h2, h3, grad_add 1 (hf.diff x) (hg.diff x), one_smul]
  smul_mem' := by
    rintro t a ⟨f, hf, ha⟩
    have h0 : Test (0 : Space → ℝ) := ⟨contDiff_const, HasCompactSupport.zero⟩
    refine ⟨fun x => (0 : Space → ℝ) x + t * f x, ⟨h0.1.add (contDiff_const.mul hf.1), h0.2.add hf.2.mul_left⟩, ?_⟩
    filter_upwards [Lp.coeFn_smul t a, ha] with x h1 h2
    have : gradient (0 : Space → ℝ) x = 0 := gradient_const x (0:ℝ)
    rw [h1, Pi.smul_apply, h2, grad_add t (h0.diff x) (hf.diff x), this, zero_add]

noncomputable abbrev Slopes := slopes.topologicalClosure
instance : CompleteSpace Slopes := slopes.isClosed_topologicalClosure.completeSpace_coe

lemma inner_lp {A B : Space → Space} (ha : MemLp A 2) (hb : MemLp B 2) : ⟪ha.toLp A, hb.toLp B⟫ = ∫ x, ⟪A x, B x⟫ := by
  rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [ha.coeFn_toLp, hb.coeFn_toLp] with x h1 h2; rw [h1, h2])

lemma norm_lp {A : Space → Space} (ha : MemLp A 2) : ‖ha.toLp A‖ ^ 2 = ∫ x, ‖A x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner_lp]; exact integral_congr_ae (ae_of_all _ fun x => real_inner_self_eq_norm_sq _)

lemma test_mem {f : Space → ℝ} (h : Test f) : (grad_mem h).toLp (gradient f) ∈ slopes := ⟨f, h, MemLp.coeFn_toLp _⟩

/-- an answer, as a vector of the space -/
lemma answer_iff (c : Par) {Q : Space → Space} (hQ : MemLp Q 2) (V : Vec) :
    Answer c Q V ↔ V = -(4 * Real.pi * c.G) • Slopes.starProjection (hQ.toLp Q) := by
  set k := 4 * Real.pi * c.G
  set q := hQ.toLp Q
  have ip : ∀ {f : Space → ℝ} (h : Test f) (A : Vec), ⟪A, (grad_mem h).toLp (gradient f)⟫ = ∫ x, ⟪A x, gradient f x⟫ := fun h A => by
    rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [(grad_mem h).coeFn_toLp] with x h1; rw [h1])
  have iq : ∀ {f : Space → ℝ} (h : Test f), ⟪q, (grad_mem h).toLp (gradient f)⟫ = ∫ x, ⟪Q x, gradient f x⟫ := fun h => inner_lp hQ (grad_mem h)
  have pq : ∀ g ∈ Slopes, ⟪Slopes.starProjection q, g⟫ = ⟪q, g⟫ := fun g hg => by
    have := Slopes.starProjection_inner_eq_zero q g hg
    rw [inner_sub_left] at this; linarith
  constructor
  · intro h
    have mem : V ∈ Slopes := by
      refine Metric.mem_closure_iff.2 fun e he => ?_
      obtain ⟨f, hf, hd⟩ := h.slope (ENNReal.ofReal e) (ENNReal.ofReal_pos.2 he)
      refine ⟨_, test_mem hf, ?_⟩
      rw [Lp.dist_def]
      have : eLpNorm (⇑V - ⇑((grad_mem hf).toLp (gradient f))) 2 volume = eLpNorm (fun x => V x - gradient f x) 2 volume :=
        eLpNorm_congr_ae (by filter_upwards [(grad_mem hf).coeFn_toLp] with x h1; simp [h1])
      rw [this]
      exact (ENNReal.toReal_lt_toReal (hd.trans ENNReal.ofReal_lt_top).ne ENNReal.ofReal_ne_top).2 hd |>.trans_eq (ENNReal.toReal_ofReal he.le)
    set W : Vec := V - -k • Slopes.starProjection q with hW
    have wm : W ∈ Slopes := Slopes.sub_mem mem (Slopes.smul_mem _ (Slopes.starProjection_apply_mem _))
    have z : ⟪W, W⟫ = 0 := by
      have cl : IsClosed {g : Vec | ⟪W, g⟫ = 0} := isClosed_eq (continuous_const.inner continuous_id) continuous_const
      refine closure_minimal ?_ cl wm
      rintro g ⟨f, hf, hg⟩
      have e : g = (grad_mem hf).toLp (gradient f) := Lp.ext (hg.trans (grad_mem hf).coeFn_toLp.symm)
      change ⟪W, g⟫ = 0
      rw [e, hW, inner_sub_left, real_inner_smul_left, pq _ (slopes.le_topologicalClosure (test_mem hf)), ip hf, iq hf, h.poisson f hf]; ring
    exact sub_eq_zero.1 (inner_self_eq_zero.1 z)
  · rintro rfl
    set V : Vec := -k • Slopes.starProjection q with hV
    have mem : V ∈ Slopes := Slopes.smul_mem _ (Slopes.starProjection_apply_mem _)
    refine ⟨Lp.memLp V, fun d hd => ?_, fun f hf => ?_⟩
    · obtain ⟨g, ⟨f, hf, hg⟩, hl⟩ := EMetric.mem_closure_iff.1 mem d hd
      refine ⟨f, hf, ?_⟩
      rw [Lp.edist_def] at hl
      rwa [eLpNorm_congr_ae (show (fun x => V x - gradient f x) =ᵐ[volume] (⇑V - ⇑g) by filter_upwards [hg] with x h1; simp [h1])]
    · rw [← ip hf, ← iq hf, hV, real_inner_smul_left, pq _ (slopes.le_topologicalClosure (test_mem hf))]

lemma Answer.congr {c : Par} {Q V V' : Space → Space} (h : Answer c Q V) (e : V' =ᵐ[volume] V) : Answer c Q V' :=
  ⟨h.sq.ae_eq e.symm, fun d hd => by
    obtain ⟨f, hf, hl⟩ := h.slope d hd
    exact ⟨f, hf, by rwa [eLpNorm_congr_ae (show (fun x => V' x - gradient f x) =ᵐ[volume] fun x => V x - gradient f x by filter_upwards [e] with x h1; rw [h1])]⟩,
   fun f hf => by rw [← h.poisson f hf]; exact integral_congr_ae (by filter_upwards [e] with x h1; rw [h1])⟩

theorem l2 : L2 := by
  intro c Q hQ
  set V : Vec := -(4 * Real.pi * c.G) • Slopes.starProjection (hQ.toLp Q) with hV
  have aV := (answer_iff c hQ V).2 hV
  refine ⟨V, aV, fun V' h => ?_, ?_⟩
  · have e := h.sq.coeFn_toLp
    have := (answer_iff c hQ (h.sq.toLp V')).1 (h.congr e)
    rw [← hV] at this; rw [← this]; exact e.symm
  · have b : ‖V‖ ≤ 4 * Real.pi * c.G * ‖hQ.toLp Q‖ := by
      have k0 : 0 ≤ 4 * Real.pi * c.G := by have := c.hG; positivity
      rw [hV, norm_smul, norm_neg, Real.norm_of_nonneg k0]
      exact mul_le_mul_of_nonneg_left (Slopes.norm_starProjection_apply_le _) k0
    have e : ‖V‖ ^ 2 = ∫ x, ‖V x‖ ^ 2 := by
      rw [← real_inner_self_eq_norm_sq, L2.inner_def]; exact integral_congr_ae (ae_of_all _ fun x => real_inner_self_eq_norm_sq _)
    rw [← e, ← norm_lp hQ, ← mul_pow]; exact pow_le_pow_left₀ (norm_nonneg _) b 2

/-- any answer is no stronger than the move -/
lemma answer_le {c : Par} {Q V : Space → Space} (hQ : MemLp Q 2) (h : Answer c Q V) : ∫ x, ‖V x‖ ^ 2 ≤ (4 * Real.pi * c.G) ^ 2 * ∫ x, ‖Q x‖ ^ 2 := by
  obtain ⟨V0, -, u, b⟩ := l2 c Q hQ
  rwa [integral_congr_ae (show (fun x => ‖V x‖ ^ 2) =ᵐ[volume] fun x => ‖V0 x‖ ^ 2 by filter_upwards [u V h] with x h1; rw [h1])]

end LES1
