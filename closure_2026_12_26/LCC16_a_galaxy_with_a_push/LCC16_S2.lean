import LCC16_Helper
/-! Every ripple of LCC14 keeps the names, and the action allows it under every change that does, also under those that do not end in space. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G Φ X : Rip k} {e : Event} {t : ℝ}

/-- a smooth function of time that ends in J and is one on a given bounded piece of J -/
lemma one_on {T : Set ℝ} (oJ : IsOpen J) (oc : J.OrdConnected) (cT : IsCompact T) (hT : T ⊆ J) (ne : T.Nonempty) : ∃ f : ℝ → ℝ, ContDiff ℝ ∞ f ∧ HasCompactSupport f ∧ tsupport f ⊆ J ∧ ∀ t ∈ T, f t = 1 := by
  obtain ⟨a, ha, la⟩ := cT.exists_isLeast ne; obtain ⟨b, hb, lb⟩ := cT.exists_isGreatest ne
  have ab : a ≤ b := la hb
  obtain ⟨d, d0, hd⟩ := Metric.isOpen_iff.1 oJ a (hT ha); obtain ⟨d', d0', hd'⟩ := Metric.isOpen_iff.1 oJ b (hT hb)
  set q := min d d' / 4 with hq
  have q0 : 0 < q := by have := lt_min d0 d0'; positivity
  have qd : q < d := by have := min_le_left d d'; have := lt_min d0 d0'; linarith
  have qd' : q < d' := by have := min_le_right d d'; have := lt_min d0 d0'; linarith
  let g : ContDiffBump ((a + b) / 2) := ⟨(b - a) / 2 + q / 2, (b - a) / 2 + q, by linarith, by linarith⟩
  refine ⟨g, g.contDiff, g.hasCompactSupport, ?_, fun t ht => g.one_of_mem_closedBall ?_⟩
  · rw [g.tsupport_eq, Real.closedBall_eq_Icc]
    refine (Icc_subset_Icc ?_ ?_).trans (oc.out (hd (show a - q ∈ Metric.ball a d from ?_)) (hd' (show b + q ∈ Metric.ball b d' from ?_)))
    · change a - q ≤ (a + b) / 2 - ((b - a) / 2 + q); linarith
    · change (a + b) / 2 + ((b - a) / 2 + q) ≤ b + q; linarith
    · rw [Metric.mem_ball, Real.dist_eq]; rw [show a - q - a = -q by ring, abs_neg, abs_of_pos q0]; exact qd
    · rw [Metric.mem_ball, Real.dist_eq]; rw [show b + q - b = q by ring, abs_of_pos q0]; exact qd'
  · rw [Real.closedBall_eq_Icc]; have := la ht; have := lb ht
    constructor
    · change (a + b) / 2 - ((b - a) / 2 + q / 2) ≤ t; linarith
    · change t ≤ (a + b) / 2 + ((b - a) / 2 + q / 2); linarith

theorem s2 : S2 := by
  intro k w K S Z h ep la J G hL W oJ oc A
  have E := W.env; have hS := E.home; have M := A.mo hL E oJ oc
  refine ⟨fun X cX => ?_, A.fair, A.fair', A.far, A.far', A.helper, A.across⟩
  rw [integral_congr_ae ((null hS).mono fun e hz => turn hS oJ A.fair cX hz)]
  obtain ⟨T, cT, hT, z⟩ := cX.off
  rcases T.eq_empty_or_nonempty with em | ne
  · subst em
    refine (integral_congr_ae (.of_forall fun e => ?_)).trans (integral_zero _ _)
    exact two_off' (time_cl cT) z (notMem_empty _)
  obtain ⟨f, cf, kf, sf, f1⟩ := one_on oJ oc cT hT ne
  have same : mulr (fun e => f (e 0)) X = X := by
    have g : ∀ {F : Type} [AddCommGroup F] [Module ℝ F] {v : Event → F}, (∀ e, e 0 ∉ T → v e = 0) → (fun e => f (e 0) • v e) = v := fun {F} _ _ {v} h => funext fun e => by
      by_cases he : e 0 ∈ T
      · rw [f1 _ he, one_smul]
      · rw [h e he, smul_zero]
    unfold mulr
    rw [g fun e he => (z e he).1, g fun e he => (z e he).2.1, g fun e he => (z e he).2.2.1, g fun e he => (z e he).2.2.2.1, g fun e he => (z e he).2.2.2.2.1, g fun e he => (z e he).2.2.2.2.2.1, g fun e he => (z e he).2.2.2.2.2.2.1]
    have : (fun j e => f (e 0) • X.x j e) = X.x := funext fun j => g fun e he => (z e he).2.2.2.2.2.2.2 j
    rw [this]
  have fX := cX.fd hS oJ; have sX := cX.sh hS oJ
  have l := LCC14.law E oJ oc M cX.fair fX sX cf kf sf
  have H := halves E oJ oc A.fair M.fd cX.fair fX sX cf kf sf
  rw [l, neg_add_cancel, ← integral_congr_ae ((null hS).mono fun e hz => form E oJ oc A.fair M.fd M.grow cX.fair cf sf hz), same] at H
  exact H
end LCC16
