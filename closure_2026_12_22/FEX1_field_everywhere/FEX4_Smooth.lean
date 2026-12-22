import FEX4_Statement
import FEX2_Main

/-! FEX4: with interior smoothness of weak solutions as the ONE named premise, every isolated body has exactly one continuous field, at every point the gradient of
a C^1 potential. For a round smooth body no unproved premise is used. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX4.C
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves Round)
open FEX2 (Isolated RoundLump)

/-- two functions continuous on an open set that agree almost everywhere there agree everywhere there -/
lemma agree {φ ψ : Space → ℝ} {U : Set Space} (hU : IsOpen U) (hφ : ContinuousOn φ U) (hψ : ContinuousOn ψ U)
    (h : ∀ᵐ x : Space ∂volume, x ∈ U → φ x = ψ x) : ∀ x ∈ U, φ x = ψ x := by
  have h1 : φ =ᵐ[volume.restrict U] ψ := (ae_restrict_iff' hU.measurableSet).2 h
  exact fun x hx => Measure.eqOn_open_of_ae_eq h1 hU hφ hψ hx

/-- gluing: a C^1 version on every ball gives one C^1 potential on all of space -/
lemma glue {u : Space → ℝ} {g : Space → Space}
    (h : ∀ R : ℝ, 0 < R → ∃ φ : Space → ℝ, ContDiffOn ℝ 1 φ (ball 0 R) ∧ ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R → φ x = u x ∧ gradient φ x = g x) :
    ∃ v : Space → ℝ, ContDiff ℝ 1 v ∧ (fun x => gradient v x) =ᵐ[volume] g := by
  choose φ h1 h2 using fun n : ℕ => h (n + 1) (by positivity)
  have same : ∀ m n : ℕ, m ≤ n → ∀ x ∈ ball (0 : Space) (m + 1), φ n x = φ m x := by
    intro m n hmn
    have hsub : ball (0 : Space) (m + 1) ⊆ ball (0 : Space) (n + 1) := ball_subset_ball (by exact_mod_cast Nat.add_le_add_right hmn 1)
    apply agree isOpen_ball ((h1 n).continuousOn.mono hsub) (h1 m).continuousOn
    filter_upwards [h2 m, h2 n] with x a b hx
    rw [(b (hsub hx)).1, (a hx).1]
  let v : Space → ℝ := fun x => φ ⌈‖x‖⌉₊ x
  have hv : ∀ n : ℕ, ∀ x ∈ ball (0 : Space) (n + 1), v x = φ n x := by
    intro n x hx
    have hx1 : x ∈ ball (0 : Space) ((⌈‖x‖⌉₊ : ℕ) + 1) := by
      rw [mem_ball_zero_iff]; exact lt_of_le_of_lt (Nat.le_ceil _) (lt_add_one _)
    rcases le_total ⌈‖x‖⌉₊ n with hc | hc
    · exact (same _ _ hc x hx1).symm
    · exact same _ _ hc x hx
  have hev : ∀ n : ℕ, ∀ x ∈ ball (0 : Space) (n + 1), v =ᶠ[𝓝 x] φ n := fun n x hx =>
    Filter.eventually_of_mem (isOpen_ball.mem_nhds hx) (hv n)
  refine ⟨v, contDiff_iff_contDiffAt.2 fun x => ?_, ?_⟩
  · have hx : x ∈ ball (0 : Space) ((⌈‖x‖⌉₊ : ℕ) + 1) := by
      rw [mem_ball_zero_iff]; exact lt_of_le_of_lt (Nat.le_ceil _) (lt_add_one _)
    exact ((h1 _).contDiffAt (isOpen_ball.mem_nhds hx)).congr_of_eventuallyEq (hev _ x hx)
  · filter_upwards [ae_all_iff.2 h2] with x hx
    have hx1 : x ∈ ball (0 : Space) ((⌈‖x‖⌉₊ : ℕ) + 1) := by
      rw [mem_ball_zero_iff]; exact lt_of_le_of_lt (Nat.le_ceil _) (lt_add_one _)
    rw [← (hx _ hx1).2]
    unfold gradient
    rw [(hev _ x hx1).fderiv_eq]

lemma grad_continuous {v : Space → ℝ} (h : ContDiff ℝ 1 v) : Continuous fun x => gradient v x :=
  (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (h.continuous_fderiv (by simp))

/-- being a field of the body does not depend on a set of volume zero -/
lemma isolated_congr {K : SOB1.Coef} {f : Space → ℝ} {g g' : Space → Space} (h : Isolated K f g) (e : g' =ᵐ[volume] g) : Isolated K f g' := by
  obtain ⟨⟨u, hu⟩, hs, f0, p, hr, he⟩ := h
  refine ⟨⟨u, hu.meas_u, hu.meas_g.congr e.symm, hu.sq_u, fun R => ?_, fun ψ hψ v => ?_⟩, fun φ hφ => ?_, f0, p, hr, ?_⟩
  · exact (hu.sq_g R).congr (ae_restrict_of_ae (e.mono fun x hx => by simp only [hx]))
  · rw [hu.weak ψ hψ v]
    congr 1
    exact integral_congr_ae (e.mono fun x hx => by simp only [hx])
  · have e2 : (fun x => inner ℝ (K.Df (g x)) (gradient φ x)) =ᵐ[volume] fun x => inner ℝ (K.Df (g' x)) (gradient φ x) :=
      e.mono fun x hx => by simp only [hx]
    exact ⟨(hs φ hφ).1.congr e2, by rw [← integral_congr_ae e2]; exact (hs φ hφ).2⟩
  · refine he.congr (e.mono fun x hx => ?_)
    change Spine4.S2b.formBBregman K (p x) (g x - p x) = Spine4.S2b.formBBregman K (p x) (g' x - p x)
    rw [hx]

lemma eq_of_continuous {g g' : Space → Space} (h : Continuous g) (h' : Continuous g') (e : g' =ᵐ[volume] g) : g' = g :=
  (Continuous.ae_eq_iff_eq volume h' h).1 e

end FEX4.C

/-- target 1 -/
theorem FEX4.smoothFromOneTheorem (K : SOB1.Coef) : FEX4.SmoothFromOneTheorem K := by
  intro hI f hf hfc hf0
  obtain ⟨g, hg, hu⟩ := FEX2.oneField K f hf hfc hf0
  obtain ⟨u, pu⟩ := hg.1
  obtain ⟨v, v1, v2⟩ := FEX4.C.glue (hI f u g hf hfc pu hg.2.1)
  refine ⟨fun x => gradient v x, FEX4.C.isolated_congr hg v2, FEX4.C.grad_continuous v1, ⟨v, v1, fun x => rfl⟩, fun g' h' c' => ?_⟩
  exact FEX4.C.eq_of_continuous (FEX4.C.grad_continuous v1) c' ((hu g' h').trans v2.symm)

/-- target 2 -/
theorem FEX4.roundSmooth (K : SOB1.Coef) : FEX4.RoundSmooth K := by
  intro f hf hfc hf0 hr
  obtain ⟨u, p, hR, hP, hS⟩ := FEX1.A23.roundGalaxy K f hf hfc hf0 hr
  have he : FEX2.Isolated K f p := by
    refine ⟨⟨u, hP⟩, hS, f, p, ⟨hf, hfc, hf0, hr, rfl, hR, hS⟩, ?_⟩
    have : Astra63.Gap.energy K p (fun x => p x - p x) = fun _ => (0 : ℝ) := by
      funext x; simp [Astra63.Gap.energy, Spine4.S2b.formBBregman]
    rw [this]; exact MeasureTheory.integrable_zero _ _ _
  obtain ⟨g0, -, hu⟩ := FEX2.oneField K f hf.continuous hfc hf0
  exact ⟨p, hR, he, hR.cont, fun g hg hc => FEX4.C.eq_of_continuous hR.cont hc ((hu g hg).trans (hu p he).symm)⟩

#print axioms FEX4.smoothFromOneTheorem
#print axioms FEX4.roundSmooth
