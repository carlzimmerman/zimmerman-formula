import BHS1.Stationary

/-!
# HIL1 block V: the variation class of BHS1 A7 is the zero class

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). Restated in the lane from the
scoping check disclosed in the frozen criteria. BHS1 A7's `VarOK` asks `ContDiff ℝ ⊤` of every variation field; in
the pinned Mathlib the bare top of the smoothness scale is the analytic level, so a field that also has support in a
compact set inside the chart domain (which misses the origin) vanishes identically (`varOK_trivial`), and A7's
`HilbertIntegrated` then holds for the zero functional (`hilbertIntegrated_zero`). The pointwise results of A6 and the
GRAVCERT master theorem do not use `VarOK`. This lane states its own classes at the smooth level (`∞`).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

namespace HIL1
open BHS1.A5 BHS1.A6 BHS1.A7

/-- every field of an A7-admissible variation is identically zero: the class asks for the analytic level. -/
theorem varOK_field_zero {K : Set X} {f : X → ℝ} (hf : ContDiff ℝ ⊤ f) (hs : tsupport f ⊆ K)
    {U : Set ℝ} (hKD : K ⊆ D6 U) (x : X) : f x = 0 := by
  have ha : AnalyticOnNhd ℝ f Set.univ := hf.analyticOnNhd
  have h0 : (0 : X) ∉ K := fun hk => by
    have h2 := (hKD hk).2
    simp at h2
  have hev : f =ᶠ[nhds (0 : X)] 0 := ev_zero hs h0
  exact ha.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ (Set.mem_univ 0) hev
    (Set.mem_univ x)

theorem varOK_trivial {M Lam : ℝ} {δ : Var} {K : Set X} (h : VarOK M Lam δ K) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧ ∀ x, δ.lam x = 0 :=
  ⟨fun a b x => varOK_field_zero (h.cG a b) (h.sG a b) h.hKD x, fun x => varOK_field_zero h.cT h.sT h.hKD x,
    fun c x => varOK_field_zero (h.cP c) (h.sP c) h.hKD x, fun x => varOK_field_zero h.cl h.sl h.hKD x⟩

/-- so the cited premise holds for the zero functional: it constrains nothing beyond the zero variation. -/
theorem hilbertIntegrated_zero (s M Lam K : ℝ) : HilbertIntegrated s M Lam K (fun _ => 0) := by
  intro δ Kset hok _
  have hz := (varOK_trivial hok).1
  simp [hz]


end HIL1
