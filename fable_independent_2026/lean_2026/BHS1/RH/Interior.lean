import BHS1.RH.Stationary
/- BHS1 A11 repaired copy (criteria FROZEN_CRITERIA_A11.md): the variation class at ContDiff ℝ ∞ (smooth) in place of
   ContDiff ℝ ⊤ (analytic in the pinned Mathlib, which made the class the zero variation). Record file not edited. -/

/-!
# BHS1.H.Interior — addendum A9: the Painleve-Gullstrand SdS chart through the horizon

`BHS1.H.Covariant`, `BHS1.H.Variations` and `BHS1.H.Stationary` are A5, A6 and A7 re-checked on the wide domain
US = {r | 0 < r, f < 1} (A5-A8 used 0 < f < 1); the only edits are the module and namespace names, the definition
of `US`, its openness proof (Ioo 0 1 -> Iio 1) and the two one-line lemmas that read f < 1 from the membership
(`US_w`, `wS_pos`). This file adds:

* the domain map: the old domain is inside the new one (`old_sub_new`); every radius with f <= 0 is inside
  (`nonpos_in`), so the black-hole horizon f = 0 and the interior f < 0 are; witnesses (`horizon_witness`,
  `interior_witness`); f = 1 exactly where 2M/r + Lam r^2/3 = 0 (`f_eq_one_iff`); for M > 0, Lam >= 0 every
  r > 0 is inside (`all_radii`), so for Lam > 0 the cosmological horizon is inside as well;
* the clock inside: Q = 1 (A5's `Q_one`, any v); the unit normal n^a = (1, -v, 0, 0) (`nup0`, `nup1`, `nup2`,
  `nup3`) with g_ab n^a n^b = -1 for every v (`normal_unit`): the clock is timelike everywhere on the chart;
  g_TT = -f (`gTT_eq`), so d/dT is spacelike where f < 0 (`dT_spacelike_inside`) while the clock stays timelike;
  for s = +1, n^r = -sqrt(1 - f) < -1 where f < 0 (`infall_inside`: the clock falls inward faster than unit rate);
  for s = -1 the sign flips (`outgoing_inside`);
* the A5 and A7 main theorems at a horizon point and an interior point (`stealth_at_horizon`,
  `stealth_inside`, `stationary_on_wide_domain`).

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

namespace BHS1RH.A9

open Real BHS1H.A5 BHS1H.A6 BHS1RH.A7

noncomputable section

variable {s M Lam : ℝ}

/-! ## Domain map -/

/-- A5-A8's domain {0 < r, 0 < f < 1} is inside the wide one. -/
theorem old_sub_new : {r : ℝ | 0 < r ∧ 0 < fS M Lam r ∧ fS M Lam r < 1} ⊆ US M Lam :=
  fun _ hr => ⟨hr.1, hr.2.2⟩

/-- every radius with f <= 0 (the horizon f = 0 and the interior f < 0) is in the wide domain. -/
theorem nonpos_in {r : ℝ} (hr : 0 < r) (hf : fS M Lam r ≤ 0) : r ∈ US M Lam :=
  ⟨hr, by linarith⟩

/-- f = 1 exactly where 2M/r + Lam r^2/3 = 0 (where the PG shift vanishes). -/
theorem f_eq_one_iff (r : ℝ) : fS M Lam r = 1 ↔ wS M Lam r = 0 := by
  rw [fS_eq]; constructor <;> intro h <;> linarith

/-- for M > 0 and Lam >= 0 every radius r > 0 is in the wide domain (both horizons included when Lam > 0). -/
theorem all_radii {r : ℝ} (hM : 0 < M) (hL : 0 ≤ Lam) (hr : 0 < r) : r ∈ US M Lam := by
  refine ⟨hr, ?_⟩
  have h1 : 0 < 2 * M / r := div_pos (by linarith) hr
  have h2 : 0 ≤ Lam * r ^ 2 / 3 := by positivity
  unfold fS; linarith

/-- Schwarzschild horizon witness: M = 1, Lam = 0, r = 2 has f = 0 and is in the domain. -/
theorem horizon_witness : fS 1 0 2 = 0 ∧ (2 : ℝ) ∈ US 1 0 := by
  refine ⟨by norm_num [fS], nonpos_in (by norm_num) (by norm_num [fS])⟩

/-- interior witness: M = 1, Lam = 0, r = 1 has f = -1 and is in the domain. -/
theorem interior_witness : fS 1 0 1 = -1 ∧ (1 : ℝ) ∈ US 1 0 := by
  refine ⟨by norm_num [fS], nonpos_in (by norm_num) (by norm_num [fS])⟩

/-! ## The clock inside -/

lemma nup_val (v : ℝ → ℝ) (a : Fin 4) (x : X) : nup v a x = -gi v a 0 x := by
  simp [nup, nc_const, Fin.sum_univ_four]

theorem nup0 (v : ℝ → ℝ) (x : X) : nup v 0 x = 1 := by
  rw [nup_val]; simp [gi, gicf]
theorem nup1 (v : ℝ → ℝ) (x : X) : nup v 1 x = -v (x 1) := by
  rw [nup_val]; simp [gi, gicf]
theorem nup2 (v : ℝ → ℝ) (x : X) : nup v 2 x = 0 := by
  rw [nup_val]; simp [gi, gicf]
theorem nup3 (v : ℝ → ℝ) (x : X) : nup v 3 x = 0 := by
  rw [nup_val]; simp [gi, gicf]

/-- the clock's unit normal is timelike with norm -1 at every chart point, for every shift v
(no condition on f). -/
theorem normal_unit (v : ℝ → ℝ) (x : X) : ∑ a, ∑ b, g v a b x * nup v a x * nup v b x = -1 := by
  simp only [Fin.sum_univ_four, nup0, nup1, nup2, nup3, g, gcf]
  simp
  ring

/-- g_TT = -f on the SdS chart domain. -/
theorem gTT_eq (hs : s ^ 2 = 1) {x : X} (hx : x 1 ∈ US M Lam) : g (vS s M Lam) 0 0 x = -fS M Lam (x 1) := by
  have h1 := I1 hs hx
  simp only [g, gcf]
  simp
  rw [fS_eq]; nlinarith [h1]

/-- where f < 0, d/dT is spacelike (g_TT > 0), while the clock's normal stays timelike (`normal_unit`). -/
theorem dT_spacelike_inside (hs : s ^ 2 = 1) {x : X} (hx : x 1 ∈ US M Lam) (hf : fS M Lam (x 1) < 0) :
    0 < g (vS s M Lam) 0 0 x := by
  rw [gTT_eq hs hx]; linarith

lemma sqrt_gt_one {r : ℝ} (hf : fS M Lam r < 0) : 1 < Real.sqrt (wS M Lam r) := by
  have hw : 1 < wS M Lam r := by rw [fS_eq] at hf; linarith
  rw [show (1 : ℝ) = Real.sqrt 1 by simp]
  exact Real.sqrt_lt_sqrt (by norm_num) hw

/-- s = +1: inside, the clock's normal has n^r < -1 (it falls inward, toward r -> 0). -/
theorem infall_inside {x : X} (hf : fS M Lam (x 1) < 0) : nup (vS 1 M Lam) 1 x < -1 := by
  rw [nup1]; simp only [vS, one_mul]; linarith [sqrt_gt_one hf]

/-- s = -1: inside, n^r > 1 (the time-reversed, outgoing branch). -/
theorem outgoing_inside {x : X} (hf : fS M Lam (x 1) < 0) : 1 < nup (vS (-1) M Lam) 1 x := by
  rw [nup1]; simp only [vS, neg_one_mul, neg_neg]; exact sqrt_gt_one hf

/-! ## The A5 and A7 main theorems on the wide domain, at a horizon point and inside -/

/-- A5's equations at a black-hole horizon point (f = 0), off the axis. -/
theorem stealth_at_horizon (hs : s ^ 2 = 1) (mu gam K : ℝ) (hK : K ≠ 0) (W F dF dW : ℝ → ℝ)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0) (e : Fin 4 → X → ℝ) {x : X} (hr : 0 < x 1)
    (hf : fS M Lam (x 1) = 0) (hθ : Real.sin (x 2) ≠ 0) :
    (∀ b c, Eg (vS s M Lam) Lam mu gam K W F b c x = 0) ∧ ET (vS s M Lam) mu K x = 0 ∧
      (∀ m, EP (vS s M Lam) gam K dF dW e m x = 0) ∧ Elam (vS s M Lam) x = 0 ∧ Qc (vS s M Lam) x = 1 :=
  stealth_covariant hs mu gam K hK W F dF dW hW0 hF0 hdW0 e ⟨nonpos_in hr hf.le, hθ⟩

/-- A5's equations at an interior point (f < 0), off the axis. -/
theorem stealth_inside (hs : s ^ 2 = 1) (mu gam K : ℝ) (hK : K ≠ 0) (W F dF dW : ℝ → ℝ)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0) (e : Fin 4 → X → ℝ) {x : X} (hr : 0 < x 1)
    (hf : fS M Lam (x 1) < 0) (hθ : Real.sin (x 2) ≠ 0) :
    (∀ b c, Eg (vS s M Lam) Lam mu gam K W F b c x = 0) ∧ ET (vS s M Lam) mu K x = 0 ∧
      (∀ m, EP (vS s M Lam) gam K dF dW e m x = 0) ∧ Elam (vS s M Lam) x = 0 ∧ Qc (vS s M Lam) x = 1 :=
  stealth_covariant hs mu gam K hK W F dF dW hW0 hF0 hdW0 e ⟨nonpos_in hr hf.le, hθ⟩

/-- A7's main theorem, restated: on the wide domain (variations may be supported across the horizon and in the
interior), the total first variation of (A) is 0 under `HilbertIntegrated` (Carroll gr-qc/9712019v1 (4.66)). -/
theorem stationary_on_wide_domain {gam dF0 K' : ℝ} {δ : Var} {Ksupp : Set X} (hs : s ^ 2 = 1) (mu : ℝ) {W F : ℝ → ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) (dSgrav : Var → ℝ) (hH : HilbertIntegrated s M Lam K' dSgrav) (hok : VarOK M Lam δ Ksupp)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    dSgrav δ + deriv (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x)) 0 = 0 :=
  (stealth_action_stationary (gam := gam) hs mu K' hWc hFc hW hW0 hF hF0 dSgrav hH hok hsym).2.2

end

end BHS1RH.A9
