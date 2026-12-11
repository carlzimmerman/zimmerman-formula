import Mathlib.Order.Monotone.Basic
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Tactic

/-!
# CCC1 — the small algebra of a gated core-concentrated cold component

Lane CCC1, criteria `FROZEN_CRITERIA.md` section 7 (commit 0a4372ee08). Carl's decision (2026-12-11).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Model (additive reading): M(<r) = L + g eta M_bt h(r), with L the law on the baryons alone, g in {0, 1} the gate,
eta >= 0 the core's total in units of M_bt, and h(r) = r^2 / (r + a)^2 the Hernquist enclosed fraction.

* `gate_zero_model_eq`, `eta_zero_model_eq`: g = 0 or eta = 0 gives the law exactly (controls with the gate off are
  the law-only model, number for number).
* `hern_nonneg`, `hern_le_one`, `hern_mono`: 0 <= h <= 1 and h rises with r (r >= 0, a > 0), so 0 <= M_c(<r) <= M_c.
* `budget_sufficient`: eta <= 5.41 and M_bt <= M_b(<r_ta) give M_c = eta M_bt <= 5.41 M_b(<r_ta).
* `threshold_excludes`: with v_th the largest gate value over a finite control set, no control lies strictly above
  it, so the gate is zero on every control.
* `gate_on_raises`: with the gate on, eta > 0, M_bt > 0 and h > 0, the model is strictly above the law (MUTATE).
-/

namespace CCC1

noncomputable section

def model (L g eta Mbt h : ℝ) : ℝ := L + g * eta * Mbt * h
def hern (r a : ℝ) : ℝ := r ^ 2 / (r + a) ^ 2

theorem gate_zero_model_eq (L eta Mbt h : ℝ) : model L 0 eta Mbt h = L := by
  unfold model; ring

theorem eta_zero_model_eq (L g Mbt h : ℝ) : model L g 0 Mbt h = L := by
  unfold model; ring

theorem hern_nonneg (r a : ℝ) : 0 ≤ hern r a := by
  unfold hern; positivity

theorem hern_le_one (r a : ℝ) (hr : 0 ≤ r) (ha : 0 < a) : hern r a ≤ 1 := by
  unfold hern
  have hpos : 0 < (r + a) ^ 2 := by positivity
  rw [div_le_one hpos]
  nlinarith

theorem frac_mono (a : ℝ) (ha : 0 < a) (r₁ r₂ : ℝ) (h1 : 0 ≤ r₁) (h12 : r₁ ≤ r₂) :
    r₁ / (r₁ + a) ≤ r₂ / (r₂ + a) := by
  have p1 : 0 < r₁ + a := by linarith
  have p2 : 0 < r₂ + a := by linarith
  rw [div_le_div_iff₀ p1 p2]
  nlinarith

theorem hern_mono (a : ℝ) (ha : 0 < a) (r₁ r₂ : ℝ) (h1 : 0 ≤ r₁) (h12 : r₁ ≤ r₂) :
    hern r₁ a ≤ hern r₂ a := by
  have e : ∀ r, hern r a = (r / (r + a)) ^ 2 := fun r => by unfold hern; rw [div_pow]
  rw [e, e]
  have p1 : 0 ≤ r₁ / (r₁ + a) := by
    apply div_nonneg h1; linarith
  exact pow_le_pow_left₀ p1 (frac_mono a ha r₁ r₂ h1 h12) 2

theorem core_bounded (eta Mbt r a : ℝ) (he : 0 ≤ eta) (hM : 0 ≤ Mbt) (hr : 0 ≤ r) (ha : 0 < a) :
    0 ≤ eta * Mbt * hern r a ∧ eta * Mbt * hern r a ≤ eta * Mbt := by
  have h0 := hern_nonneg r a
  have h1 := hern_le_one r a hr ha
  have hc : 0 ≤ eta * Mbt := mul_nonneg he hM
  constructor
  · exact mul_nonneg hc h0
  · nlinarith

theorem budget_sufficient (eta Mbt Mbrta : ℝ) (he : eta ≤ 541 / 100)
    (hM : 0 ≤ Mbt) (hMr : Mbt ≤ Mbrta) : eta * Mbt ≤ 541 / 100 * Mbrta := by
  nlinarith

theorem threshold_excludes {ι : Type*} (s : Finset ι) (hs : s.Nonempty) (v : ι → ℝ) :
    ∀ i ∈ s, ¬ (v i > s.sup' hs v) := by
  intro i hi h
  exact absurd (Finset.le_sup' v hi) (not_le.mpr h)

theorem gate_on_raises (L eta Mbt h : ℝ) (he : 0 < eta) (hM : 0 < Mbt) (hh : 0 < h) :
    model L 1 eta Mbt h > L := by
  unfold model
  have : 0 < 1 * eta * Mbt * h := by positivity
  linarith

end

end CCC1
