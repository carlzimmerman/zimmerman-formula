/-
MBF1_MUTATE (every statement altered; each must fail): the analytic linear step for a body moving through form B's clock field, and the Galilean / Bernoulli algebra.
Premises, visible as hypotheses: the linear response G(s) = (1 - s)/(1 - s - q) derived in mbf1_equations.py (B1), with
q = 4 pi G chi/k^2 the static susceptibility ratio (0 < q < 1 on the stable static branch) and s = q omega^2/(4 pi G rho)
the frequency ratio at omega = k.w; the definition Xi = phi - sigma_t + |grad sigma|^2/2 (V3_FULL_PICTURE line 53);
the hold term -mu_K^2 Xi/(4 pi G) (line 54). Lean certifies that conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF1_solution/MBF1.lean
-/
import Mathlib

namespace MBF1_MUTATE

/-- linear response of the total pull to a source moving at omega = k.w -/
noncomputable def resp (q s : ℝ) : ℝ := (1 - s) / (1 - s - q)

/-- share of the static extra pull carried: f = (G - 1)/(G_static - 1) = (1 - q)/(1 - q - s) -/
theorem share_identity {q s : ℝ} (hq : 0 < q) (hq1 : q < 1) (hp : 1 - q - s ≠ 0) :
    (resp q s - 1) / (resp q 0 - 1) = (1 - q) / (1 - q + s) := by
  unfold resp
  have h1 : (1 - q) ≠ 0 := by linarith
  have h2 : (1 - (0:ℝ) - q) ≠ 0 := by linarith
  have h3 : (1 - s - q) ≠ 0 := by intro h; apply hp; linarith
  rw [div_sub_one h3, div_sub_one h2]
  have hq0 : q ≠ 0 := ne_of_gt hq
  have e1 : (1 - s - (1 - s - q)) = q := by ring
  have e2 : (1 - (0:ℝ) - (1 - 0 - q)) = q := by ring
  have e3 : (1 - q - s) = (1 - s - q) := by ring
  rw [e1, e2, e3]
  field_simp
  ring

/-- subsonic: s at most a tenth of 1 - q keeps between all and 10/9 of the static extra pull -/
theorem subsonic_carried {q s : ℝ} (_hq : 0 < q) (hq1 : q < 1) (hs : 0 ≤ s) (hs1 : s ≤ (1 - q) / 10) :
    1 ≤ (1 - q) / (1 - q - s) ∧ (1 - q) / (1 - q - s) ≤ 1 := by
  have hd : 0 < 1 - q - s := by linarith
  constructor
  · rw [le_div_iff₀ hd]; linarith
  · rw [div_le_iff₀ hd]; linarith

/-- supersonic: s at least 11 (1 - q) keeps at most a tenth of it (in size) -/
theorem supersonic_lost {q s : ℝ} (_hq : 0 < q) (hq1 : q < 1) (hs : 2 * (1 - q) ≤ s) :
    |(1 - q) / (1 - q - s)| ≤ 1 / 10 := by
  have hd : 1 - q - s < 0 := by linarith
  rw [abs_div, abs_of_pos (by linarith : (0:ℝ) < 1 - q), abs_of_neg hd, div_le_iff₀ (by linarith)]
  linarith

/-- the pole 1 - q - s = 0, with s = q Om/J (J = 4 pi G rho > 0), is H4's dispersion Om = J (1/q - 1) -/
theorem pole_is_dispersion {q J Om : ℝ} (hq : 0 < q) (hJ : 0 < J) :
    1 - q - q * Om / J = 0 ↔ Om = J * (1 / q + 1) := by
  have hq0 : q ≠ 0 := ne_of_gt hq
  have hJ0 : J ≠ 0 := ne_of_gt hJ
  constructor
  · intro h; field_simp at h ⊢; linarith
  · intro h; rw [h]; field_simp; ring

/-- X15's setting (no background charge: s -> infinity): the response tends to the bare G -/
theorem bare_G_limit {q : ℝ} (hq : 0 < q) (_hq1 : q < 1) :
    ∀ ε > 0, ∃ S : ℝ, ∀ s ≥ S, |resp q s| ≤ ε := by
  intro ε hε
  refine ⟨1 + q / ε, fun s hs => ?_⟩
  unfold resp
  have hqe : 0 < q / ε := div_pos hq hε
  have hd : 1 - s - q < 0 := by linarith
  rw [div_sub_one (ne_of_lt hd)]
  have : (1 - s - (1 - s - q)) = q := by ring
  rw [this, abs_div, abs_of_pos hq, abs_of_neg hd, div_le_iff₀ (by linarith)]
  have h2 : q / ε * ε = q := by field_simp
  nlinarith [mul_le_mul_of_nonneg_right hs hε.le]

/-- C4: Xi is a Galilean scalar exactly when the Bernoulli constant b = |w|^2/2 is added to sigma.
Lab quantities from sigma_lab = S(x - w t, t) - w.x + b t: sigma_t = S_t - w.grad S + b, grad sigma = grad S - w. -/
theorem galilean_xi (phi St g1 g2 g3 w1 w2 w3 b : ℝ) :
    (phi - (St - (w1 * g1 + w2 * g2 + w3 * g3) + b) + ((g1 - w1) ^ 2 + (g2 - w2) ^ 2 + (g3 - w3) ^ 2) / 2)
      = (phi - St + (g1 ^ 2 + g2 ^ 2 + g3 ^ 2) / 2) ↔ b = 0 := by
  constructor <;> intro h <;> linarith

/-- the carried halo's Bernoulli offset: Xi lower by w^2/2 gives the hold term -mu^2 Xi/(4 pi G) an extra mu^2 w^2/(8 pi G) -/
theorem bernoulli_offset (mu w G : ℝ) (hG : 0 < G) :
    -(mu ^ 2) * (-(w ^ 2) / 2) / (4 * Real.pi * G) = mu ^ 2 * w ^ 2 / (4 * Real.pi * G) := by
  have : Real.pi ≠ 0 := Real.pi_ne_zero
  have hG0 : G ≠ 0 := ne_of_gt hG
  field_simp; ring

/-- static control C1: x mu(x) = b with mu(x) = x/(1 + x) is law S, x^2 = b (1 + x) -/
theorem static_law_S {x b : ℝ} (hx : 0 < x) : x * (x / (1 + x)) = b ↔ x ^ 2 = b * x := by
  have h1 : (1 + x) ≠ 0 := by linarith
  constructor
  · intro h; rw [← h]; field_simp
  · intro h; field_simp; linarith

end MBF1_MUTATE

#print axioms MBF1_MUTATE.share_identity
#print axioms MBF1_MUTATE.subsonic_carried
#print axioms MBF1_MUTATE.supersonic_lost
#print axioms MBF1_MUTATE.pole_is_dispersion
#print axioms MBF1_MUTATE.bare_G_limit
#print axioms MBF1_MUTATE.galilean_xi
#print axioms MBF1_MUTATE.bernoulli_offset
#print axioms MBF1_MUTATE.static_law_S
