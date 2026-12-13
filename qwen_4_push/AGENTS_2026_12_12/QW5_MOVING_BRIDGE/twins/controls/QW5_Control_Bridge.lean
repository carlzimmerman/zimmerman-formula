import Unheld
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! QW4_MOVING_ACTION step 4. H2 is needed only at s = 0.
Both the frozen H2 and the spherical H2 with u² imply this instance. -/
open Set
namespace Astra63.Bridge

abbrev I : Set ℝ := Icc 0 (1/25)

theorem fromRadial {b x T q f : ℝ} {C Q p : ℝ → ℝ}
    (smooth : ∀ s ∈ I, ContDiffAt ℝ 2 C s)
    (edge : p 0*x^2 = Q 0-C 0)
    (cap : ∀ s ∈ I, |p s| < 1)
    (radial : ∀ s ∈ I, deriv (deriv C) s + 2*deriv C s/(1-s) =
      -(b^2)*(Q s-C s)/(1-|p s|))
    (order : ∀ s ∈ I, q ≤ Q s)
    (mono : AntitoneOn C I) (inner : 0 ≤ C (1/25))
    (outer : Q 0 = T-1)
    (hb : 200 ≤ b) (hx : 112 ≤ x) (ht : 119 ≤ T) (hq : q ≤ 120)
    (gap : T-1-q ≤ 104/100)
    (force : (1-f)*T*(1-|p 0|) = p 0*x^2) : 99/100 ≤ f := by
  let z := fun s => (q-C s)/(1-s)
  let v := fun s => (q-C s-(1-s)*deriv C s)/(1-s)^2
  let a := fun s => (2*v s - deriv (deriv C) s)/(1-s)
  have hu (s : ℝ) (hs : s ∈ I) : 0 < 1-s := by linarith [hs.2]
  have d (s : ℝ) (hs : s ∈ I) := ((smooth s hs).differentiableAt (by norm_num)).hasDerivAt
  have hz (s : ℝ) (hs : s ∈ I) : HasDerivAt z (v s) s := by
    apply (((d s hs).const_sub q).fun_div ((hasDerivAt_id' s).const_sub 1) (hu s hs).ne').congr_deriv
    dsimp [v]
    ring
  have hv (s : ℝ) (hs : s ∈ I) : HasDerivAt v (a s) s := by
    have d2 : ContDiffAt ℝ 1 (deriv C) s := (smooth s hs).derivWithin (by norm_num)
    have du := (hasDerivAt_id' s).const_sub 1
    have h := (hu s hs).ne'
    have num := ((d s hs).const_sub q).fun_sub
      (du.fun_mul (d2.differentiableAt (by norm_num)).hasDerivAt)
    apply (num.fun_div (du.pow 2) (pow_ne_zero 2 h)).congr_deriv
    simp only [Pi.pow_apply, Nat.cast_ofNat, Nat.reduceSub, pow_one, a, v]
    field_simp
    ring
  have eq (s : ℝ) (hs : s ∈ I) : (1-s)*v s-z s = -deriv C s := by
    have h := (hu s hs).ne'
    dsimp [v,z]
    field_simp
    ring
  refine Unheld.snapshot hb hx ht hq gap outer order hz hv ?_ ?_ cap ?_ ?_ ?_
  · have e : (24/25)*z (1/25) = q-C (1/25) := by
      change (24/25)*((q-C (1/25))/(1-1/25)) = _
      rw [show (1:ℝ)-1/25 = 24/25 by norm_num]
      exact mul_div_cancel₀ _ (by norm_num)
    linarith
  · intro s hs
    have hl : derivWithin C I s ≤ 0 := mono.derivWithin_nonpos
    rw [(d s hs).hasDerivWithinAt.derivWithin (uniqueDiffOn_Icc (by norm_num) s hs)] at hl
    linarith [eq s hs]
  · intro s hs
    have h := (hu s hs).ne'
    have hcap := (sub_pos.mpr (cap s hs)).ne'
    have hrad := radial s hs
    have hz' : (1-s)*z s = q-C s := mul_div_cancel₀ _ h
    have ha' : (1-s)*a s = 2*v s - deriv (deriv C) s := mul_div_cancel₀ _ h
    rw [ha',eq s hs,hz']
    field_simp at hrad
    linear_combination -hrad
  · simpa [z] using edge
  · simpa [z,edge] using force

/-- The literal six premises as frozen. Extra smoothness is unnecessary. -/
theorem frozen {b x T q f : ℝ} {C Q p : ℝ → ℝ}
    (h1 : ∀ s ∈ I, ContDiffAt ℝ 2 Q s ∧ ContDiffAt ℝ 2 C s ∧ ContDiffAt ℝ 2 p s)
    (h2 : ∀ s ∈ I, p s*x^2 = Q s-C s ∧ |p s| < 1)
    (h3 : ∀ s ∈ I, deriv (deriv C) s + 2*deriv C s/(1-s) =
      -(b^2)*(Q s-C s)/(1-|p s|))
    (h4 : (∀ s ∈ I, q ≤ Q s) ∧ AntitoneOn C I ∧ 0 ≤ C (1/25))
    (h5 : Q 0 = T-1 ∧ 200 ≤ b ∧ 112 ≤ x ∧ 119 ≤ T ∧ q ≤ 120 ∧ T-1-q ≤ 104/100)
    (h6 : (1-f)*T*(1-|p 0|) = p 0*x^2) : 99/100 ≤ f := by
  obtain ⟨ht,hb,hx,hT,hq,hg⟩ := h5
  exact fromRadial (fun s hs => (h1 s hs).2.1) (h2 0 ⟨le_rfl,by norm_num⟩).1
    (fun s hs => (h2 s hs).2) h3 h4.1 h4.2.1 h4.2.2 ht hb hx hT hq hg h6

/-- Physical H2 with x = R/r_M constant, so r/r_M = x*(1-s). -/
theorem spherical {b x T q f : ℝ} {C Q p : ℝ → ℝ}
    (h1 : ∀ s ∈ I, ContDiffAt ℝ 2 C s)
    (h2 : ∀ s ∈ I, p s*x^2*(1-s)^2 = Q s-C s ∧ |p s| < 1)
    (h3 : ∀ s ∈ I, deriv (deriv C) s + 2*deriv C s/(1-s) =
      -(b^2)*(Q s-C s)/(1-|p s|))
    (h4 : (∀ s ∈ I, q ≤ Q s) ∧ AntitoneOn C I ∧ 0 ≤ C (1/25))
    (h5 : Q 0 = T-1 ∧ 200 ≤ b ∧ 112 ≤ x ∧ 119 ≤ T ∧ q ≤ 120 ∧ T-1-q ≤ 104/100)
    (h6 : (1-f)*T*(1-|p 0|) = p 0*x^2) : 99/100 ≤ f := by
  obtain ⟨ht,hb,hx,hT,hq,hg⟩ := h5
  have h : p 0*x^2 = Q 0-C 0 := by simpa using (h2 0 ⟨le_rfl,by norm_num⟩).1
  exact fromRadial h1 h (fun s hs => (h2 s hs).2) h3 h4.1 h4.2.1 h4.2.2 ht hb hx hT hq hg h6

#print axioms spherical
#print axioms fromRadial
#print axioms frozen
end Astra63.Bridge
