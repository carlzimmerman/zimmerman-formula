/-
NWT16: the exact statements behind the amount of cold dark energy. Premises are hypotheses; no physics is certified, only that
the conclusions follow. The date and size of any switch are not proved here.
Build: cd fable_independent_2026/lean_2026 && lake env lean <path to this file>
-/
import Mathlib

namespace NWT16
open Real

/-- T1a: if the rate of change does not read the amount (pure source S), two histories keep their difference for ever -/
theorem source_never_forgets (S C1 C2 : ℝ → ℝ) (h1 : ∀ t, HasDerivAt C1 (S t) t) (h2 : ∀ t, HasDerivAt C2 (S t) t) (s t : ℝ) :
    C1 t - C2 t = C1 s - C2 s := by
  have hd : ∀ x, HasDerivAt (fun y => C1 y - C2 y) 0 x := fun x => by
    have h := (h1 x).sub (h2 x)
    rw [sub_self] at h
    exact h
  exact is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) t s

/-- T1b: with a linear drag of rate g (integral D) toward any target, the difference shrinks exactly by exp(-(D t - D s)) -/
theorem drag_forgets (g T D C1 C2 : ℝ → ℝ) (hD : ∀ t, HasDerivAt D (g t) t)
    (h1 : ∀ t, HasDerivAt C1 (-(g t) * (C1 t - T t)) t) (h2 : ∀ t, HasDerivAt C2 (-(g t) * (C2 t - T t)) t) (s t : ℝ) :
    C1 t - C2 t = (C1 s - C2 s) * exp (-(D t - D s)) := by
  have hd : ∀ x, HasDerivAt (fun y => (C1 y - C2 y) * exp (D y)) 0 x := fun x => by
    have h := ((h1 x).sub (h2 x)).mul (hD x).exp
    have e : (-(g x) * (C1 x - T x) - -(g x) * (C2 x - T x)) * exp (D x) + (C1 x - C2 x) * (exp (D x) * g x) = 0 := by ring
    exact e ▸ h
  have hc := is_const_of_deriv_eq_zero (fun x => (hd x).differentiableAt) (fun x => (hd x).deriv) t s
  have hc : (C1 t - C2 t) * exp (D t) = (C1 s - C2 s) * exp (D s) := hc
  have e : exp (-(D t - D s)) = exp (D s) * exp (-(D t)) := by rw [← exp_add]; ring_nf
  have e2 : exp (D t) * exp (-(D t)) = 1 := by rw [← exp_add]; simp
  calc C1 t - C2 t = (C1 t - C2 t) * (exp (D t) * exp (-(D t))) := by rw [e2, mul_one]
    _ = ((C1 t - C2 t) * exp (D t)) * exp (-(D t)) := by ring
    _ = _ := by rw [hc, e]; ring

/-- T2: the amount left, a^3 n_eq(a), does not depend on the switch-off exactly when n_eq falls as a^-3 -/
theorem epoch_free_iff (n : ℝ → ℝ) :
    (∀ a b, 0 < a → 0 < b → a ^ 3 * n a = b ^ 3 * n b) ↔ ∃ k, ∀ a, 0 < a → n a = k / a ^ 3 := by
  constructor
  · intro h
    refine ⟨n 1, fun a ha => ?_⟩
    have := h a 1 ha one_pos
    rw [eq_div_iff (by positivity)]; linarith
  · rintro ⟨k, hk⟩ a b ha hb
    rw [hk a ha, hk b hb]; field_simp

/-- T3: a share f of radiation at switch-off, falling behind as 1/a, reaches equality at a_eq = a_off / f; so f = 1 means switch-off
at equality, and a switch-off a factor k earlier needs f = 1/k -/
theorem share_at_switch {f aoff aeq : ℝ} (hf : 0 < f) (h : f * (aeq / aoff) = 1) (ho : 0 < aoff) : aeq = aoff / f := by
  field_simp at h ⊢; linarith

/-- T4: a passive drag (down the clock's energy n + n^2/(2M), slope 1 + n/M) stops only at n = -M, which is negative -/
theorem passive_fixed_point {gam M n : ℝ} (hg : 0 < gam) (hM : 0 < M) (h : -gam * (1 + n / M) = 0) : n = -M ∧ n < 0 := by
  have h1 : 1 + n / M = 0 := by
    rcases mul_eq_zero.mp h with h | h
    · linarith
    · exact h
  have h2 : n = -M := by field_simp at h1; linarith
  exact ⟨h2, by linarith⟩

/-- T5: with p = C + e B conserved through a change of e from e0 to e1, the clock's charge changes by -(e1 - e0) B, whatever the path -/
theorem ramp_amount {C e : ℝ → ℝ} {B p : ℝ} (h : ∀ t, C t + e t * B = p) (t0 t1 : ℝ) :
    C t1 = C t0 - (e t1 - e t0) * B := by linarith [h t0, h t1]

/-- with a forgotten start (C t0 = 0) the ratio to the baryon mass is |Delta e| / m: one number in, one number out -/
theorem ramp_ratio {C e : ℝ → ℝ} {B p m : ℝ} (hB : 0 < B) (hm : 0 < m) (h : ∀ t, C t + e t * B = p) (t0 t1 : ℝ) (h0 : C t0 = 0) :
    C t1 / (m * B) = (e t0 - e t1) / m := by
  rw [ramp_amount h t0 t1, h0]; field_simp; ring

/-- the ratio is a one-to-one reading of the input: every ratio R is reached, so the mechanism selects none -/
theorem every_ratio_reached (R m : ℝ) (hm : 0 < m) : ∃ de : ℝ, de / m = R := ⟨R * m, by field_simp⟩

end NWT16
#print axioms NWT16.source_never_forgets
#print axioms NWT16.drag_forgets
#print axioms NWT16.epoch_free_iff
#print axioms NWT16.passive_fixed_point
#print axioms NWT16.ramp_ratio
