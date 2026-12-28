import LCC22_Back
/-! THE PIECES of the first change: each is a flow by parts, along the radius or in time, and gives nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC21
open LCC19.Whole (Big TT Chg slo slo_of)

variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
noncomputable def g00 (w : Law) (b : Body) (u F : ℝ → ℝ) (r : ℝ) : ℝ := b.B r * u r / (2 * gg w * b.N r) + F r * b.y r / (2 * b.N r)
noncomputable def gU (w : Law) (b : Body) (x u : ℝ → ℝ) (r : ℝ) : ℝ := b.N r * (x r - u r) / (4 * gg w * b.B r)
noncomputable def gy (b : Body) (F : ℝ → ℝ) (r : ℝ) : ℝ := -(b.N r * F r)
noncomputable def gk (b : Body) (r : ℝ) : ℝ := b.N r * b.B r ^ 3 * b.Q r
noncomputable def gn (b : Body) (r : ℝ) : ℝ := b.N r * b.B r ^ 3 * b.Z r
noncomputable def gm (b : Body) (r : ℝ) : ℝ := b.N r * b.B r ^ 3 * b.Xi r
noncomputable def ht (w : Law) (b : Body) (x u : ℝ → ℝ) (r : ℝ) : ℝ := b.B r * (-3 * u r - x r) / (4 * gg w * b.N r)
/-- the part of the change under H00 that is not the matter's -/
noncomputable def e0 (w : Law) (b : Body) (x u z F : ℝ → ℝ) (r : ℝ) : ℝ := b.B r / b.N r * (-2 * x r * u r - u r ^ 2) / (4 * gg w) - F r * z r / (2 * b.N r) + b.B r * w.c.eps * z r ^ 2 / (4 * gg w * b.N r) - b.y r * F r * x r / b.N r
noncomputable def c1 (w : Law) (b : Body) (u z F : ℝ → ℝ) (r : ℝ) : ℝ := -(b.N r / b.B r) * u r ^ 2 / (4 * gg w) + b.N r / (2 * b.B r ^ 2) * F r * z r - b.N r * w.c.eps * z r ^ 2 / (4 * gg w * b.B r)
noncomputable def c2 (w : Law) (b : Body) (x u z F : ℝ → ℝ) (r : ℝ) : ℝ := b.N r / b.B r * x r * u r / (2 * gg w) - b.N r * z r * F r / (2 * b.B r ^ 2)
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
section
variable {r : ℝ} (h : 0 < r) (hT : r ∉ T)
include h
lemma cU : c1 w b u z F r + c2 w b x u z F r = 2 * gU w b x u r / r := by
  have n := (E.pos r).1.ne'; have B0 := (E.pos r).2.ne'; have g0 := (gg_pos w).ne'; have r0 := h.ne'
  refine sub_eq_zero.1 ((?_ : _ = -(b.N r / (4 * b.B r * gg w * r)) * (-2 * u r + r * u r ^ 2 + 2 * x r - 2 * r * u r * x r + w.c.eps * r * z r ^ 2)).trans (by rw [E.one r h, mul_zero]))
  unfold c1 c2 gU; field_simp; ring
include hT
lemma d00 : HasDerivAt (g00 w b u F) (e0 w b x u z F r + (b.M r + b.m r * b.y r) / (2 * b.N r) - 2 * g00 w b u F r / r) r := by
  have n := (E.pos r).1.ne'; have g0 := (gg_pos w).ne'; have r0 := h.ne'
  obtain ⟨-, ku, kF⟩ := E.kink r h hT
  have a := (((E.dB r h).fun_mul ku).fun_div ((E.dN r h).const_mul (2 * gg w)) (by positivity)).fun_add ((kF.fun_mul (E.dy r h)).fun_div ((E.dN r h).const_mul 2) (by positivity))
  refine HasDerivAt.congr_deriv (f := g00 w b u F) a ?_
  refine sub_eq_zero.1 ((?_ : _ = -(b.B r / (4 * b.N r * gg w * r)) * (-2 * u r + r * u r ^ 2 + 2 * x r - 2 * r * u r * x r + w.c.eps * r * z r ^ 2)).trans (by rw [E.one r h, mul_zero]))
  rw [(E.mM r h hT).1, (E.mM r h hT).2]
  unfold e0 g00; field_simp; ring
lemma dU : HasDerivAt (gU w b x u) (c1 w b u z F r - gU w b x u r / r) r := by
  have n := (E.pos r).1.ne'; have B0 := (E.pos r).2.ne'; have g0 := (gg_pos w).ne'; have r0 := h.ne'
  obtain ⟨kx, ku, -⟩ := E.kink r h hT
  have a := ((E.dN r h).fun_mul (kx.fun_sub ku)).fun_div ((E.dB r h).const_mul (4 * gg w)) (by positivity)
  refine HasDerivAt.congr_deriv (f := gU w b x u) a ?_
  refine sub_eq_zero.1 ((?_ : _ = b.N r / (4 * b.B r * gg w * r) * (x r - u r + r * (dx r - du r) + r * x r ^ 2 - 2 * (w.c.a0 * w.thr b.mu) * r * b.B r * z r - w.c.eps * r * z r ^ 2)
    - b.N r / (2 * b.B r ^ 2 * gg w) * (z r * (gg w * F r - b.B r * (w.c.a0 * w.thr b.mu * b.B r + w.c.eps * z r)))).trans (by rw [E.two r h hT, E.flux r h, mul_zero, mul_zero, sub_zero]))
  unfold c1 gU; field_simp; ring
lemma dY : HasDerivAt (gy b F) (-(b.N r * F r * x r) - b.m r * b.N r - 2 * gy b F r / r) r := by
  have r0 := h.ne'
  refine HasDerivAt.congr_deriv (f := gy b F) ((E.dN r h).fun_mul (E.kink r h hT).2.2).fun_neg ?_
  rw [(E.mM r h hT).2]; unfold gy; field_simp; ring
end

/-! ### they stay small enough at the centre -/
omit E in
lemma flat {f : ℝ → ℝ} (hf : Continuous f) (A : ℝ) : ∃ C : ℝ, 0 ≤ C ∧ ∀ r, 0 < r → r ≤ A → |f r| ≤ C := by
  obtain ⟨C, hC⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A)).exists_bound_of_continuousOn hf.continuousOn
  exact ⟨|C|, abs_nonneg _, fun r h hr => (hC r ⟨h.le, hr⟩).trans (le_abs_self _)⟩
lemma slow {G G' p q s : ℝ → ℝ} (cp : Continuous p) (cq : Continuous q) (cs : Continuous s) (hG : ∀ r, 0 < r → r ∉ T → HasDerivAt G (G' r) r)
    (e : ∀ r, 0 < r → r * G' r = p r + r * b.M r * q r + r * b.m r * s r) (A : ℝ) : ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv G r| ≤ C := by
  obtain ⟨C1, C10, h1⟩ := flat cp A; obtain ⟨C2, C20, h2⟩ := flat cq A; obtain ⟨C3, C30, h3⟩ := flat cs A
  obtain ⟨D, hD⟩ := E.tame A
  refine ⟨C1 + |D| * C2 + |D| * C3, fun r h hr hT => ?_⟩
  rw [(hG r h hT).deriv, ← abs_of_pos h, ← abs_mul, abs_of_pos h, e r h]
  have a := (hD r h hr).1.trans (le_abs_self D); have a' := (hD r h hr).2.trans (le_abs_self D)
  have m1 : |r * b.M r| ≤ |D| := by rw [abs_mul, abs_of_pos h]; exact a
  have m2 : |r * b.m r| ≤ |D| := by rw [abs_mul, abs_of_pos h]; exact a'
  refine (abs_add_le _ _).trans (add_le_add ((abs_add_le _ _).trans (add_le_add (h1 r h hr) ?_)) ?_)
  · rw [abs_mul]; exact mul_le_mul m1 (h2 r h hr) (abs_nonneg _) (abs_nonneg _)
  · rw [abs_mul]; exact mul_le_mul m2 (h3 r h hr) (abs_nonneg _) (abs_nonneg _)
lemma cts : Continuous (g00 w b u F) ∧ Continuous (gU w b x u) ∧ Continuous (gy b F) ∧ Continuous (gk b) ∧ Continuous (gn b) ∧ Continuous (gm b) ∧ Continuous (ht w b x u) ∧ Continuous (e0 w b x u z F) ∧ Continuous (c1 w b u z F) := by
  have n := E.cN; have B := E.cB; have y := E.cy; have hx := E.cx; have hu := E.cu; have hz := E.cz; have hF := E.cF; have Q := E.cQ; have Z := E.cZ; have X := E.cX
  have g0 := (gg_pos w).ne'
  have n0 : ∀ r, b.N r ≠ 0 := fun r => (E.pos r).1.ne'
  have B0 : ∀ r, b.B r ≠ 0 := fun r => (E.pos r).2.ne'
  have a1 : ∀ r, 2 * gg w * b.N r ≠ 0 := fun r => mul_ne_zero (mul_ne_zero two_ne_zero g0) (n0 r)
  have a2 : ∀ r, 2 * b.N r ≠ 0 := fun r => mul_ne_zero two_ne_zero (n0 r)
  have a3 : ∀ r, 4 * gg w * b.B r ≠ 0 := fun r => mul_ne_zero (mul_ne_zero four_ne_zero g0) (B0 r)
  have a4 : ∀ r, 4 * gg w * b.N r ≠ 0 := fun r => mul_ne_zero (mul_ne_zero four_ne_zero g0) (n0 r)
  have a5 : ∀ r, 2 * b.B r ^ 2 ≠ 0 := fun r => mul_ne_zero two_ne_zero (pow_ne_zero 2 (B0 r))
  unfold g00 gU gy gk gn gm ht e0 c1
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> fun_prop (disch := assumption)
lemma small :
    (∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (g00 w b u F) r| ≤ C) ∧ (∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (gU w b x u) r| ≤ C) ∧
    (∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (gy b F) r| ≤ C) ∧ (∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (gk b) r| ≤ C) ∧
    (∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (gn b) r| ≤ C) ∧ ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → r ∉ T → r * |deriv (gm b) r| ≤ C := by
  obtain ⟨k0, kU, ky, kk', kn, km, -, ke, k1⟩ := cts E
  have n := E.cN; have B := E.cB; have y := E.cy; have hx := E.cx; have hz := E.cz; have hF := E.cF
  have a2 : ∀ r, 2 * b.N r ≠ 0 := fun r => mul_ne_zero two_ne_zero (E.pos r).1.ne'
  have B0 : ∀ r, b.B r ≠ 0 := fun r => (E.pos r).2.ne'
  have c0 : Continuous fun _ : ℝ => (0 : ℝ) := continuous_const
  have k0' := (kk_pos w.c).ne'
  refine ⟨slow E (p := fun r => r * e0 w b x u z F r - 2 * g00 w b u F r) (q := fun r => 1 / (2 * b.N r)) (s := fun r => b.y r / (2 * b.N r)) (by fun_prop) (by fun_prop (disch := assumption)) (by fun_prop (disch := assumption)) (fun r h hT => d00 E h hT) fun r h => ?_,
    slow E (p := fun r => r * c1 w b u z F r - gU w b x u r) (by fun_prop) c0 c0 (fun r h hT => dU E h hT) fun r h => ?_,
    slow E (p := fun r => -(r * (b.N r * F r * x r)) - 2 * gy b F r) (q := fun _ => 0) (s := fun r => -b.N r) (by fun_prop) c0 (by fun_prop) (fun r h hT => dY E h hT) fun r h => ?_,
    slow E (p := fun r => r * (b.N r * b.B r ^ 3 * b.mu + gk b r * x r) - 2 * gk b r) (q := fun _ => 0) (s := fun r => -b.N r) (by fun_prop) c0 (by fun_prop) (fun r h hT => E.dQ r h hT) fun r h => ?_,
    slow E (p := fun r => r * (b.N r * b.B r ^ 3 * b.y r) - 2 * gn b r) (by fun_prop) c0 c0 (fun r h hT => E.dZ r h hT) fun r h => ?_,
    slow E (p := fun r => r * (b.N r * b.B r ^ 3 * (z r / b.B r * tau / kk w.c)) - 2 * gm b r) (by fun_prop (disch := assumption)) c0 c0 (fun r h hT => E.dXi r h hT) fun r h => ?_⟩ <;>
  · have := h.ne'; have := a2 r
    try unfold gk
    try unfold gn
    try unfold gm
    field_simp
    try ring
end
end LCC22
