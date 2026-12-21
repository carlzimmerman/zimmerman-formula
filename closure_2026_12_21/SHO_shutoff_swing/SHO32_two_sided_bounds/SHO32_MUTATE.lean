import Mathlib

/-!
# SHO32 MUTATED TWIN (must fail): which requirements can bound kappa

Part 1.  The slow, weak-field part of the adopted action (form (A) of QX17, vacuum push included) has a scaling:
lengths, velocities, a0 and the screening length by s, masses by s^3, times and densities fixed.
A requirement that respects it and is asked of every solution holds for all kappa or for none.
Part 2.  With the speed of light the scaling is lost, and the bound needs a mass.

Lean certifies that conclusions follow from premises, not the premises.
-/

open Set

noncomputable section
namespace SHO32

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Divergence: trace of the derivative. -/
def dive (F : E → E) (x : E) : ℝ := LinearMap.trace ℝ E (fderiv ℝ F x : E →ₗ[ℝ] E)

/-- Gradient. -/
def grad (f : E → ℝ) (x : E) : E := (InnerProductSpace.toDual ℝ E).symm (fderiv ℝ f x)

/-- Fields of time and place: matter density, velocity, potential, and the law's own field q = K P (the extra pull). -/
@[ext] structure State (E : Type*) where
  rho : ℝ → E → ℝ
  v : ℝ → E → E
  phi : ℝ → E → ℝ
  q : ℝ → E → E

/-- PREMISE (the equations).  `w` is the law (for mu = x/(1+x): w(u) = 1/(1-u)), `F` the stiffness function of the charge div q,
`k` = 4 pi G, `h` = 3 H^2 the push of the vacuum, `a` = a0, `L` the screening length.  All four hold at every time and place. -/
structure Solves (w F : ℝ → ℝ) (k h a L : ℝ) (S : State E) : Prop where
  poisson : ∀ t x, dive (fun y => grad (S.phi t) y) x = k * S.rho t x - h + dive (S.q t) x
  law : ∀ t x, grad (S.phi t) x + L ^ 2 • grad (fun y => F (dive (S.q t) y)) x = w (‖S.q t x‖ / a) • S.q t x
  mass : ∀ t x, deriv (fun u => S.rho u x) t + dive (fun y => S.rho t y • S.v t y) x = 0
  euler : ∀ t x, deriv (fun u => S.v u x) t + fderiv ℝ (S.v t) x (S.v t x) = -grad (S.phi t) x

/-- The scaling. -/
def scale (s : ℝ) (S : State E) : State E where
  rho t x := S.rho t (s⁻¹ • x)
  v t x := s • S.v t (s⁻¹ • x)
  phi t x := s ^ 2 * S.phi t (s⁻¹ • x)
  q t x := s • S.q t (s⁻¹ • x)

lemma dive_scale {s : ℝ} (hs : s ≠ 0) (F : E → E) (x : E) :
    dive (fun y => s • F (s⁻¹ • y)) x = dive F (s⁻¹ • x) := by
  have h1 : fderiv ℝ (fun y => s • F (s⁻¹ • y)) x = s • fderiv ℝ (fun y => F (s⁻¹ • y)) x := by
    have := congrFun (fderiv_const_smul_field (𝕜 := ℝ) (f := fun y => F (s⁻¹ • y)) s) x
    simpa [Pi.smul_def] using this
  have h2 : fderiv ℝ (fun y => F (s⁻¹ • y)) x = s⁻¹ • fderiv ℝ F (s⁻¹ • x) := fderiv_comp_smul s⁻¹
  unfold dive
  rw [h1, h2, smul_smul, mul_inv_cancel₀ hs, one_smul]

lemma grad_comp (s : ℝ) (f : E → ℝ) (x : E) : grad (fun y => f (s⁻¹ • y)) x = s⁻¹ • grad f (s⁻¹ • x) := by
  have h2 : fderiv ℝ (fun y => f (s⁻¹ • y)) x = s⁻¹ • fderiv ℝ f (s⁻¹ • x) := fderiv_comp_smul s⁻¹
  unfold grad
  rw [h2]; simp

lemma grad_scale {s : ℝ} (hs : s ≠ 0) (f : E → ℝ) (x : E) :
    grad (fun y => s ^ 2 * f (s⁻¹ • y)) x = s • grad f (s⁻¹ • x) := by
  have h1 : fderiv ℝ (fun y => s ^ 2 * f (s⁻¹ • y)) x = s ^ 2 • fderiv ℝ (fun y => f (s⁻¹ • y)) x := by
    have := congrFun (fderiv_const_smul_field (𝕜 := ℝ) (f := fun y => f (s⁻¹ • y)) (s ^ 2)) x
    simpa [Pi.smul_def, smul_eq_mul] using this
  have h2 : fderiv ℝ (fun y => f (s⁻¹ • y)) x = s⁻¹ • fderiv ℝ f (s⁻¹ • x) := fderiv_comp_smul s⁻¹
  unfold grad
  rw [h1, h2, smul_smul, show s ^ 2 * s⁻¹ = s by field_simp]
  simp

/-- One direction of the scaling. -/
theorem solves_scale {w F : ℝ → ℝ} {k h a L s : ℝ} (hs : 0 < s) {S : State E} (H : Solves w F k h a L S) :
    Solves w F k h (s * a) (s * L) (scale s S) := by
  have hs0 := hs.ne'
  have hg : ∀ t, (fun y => grad ((scale s S).phi t) y) = fun y => s • grad (S.phi t) (s⁻¹ • y) :=
    fun t => funext fun y => grad_scale hs0 _ y
  have hd : ∀ t y, dive ((scale s S).q t) y = dive (S.q t) (s⁻¹ • y) := fun t y => dive_scale hs0 _ y
  refine ⟨fun t x => ?_, fun t x => ?_, fun t x => ?_, fun t x => ?_⟩
  · rw [hg, hd, dive_scale hs0 (fun y => grad (S.phi t) y)]
    exact H.poisson t _
  · have e1 : (fun y => F (dive ((scale s S).q t) y)) = fun y => (fun z => F (dive (S.q t) z)) (s⁻¹ • y) :=
      funext fun y => by rw [hd]
    have e2 : grad ((scale s S).phi t) x = s • grad (S.phi t) (s⁻¹ • x) := grad_scale hs0 _ x
    have e3 : ‖(scale s S).q t x‖ / (s * a) = ‖S.q t (s⁻¹ • x)‖ / a := by
      simp only [scale, norm_smul, Real.norm_eq_abs, abs_of_pos hs]
      exact mul_div_mul_left _ _ hs0
    rw [e1, grad_comp s (fun z => F (dive (S.q t) z)) x, e2, e3, smul_smul, show (s * L) ^ 2 * s⁻¹ = s * L ^ 2 by field_simp]
    have := congrArg (fun z => s • z) (H.law t (s⁻¹ • x))
    simp only [smul_add, smul_smul] at this
    rw [this]
    simp only [scale, smul_smul, mul_comm]
  · have e1 : (fun y => (scale s S).rho t y • (scale s S).v t y) =
        fun y => s • (fun z => S.rho t z • S.v t z) (s⁻¹ • y) := by
      funext y; simp only [scale, smul_smul, mul_comm]
    rw [e1, dive_scale hs0 (fun z => S.rho t z • S.v t z) x]
    exact H.mass t _
  · have e1 : deriv (fun u => (scale s S).v u x) t = s • deriv (fun u => S.v u (s⁻¹ • x)) t := by
      have := deriv_const_smul_field (𝕜 := ℝ) (f := fun u => S.v u (s⁻¹ • x)) (x := t) s
      simpa [scale, Pi.smul_def] using this
    have e2 : fderiv ℝ ((scale s S).v t) x = fderiv ℝ (S.v t) (s⁻¹ • x) := by
      have h1 : fderiv ℝ (fun y => s • S.v t (s⁻¹ • y)) x = s • fderiv ℝ (fun y => S.v t (s⁻¹ • y)) x := by
        have := congrFun (fderiv_const_smul_field (𝕜 := ℝ) (f := fun y => S.v t (s⁻¹ • y)) s) x
        simpa [Pi.smul_def] using this
      have h2 : fderiv ℝ (fun y => S.v t (s⁻¹ • y)) x = s⁻¹ • fderiv ℝ (S.v t) (s⁻¹ • x) := fderiv_comp_smul s⁻¹
      change fderiv ℝ (fun y => s • S.v t (s⁻¹ • y)) x = _
      rw [h1, h2, smul_smul, mul_inv_cancel₀ hs0, one_smul]
    have e3 : grad ((scale s S).phi t) x = s • grad (S.phi t) (s⁻¹ • x) := grad_scale hs0 _ x
    have e4 : (scale s S).v t x = s • S.v t (s⁻¹ • x) := rfl
    rw [e1, e2, e3, e4, map_smul, ← smul_add, H.euler, smul_neg]

omit [FiniteDimensional ℝ E] in
lemma scale_inv {s : ℝ} (hs : s ≠ 0) (S : State E) : scale s⁻¹ (scale s S) = S := by
  ext t x <;> simp [scale, smul_smul, hs]

/-- **T1.** The equations at (a0, L) and at (s a0, s L) have the same solutions up to scaling; the vacuum push is untouched. -/
theorem scaling_iff {w F : ℝ → ℝ} {k h a L s : ℝ} (hs : 0 < s) (S : State E) :
    Solves w F k h (s * a) (s * L) (scale s S) ↔ Solves w F k h a L S := by
  refine ⟨fun H => ?_, solves_scale hs⟩
  have := solves_scale (inv_pos.2 hs) H
  rwa [scale_inv hs.ne', inv_mul_cancel_left₀ hs.ne', inv_mul_cancel_left₀ hs.ne'] at this

/-- A requirement that the scaling respects. -/
def Respects (R : State E → Prop) : Prop := ∀ s : ℝ, 0 < s → ∀ S, R S → R (scale s S)

/-- The theory at (kappa, L) meets the requirement: every solution has it.  a0 = kappa U. -/
def Meets (w F : ℝ → ℝ) (k h U : ℝ) (R : State E → Prop) (L kappa : ℝ) : Prop :=
  ∀ S : State E, Solves w F k h (kappa * U) L S → R S

/-- **T2.** No bound on kappa.  If the requirement is met at one (kappa, L) it is met at every kappa', with L moved along. -/
theorem no_bound {w F : ℝ → ℝ} {k h U : ℝ} {R : State E → Prop} (hR : Respects R) {L kappa kappa' : ℝ}
    (hk : 0 < kappa) (hk' : 0 < kappa') (H : Meets w F k h U R L kappa) :
    Meets w F k h U R (kappa' / kappa * L) kappa' := by
  intro S hS
  have hs : 0 < kappa' / kappa := div_pos hk' hk
  have h1 := solves_scale (inv_pos.2 hs) hS
  have e1 : (kappa' / kappa)⁻¹ * (kappa' * U) = kappa * U := by field_simp
  rw [e1, inv_mul_cancel_left₀ hs.ne'] at h1
  have h2 := hR _ hs _ (H _ h1)
  have h3 := scale_inv (inv_ne_zero hs.ne') S
  rw [inv_inv] at h3
  rwa [h3] at h2

/-- **T3.** Without a screening length the allowed set of kappa is empty or the whole half-line. -/
theorem allowed_all_or_none {w F : ℝ → ℝ} {k h U : ℝ} {R : State E → Prop} (hR : Respects R) :
    {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} = ∅ ∨
      {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} = Ioi 0 := by
  rcases Set.eq_empty_or_nonempty {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} with h0 | ⟨k0, hk0, H⟩
  · exact Or.inl h0
  · refine Or.inr (Set.ext fun k' => ⟨fun h => h.1, fun hk' => ⟨hk', ?_⟩⟩)
    simpa using no_bound hR hk0 hk' H

/-- The class is not empty: "the density that sources the extra pull is nowhere negative" (needed by the slow clock mode, B3). -/
theorem phantom_respects : Respects (fun S : State E => ∀ t x, 0 ≤ dive (S.q t) x) := by
  intro s hs S H t x
  have : dive ((scale s S).q t) x = dive (S.q t) (s⁻¹ • x) := dive_scale hs.ne' _ x
  rw [this]; exact H t _

/-- The equations have solutions: matter at rest that balances the push. -/
theorem solution_exists (w F : ℝ → ℝ) {k : ℝ} (hk : k ≠ 0) (h a L : ℝ) :
    Solves w F k h a L (⟨fun _ _ => h / k, fun _ _ => 0, fun _ _ => 0, fun _ _ => 0⟩ : State E) := by
  refine ⟨fun t x => ?_, fun t x => ?_, fun t x => ?_, fun t x => ?_⟩ <;> simp [dive, grad] <;> field_simp <;> simp

/-! ## Part 2: with the speed of light -/

/-- **T4.** The halo condition G M a0 < c^4 (PREMISE: v^4 = G M a0, v < c).  Asked for every mass it fails at every kappa. -/
theorem every_mass_fails {G U c kappa : ℝ} (hG : 0 < G) (hU : 0 < U) (hc : 0 < c) (hk : 0 < kappa) :
    ∃ M, 0 < M ∧ ¬ G * M * (kappa * U) < c ^ 4 := by
  refine ⟨c ^ 4 / (G * (kappa * U)), by positivity, ?_⟩
  rw [not_lt]; apply le_of_eq; field_simp

/-- **T5.** Asked up to a mass M0 it is one upper bound, set by M0, and no lower bound. -/
theorem mass_sets_bound {G U c M0 kappa : ℝ} (hG : 0 < G) (hU : 0 < U) (hM0 : 0 < M0) (hk : 0 < kappa) :
    (∀ M, 0 < M → M ≤ M0 → G * M * (kappa * U) < c ^ 4) ↔ kappa < c ^ 4 / (G * M0 * U) := by
  rw [lt_div_iff₀ (by positivity)]
  constructor
  · intro H; have := H M0 hM0 le_rfl; nlinarith
  · intro H M _ hM
    have : G * M * (kappa * U) ≤ G * M0 * (kappa * U) := by gcongr
    nlinarith

/-- **T6.** For the heaviest hole de Sitter allows, M0 = c^3/(sqrt27 G H), with rho_DE = 3H^2/(8 pi G):
the bound is kappa < sqrt27 sqrt(8 pi/3), about 15. -/
theorem heaviest_hole {G H c : ℝ} (hG : 0 < G) (hH : 0 < H) (hc : 0 < c) :
    c ^ 4 / (G * (c ^ 3 / (√27 * G * H)) * (c * √(G * (3 * H ^ 2 / (8 * Real.pi * G))))) = √27 * √(8 * Real.pi / 3) := by
  have hp := Real.pi_pos
  have e : G * (3 * H ^ 2 / (8 * Real.pi * G)) = H ^ 2 * (8 * Real.pi / 3)⁻¹ := by field_simp
  rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq hH.le, Real.sqrt_inv]
  have : 0 < √(8 * Real.pi / 3) := Real.sqrt_pos.2 (by positivity)
  field_simp


/-! ## Altered copies: each must fail on its own; the originals above compile -/

/-- Altered: a0 scaled by s^2. -/
theorem solves_scale_ALTERED {w F : ℝ → ℝ} {k h a L s : ℝ} (hs : 0 < s) {S : State E} (H : Solves w F k h a L S) :
    Solves w F k h (s ^ 2 * a) (s * L) (scale s S) := by
  have hs0 := hs.ne'
  have hg : ∀ t, (fun y => grad ((scale s S).phi t) y) = fun y => s • grad (S.phi t) (s⁻¹ • y) :=
    fun t => funext fun y => grad_scale hs0 _ y
  have hd : ∀ t y, dive ((scale s S).q t) y = dive (S.q t) (s⁻¹ • y) := fun t y => dive_scale hs0 _ y
  refine ⟨fun t x => ?_, fun t x => ?_, fun t x => ?_, fun t x => ?_⟩
  · rw [hg, hd, dive_scale hs0 (fun y => grad (S.phi t) y)]
    exact H.poisson t _
  · have e1 : (fun y => F (dive ((scale s S).q t) y)) = fun y => (fun z => F (dive (S.q t) z)) (s⁻¹ • y) :=
      funext fun y => by rw [hd]
    have e2 : grad ((scale s S).phi t) x = s • grad (S.phi t) (s⁻¹ • x) := grad_scale hs0 _ x
    have e3 : ‖(scale s S).q t x‖ / (s * a) = ‖S.q t (s⁻¹ • x)‖ / a := by
      simp only [scale, norm_smul, Real.norm_eq_abs, abs_of_pos hs]
      exact mul_div_mul_left _ _ hs0
    rw [e1, grad_comp s (fun z => F (dive (S.q t) z)) x, e2, e3, smul_smul, show (s * L) ^ 2 * s⁻¹ = s * L ^ 2 by field_simp]
    have := congrArg (fun z => s • z) (H.law t (s⁻¹ • x))
    simp only [smul_add, smul_smul] at this
    rw [this]
    simp only [scale, smul_smul, mul_comm]
  · have e1 : (fun y => (scale s S).rho t y • (scale s S).v t y) =
        fun y => s • (fun z => S.rho t z • S.v t z) (s⁻¹ • y) := by
      funext y; simp only [scale, smul_smul, mul_comm]
    rw [e1, dive_scale hs0 (fun z => S.rho t z • S.v t z) x]
    exact H.mass t _
  · have e1 : deriv (fun u => (scale s S).v u x) t = s • deriv (fun u => S.v u (s⁻¹ • x)) t := by
      have := deriv_const_smul_field (𝕜 := ℝ) (f := fun u => S.v u (s⁻¹ • x)) (x := t) s
      simpa [scale, Pi.smul_def] using this
    have e2 : fderiv ℝ ((scale s S).v t) x = fderiv ℝ (S.v t) (s⁻¹ • x) := by
      have h1 : fderiv ℝ (fun y => s • S.v t (s⁻¹ • y)) x = s • fderiv ℝ (fun y => S.v t (s⁻¹ • y)) x := by
        have := congrFun (fderiv_const_smul_field (𝕜 := ℝ) (f := fun y => S.v t (s⁻¹ • y)) s) x
        simpa [Pi.smul_def] using this
      have h2 : fderiv ℝ (fun y => S.v t (s⁻¹ • y)) x = s⁻¹ • fderiv ℝ (S.v t) (s⁻¹ • x) := fderiv_comp_smul s⁻¹
      change fderiv ℝ (fun y => s • S.v t (s⁻¹ • y)) x = _
      rw [h1, h2, smul_smul, mul_inv_cancel₀ hs0, one_smul]
    have e3 : grad ((scale s S).phi t) x = s • grad (S.phi t) (s⁻¹ • x) := grad_scale hs0 _ x
    have e4 : (scale s S).v t x = s • S.v t (s⁻¹ • x) := rfl
    rw [e1, e2, e3, e4, map_smul, ← smul_add, H.euler, smul_neg]

/-- Altered: a0 scaled by s^2. -/
theorem scaling_iff_ALTERED {w F : ℝ → ℝ} {k h a L s : ℝ} (hs : 0 < s) (S : State E) :
    Solves w F k h (s ^ 2 * a) (s * L) (scale s S) ↔ Solves w F k h a L S := by
  refine ⟨fun H => ?_, solves_scale hs⟩
  have := solves_scale (inv_pos.2 hs) H
  rwa [scale_inv hs.ne', inv_mul_cancel_left₀ hs.ne', inv_mul_cancel_left₀ hs.ne'] at this

/-- Altered: screening length kept fixed. -/
theorem no_bound_ALTERED {w F : ℝ → ℝ} {k h U : ℝ} {R : State E → Prop} (hR : Respects R) {L kappa kappa' : ℝ}
    (hk : 0 < kappa) (hk' : 0 < kappa') (H : Meets w F k h U R L kappa) :
    Meets w F k h U R L kappa' := by
  intro S hS
  have hs : 0 < kappa' / kappa := div_pos hk' hk
  have h1 := solves_scale (inv_pos.2 hs) hS
  have e1 : (kappa' / kappa)⁻¹ * (kappa' * U) = kappa * U := by field_simp
  rw [e1, inv_mul_cancel_left₀ hs.ne'] at h1
  have h2 := hR _ hs _ (H _ h1)
  have h3 := scale_inv (inv_ne_zero hs.ne') S
  rw [inv_inv] at h3
  rwa [h3] at h2

/-- Altered: a finite band claimed. -/
theorem allowed_all_or_none_ALTERED {w F : ℝ → ℝ} {k h U : ℝ} {R : State E → Prop} (hR : Respects R) :
    {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} = ∅ ∨
      {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} = Ioo 0 1 := by
  rcases Set.eq_empty_or_nonempty {kappa | 0 < kappa ∧ Meets w F k h U R 0 kappa} with h0 | ⟨k0, hk0, H⟩
  · exact Or.inl h0
  · refine Or.inr (Set.ext fun k' => ⟨fun h => h.1, fun hk' => ⟨hk', ?_⟩⟩)
    simpa using no_bound hR hk0 hk' H

/-- Altered: a speed limit does not respect the scaling. -/
theorem phantom_respects_ALTERED : Respects (fun S : State E => ∀ t x, ‖S.v t x‖ < 1) := by
  intro s hs S H t x
  have : dive ((scale s S).q t) x = dive (S.q t) (s⁻¹ • x) := dive_scale hs.ne' _ x
  rw [this]; exact H t _

/-- Altered: wrong density. -/
theorem solution_exists_ALTERED (w F : ℝ → ℝ) {k : ℝ} (hk : k ≠ 0) (h a L : ℝ) :
    Solves w F k h a L (⟨fun _ _ => 2 * h / k, fun _ _ => 0, fun _ _ => 0, fun _ _ => 0⟩ : State E) := by
  refine ⟨fun t x => ?_, fun t x => ?_, fun t x => ?_, fun t x => ?_⟩ <;> simp [dive, grad] <;> field_simp <;> simp

/-- Altered: wrong inequality. -/
theorem every_mass_fails_ALTERED {G U c kappa : ℝ} (hG : 0 < G) (hU : 0 < U) (hc : 0 < c) (hk : 0 < kappa) :
    ∃ M, 0 < M ∧ ¬ 0 < G * M * (kappa * U) := by
  refine ⟨c ^ 4 / (G * (kappa * U)), by positivity, ?_⟩
  rw [not_lt]; apply le_of_eq; field_simp

/-- Altered: inequality turned round. -/
theorem mass_sets_bound_ALTERED {G U c M0 kappa : ℝ} (hG : 0 < G) (hU : 0 < U) (hM0 : 0 < M0) (hk : 0 < kappa) :
    (∀ M, 0 < M → M ≤ M0 → G * M * (kappa * U) < c ^ 4) ↔ kappa > c ^ 4 / (G * M0 * U) := by
  rw [lt_div_iff₀ (by positivity)]
  constructor
  · intro H; have := H M0 hM0 le_rfl; nlinarith
  · intro H M _ hM
    have : G * M * (kappa * U) ≤ G * M0 * (kappa * U) := by gcongr
    nlinarith

/-- Altered: wrong factor. -/
theorem heaviest_hole_ALTERED {G H c : ℝ} (hG : 0 < G) (hH : 0 < H) (hc : 0 < c) :
    c ^ 4 / (G * (c ^ 3 / (√27 * G * H)) * (c * √(G * (3 * H ^ 2 / (8 * Real.pi * G))))) = √26 * √(8 * Real.pi / 3) := by
  have hp := Real.pi_pos
  have e : G * (3 * H ^ 2 / (8 * Real.pi * G)) = H ^ 2 * (8 * Real.pi / 3)⁻¹ := by field_simp
  rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq hH.le, Real.sqrt_inv]
  have : 0 < √(8 * Real.pi / 3) := Real.sqrt_pos.2 (by positivity)
  field_simp


end SHO32
