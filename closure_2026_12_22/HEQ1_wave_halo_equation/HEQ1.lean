import Mathlib

/-!
HEQ1: one wave field with ordinary gravity and no law (closure_2026_12_22/HEQ1_wave_halo_equation/FROZEN_CRITERIA.md, section 3).

h = hbar/m, k = 4 pi G, L = 8 pi G rho_DE.  psi is the slow part of the field, |psi|^2 the density of cold dark energy,
rho the density of ordinary matter, V the one pull potential, U the Newtonian potential of ordinary matter alone.
L1: streams cross.  L2: the law does not follow from the equation.  L3: with dark energy, a pull goes as rho_DE^(3/4).
Not covered: that such halos form, and what the physics of ordinary matter (which has numbers of its own) does to them.
-/

open Function Finset

noncomputable section
namespace HEQ1

/-- a place -/
abbrev E := Fin 3 → ℝ

section calculus
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- first and second derivative along axis `i`, and the Laplacian -/
def d1 (f : E → F) (i : Fin 3) (x : E) : F := deriv (fun r => f (update x i r)) (x i)
def d2 (f : E → F) (i : Fin 3) (x : E) : F := deriv (deriv (fun r => f (update x i r))) (x i)
def lap (f : E → F) (x : E) : F := ∑ i, d2 f i x

theorem dsmul (c : ℝ) (f : ℝ → F) (r : ℝ) : deriv (fun u => c • f u) r = c • deriv f r := by
  have := deriv_const_smul_field (x := r) c f
  exact this

theorem dline (c s : ℝ) (f : ℝ → F) (r : ℝ) : deriv (fun u => c • f (s * u)) r = (c * s) • deriv f (s * r) := by
  rw [dsmul c (fun u => f (s * u)) r, deriv_comp_mul_left s f r, smul_smul]

omit [NormedAddCommGroup F] [NormedSpace ℝ F] in
theorem slice (f : E → F) (s : ℝ) (x : E) (i : Fin 3) :
    (fun r => f (s • update x i r)) = fun r => (fun u => f (update (s • x) i u)) (s * r) := by
  funext r
  congr 1
  funext j
  by_cases hj : j = i
  · subst hj; simp
  · simp [hj]

theorem d1_copy (f : E → F) (c s : ℝ) (i : Fin 3) (x : E) :
    d1 (fun y => c • f (s • y)) i x = (c * s) • d1 f i (s • x) := by
  unfold d1
  have h : (fun r => c • f (s • update x i r)) = fun r => c • (fun u => f (update (s • x) i u)) (s * r) := by
    funext r; exact congrArg (c • ·) (congrFun (slice f s x i) r)
  rw [h, dline c s (fun u => f (update (s • x) i u))]
  simp

theorem d2_copy (f : E → F) (c s : ℝ) (i : Fin 3) (x : E) :
    d2 (fun y => c • f (s • y)) i x = (c * s ^ 2) • d2 f i (s • x) := by
  unfold d2
  have h : (fun r => c • f (s • update x i r)) = fun r => c • (fun u => f (update (s • x) i u)) (s * r) := by
    funext r; exact congrArg (c • ·) (congrFun (slice f s x i) r)
  have h' : deriv (fun r => c • f (s • update x i r))
      = fun r => (c * s) • deriv (fun u => f (update (s • x) i u)) (s * r) := by
    rw [h]; funext r
    exact dline c s (fun u => f (update (s • x) i u)) r
  rw [h', dline (c * s) s (deriv fun u => f (update (s • x) i u))]
  simp only [Pi.smul_apply, smul_eq_mul]
  congr 1; ring

theorem lap_copy (f : E → F) (c s : ℝ) (x : E) :
    lap (fun y => c • f (s • y)) x = (c * s ^ 2) • lap f (s • x) := by
  unfold lap; rw [smul_sum]; exact sum_congr rfl fun i _ => d2_copy f c s i x

end calculus

/-- THE HALO EQUATION: a wave in its own pull and that of ordinary matter; no law and no a0 anywhere. -/
structure Halo (h k L : ℝ) (ψ : ℝ → E → ℂ) (V ρ : ℝ → E → ℝ) : Prop where
  wave : ∀ t x, Complex.I * h * deriv (fun τ => ψ τ x) t = -((h ^ 2 / 2 : ℝ) : ℂ) * lap (ψ t) x + V t x * ψ t x
  pull : ∀ t x, lap (V t) x = k * (ρ t x + ‖ψ t x‖ ^ 2) - L

/-- the strength of the pull of a potential -/
def g (V : ℝ → E → ℝ) (t : ℝ) (x : E) : ℝ := Real.sqrt (∑ i, d1 (V t) i x ^ 2)

/-- the law at one place: pull^2 = (Newton's pull of ordinary matter) * (a0 + pull) -/
def Law (a0 : ℝ) (V U : ℝ → E → ℝ) (t : ℝ) (x : E) : Prop := g V t x ^ 2 = g U t x * (a0 + g V t x)

/-- the stretched copy: same field, `s` times smaller, `s^2` times faster -/
def cψ (s : ℝ) (ψ : ℝ → E → ℂ) : ℝ → E → ℂ := fun t x => (s ^ 2) • ψ (s ^ 2 * t) (s • x)
def cV (s : ℝ) (V : ℝ → E → ℝ) : ℝ → E → ℝ := fun t x => (s ^ 2) • V (s ^ 2 * t) (s • x)
def cρ (s : ℝ) (ρ : ℝ → E → ℝ) : ℝ → E → ℝ := fun t x => s ^ 4 * ρ (s ^ 2 * t) (s • x)

/-- the copy solves the same equation, with dark energy `s^4` times as dense -/
theorem halo_copy {h k L : ℝ} {ψ V ρ} (H : Halo h k L ψ V ρ) (s : ℝ) :
    Halo h k (s ^ 4 * L) (cψ s ψ) (cV s V) (cρ s ρ) := by
  constructor
  · intro t x
    have e1 : deriv (fun τ => cψ s ψ τ x) t = (s ^ 2 * s ^ 2) • deriv (fun τ => ψ τ (s • x)) (s ^ 2 * t) := by
      unfold cψ
      exact dline (s ^ 2) (s ^ 2) (fun τ => ψ τ (s • x)) t
    have e2 : lap (cψ s ψ t) x = (s ^ 2 * s ^ 2) • lap (ψ (s ^ 2 * t)) (s • x) :=
      lap_copy (ψ (s ^ 2 * t)) (s ^ 2) s x
    have w := H.wave (s ^ 2 * t) (s • x)
    rw [e1, e2]
    simp only [cψ, cV, Complex.real_smul, smul_eq_mul]
    push_cast at w ⊢
    linear_combination ((s : ℂ) ^ 4) * w
  · intro t x
    have e2 : lap (cV s V t) x = (s ^ 2 * s ^ 2) • lap (V (s ^ 2 * t)) (s • x) :=
      lap_copy (V (s ^ 2 * t)) (s ^ 2) s x
    have p := H.pull (s ^ 2 * t) (s • x)
    have n : ‖cψ s ψ t x‖ ^ 2 = s ^ 4 * ‖ψ (s ^ 2 * t) (s • x)‖ ^ 2 := by
      unfold cψ; rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
    rw [e2, n, p]; simp only [cρ, smul_eq_mul]; ring

/-- every pull of the copy is `s^3` times the old one -/
theorem g_copy (V : ℝ → E → ℝ) {s : ℝ} (hs : 0 < s) (t : ℝ) (x : E) :
    g (cV s V) t x = s ^ 3 * g V (s ^ 2 * t) (s • x) := by
  unfold g
  have e : ∀ i, d1 (cV s V t) i x ^ 2 = (s ^ 3) ^ 2 * d1 (V (s ^ 2 * t)) i (s • x) ^ 2 := fun i => by
    have : d1 (cV s V t) i x = (s ^ 2 * s) • d1 (V (s ^ 2 * t)) i (s • x) := d1_copy (V (s ^ 2 * t)) (s ^ 2) s i x
    rw [this, smul_eq_mul]; ring
  rw [sum_congr rfl fun i _ => e i, ← mul_sum, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]

/-- total ordinary mass of the copy: `s` times the old one -/
theorem mass_copy (ρ : ℝ → E → ℝ) {s : ℝ} (hs : 0 < s) (t : ℝ) :
    ∫ x, cρ s ρ t x = s * ∫ x, ρ (s ^ 2 * t) x := by
  unfold cρ
  rw [MeasureTheory.integral_const_mul, MeasureTheory.Measure.integral_comp_smul MeasureTheory.volume (fun y => ρ (s ^ 2 * t) y) s]
  simp only [Module.finrank_fin_fun, smul_eq_mul]
  rw [abs_of_pos (by positivity)]; field_simp

/-- the law carries over to the copy, but with another a0: `s^3` times the old one -/
theorem law_copy {a0 : ℝ} {V U : ℝ → E → ℝ} {s : ℝ} (hs : 0 < s) {t : ℝ} {x : E} (l : Law a0 V U t x) :
    Law (s ^ 3 * a0) (cV s V) (cV s U) (t / s ^ 2) (s⁻¹ • x) := by
  have e1 : s ^ 2 * (t / s ^ 2) = t := by field_simp
  have e2 : s • s⁻¹ • x = x := by rw [smul_smul, mul_inv_cancel₀ hs.ne', one_smul]
  unfold Law at *
  rw [g_copy V hs, g_copy U hs, e1, e2]
  linear_combination (s ^ 3) ^ 2 * l

/-- A class of places in halos picked out without any number that has units (say: the outer parts of settled halos; pure numbers of any size are allowed):
    with a place it holds the same place in every stretched copy.  `L` is the dark energy the halo lives in. -/
def Numberless (C : ℝ → (ℝ → E → ℂ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → (ℝ → E → ℝ) → ℝ → E → Prop) : Prop :=
  ∀ L ψ V ρ U t x s, 0 < s → C L ψ V ρ U t x →
    C (s ^ 4 * L) (cψ s ψ) (cV s V) (cρ s ρ) (cV s U) (t / s ^ 2) (s⁻¹ • x)

/-- all places in all halos of the equation, each with the pull of its ordinary matter, form such a class -/
theorem all_numberless (h k : ℝ) :
    Numberless fun L ψ V ρ U _ _ => Halo h k L ψ V ρ ∧ ∀ t x, lap (U t) x = k * ρ t x := by
  intro L ψ V ρ U _ _ s _ ⟨H, hU⟩
  refine ⟨halo_copy H s, fun t x => ?_⟩
  have e2 : lap (cV s U t) x = (s ^ 2 * s ^ 2) • lap (U (s ^ 2 * t)) (s • x) := lap_copy (U (s ^ 2 * t)) (s ^ 2) s x
  rw [e2, hU]; simp only [cρ, smul_eq_mul]; ring

/-- the a0 a place would ask for -/
def asks (V U : ℝ → E → ℝ) (t : ℝ) (x : E) : ℝ := g V t x ^ 2 / g U t x - g V t x

theorem asks_law {a0 : ℝ} {V U : ℝ → E → ℝ} {t : ℝ} {x : E} (hu : g U t x ≠ 0) :
    asks V U t x = a0 ↔ Law a0 V U t x := by
  unfold asks Law
  constructor
  · intro h; rw [sub_eq_iff_eq_add, div_eq_iff hu] at h; linarith
  · intro h; rw [h]; field_simp; ring

theorem back {s : ℝ} (hs : 0 < s) (t : ℝ) (x : E) : s ^ 2 * (t / s ^ 2) = t ∧ s • s⁻¹ • x = x :=
  ⟨by field_simp, by rw [smul_smul, mul_inv_cancel₀ hs.ne', one_smul]⟩

theorem asks_copy (V U : ℝ → E → ℝ) {s : ℝ} (hs : 0 < s) (t : ℝ) (x : E) :
    asks (cV s V) (cV s U) (t / s ^ 2) (s⁻¹ • x) = s ^ 3 * asks V U t x := by
  unfold asks
  rw [g_copy V hs, g_copy U hs, (back hs t x).1, (back hs t x).2]
  by_cases hu : g U t x = 0
  · simp [hu]
  · field_simp

/-- **L2.** Without dark energy (L = 0): no such class obeys the law with one a0, not even roughly.  At one fixed L above zero this is not so: see `review/fixed_dark_energy.lean`.  If all its places ask for
    an a0 between two positive bounds, however far apart, the class is empty. -/
theorem no_law_in_the_equation {C} (hC : Numberless C) {lo hi : ℝ} (h0 : 0 < lo)
    (law : ∀ ψ V ρ U t x, C 0 ψ V ρ U t x → lo ≤ asks V U t x ∧ asks V U t x ≤ hi) :
    ∀ ψ V ρ U t x, ¬ C 0 ψ V ρ U t x := by
  intro ψ V ρ U t x c
  have a := law _ _ _ _ _ _ c
  have hh : 0 < hi := lt_of_lt_of_le h0 (a.1.trans a.2)
  set s : ℝ := hi / lo + 1 with hs
  have s1 : 1 < s := by have : 0 < hi / lo := by positivity
                        linarith
  have s0 : 0 < s := by linarith
  have c' := hC 0 ψ V ρ U t x s s0 c
  rw [mul_zero] at c'
  have b := (law _ _ _ _ _ _ c').2
  rw [asks_copy V U s0 t x] at b
  have s3 : s ≤ s ^ 3 := by nlinarith [mul_pos s0 (sub_pos.2 s1)]
  have e : hi + lo = s * lo := by rw [hs]; field_simp
  nlinarith [mul_le_mul s3 a.1 h0.le (by positivity : (0 : ℝ) ≤ s ^ 3)]

/-- **L3, first half.** With dark energy: if such a class obeys the law with some a0(L), then a0 goes as L^(3/4). -/
theorem three_quarters {C} (hC : Numberless C) (F : ℝ → ℝ) {L0 : ℝ} (h0 : 0 < L0)
    (law : ∀ L ψ V ρ U t x, C L ψ V ρ U t x → asks V U t x = F L)
    (one : ∃ ψ V ρ U t x, C L0 ψ V ρ U t x) :
    ∀ L, 0 < L → F L = F L0 * (L / L0) ^ (3 / 4 : ℝ) := by
  obtain ⟨ψ, V, ρ, U, t, x, c⟩ := one
  intro L hL
  set s : ℝ := (L / L0) ^ (1 / 4 : ℝ) with hs
  have q : 0 < L / L0 := by positivity
  have hs0 : 0 < s := Real.rpow_pos_of_pos q _
  have s4 : s ^ 4 * L0 = L := by
    rw [hs, ← Real.rpow_natCast, ← Real.rpow_mul q.le]; norm_num; field_simp
  have s3 : s ^ 3 = (L / L0) ^ (3 / 4 : ℝ) := by
    rw [hs, ← Real.rpow_natCast, ← Real.rpow_mul q.le]; norm_num
  have b := law _ _ _ _ _ _ _ (hC L0 ψ V ρ U t x s hs0 c)
  rw [asks_copy V U hs0 t x, law _ _ _ _ _ _ _ c, s4] at b
  rw [← b, s3]; ring

/-- **L3, second half.** a0 = kappa times the square root of dark energy, at every dark energy, forces kappa = 0. -/
theorem kappa_zero {C} (hC : Numberless C) (κ : ℝ) {L0 : ℝ} (h0 : 0 < L0)
    (law : ∀ L ψ V ρ U t x, C L ψ V ρ U t x → asks V U t x = κ * Real.sqrt L)
    (one : ∃ ψ V ρ U t x, C L0 ψ V ρ U t x) : κ = 0 := by
  have h := three_quarters hC (fun L => κ * Real.sqrt L) h0 law one (16 * L0) (by positivity)
  have e : 16 * L0 / L0 = 16 := by field_simp
  have r1 : Real.sqrt (16 * L0) = 4 * Real.sqrt L0 := by
    rw [Real.sqrt_mul (by norm_num), show (16 : ℝ) = 4 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have r2 : (16 : ℝ) ^ (3 / 4 : ℝ) = 8 := by
    rw [show (16 : ℝ) = 2 ^ (4 : ℝ) by norm_num, ← Real.rpow_mul (by norm_num)]; norm_num
  simp only [e, r1, r2] at h
  have p : 0 < Real.sqrt L0 := Real.sqrt_pos.2 h0
  have : κ * Real.sqrt L0 = 0 := by linarith
  rcases mul_eq_zero.1 this with h | h
  · exact h
  · exact absurd h p.ne'

/-! ### L1: streams cross -/

/-- a beam of wave vector `p` -/
def beam (h : ℝ) (A : ℂ) (p : E) : ℝ → E → ℂ := fun t x =>
  A * Complex.exp (Complex.I * ((∑ j, p j * x j : ℝ) - h * (∑ j, p j ^ 2 : ℝ) / 2 * t))

/-- the wave half of the equation in a given pull potential -/
def Wave (h : ℝ) (V : ℝ → E → ℝ) (ψ : ℝ → E → ℂ) : Prop :=
  ∀ t x, Complex.I * h * deriv (fun τ => ψ τ x) t = -((h ^ 2 / 2 : ℝ) : ℂ) * lap (ψ t) x + V t x * ψ t x

/-- smooth enough for sums: in time once, along every axis twice -/
def Smooth (ψ : ℝ → E → ℂ) : Prop := (∀ x, Differentiable ℝ fun τ => ψ τ x) ∧
  ∀ t x i, Differentiable ℝ (fun r => ψ t (update x i r)) ∧ Differentiable ℝ (deriv fun r => ψ t (update x i r))

theorem wave_add {h : ℝ} {V} {ψ φ : ℝ → E → ℂ} (sψ : Smooth ψ) (sφ : Smooth φ) (a : Wave h V ψ) (b : Wave h V φ) :
    Wave h V fun t x => ψ t x + φ t x := by
  intro t x
  have e1 : deriv (fun τ => ψ τ x + φ τ x) t = deriv (fun τ => ψ τ x) t + deriv (fun τ => φ τ x) t :=
    deriv_fun_add (sψ.1 x t) (sφ.1 x t)
  have e2 : lap (fun y => ψ t y + φ t y) x = lap (ψ t) x + lap (φ t) x := by
    unfold lap; rw [← sum_add_distrib]; refine sum_congr rfl fun i _ => ?_
    unfold d2
    have : deriv (fun r => ψ t (update x i r) + φ t (update x i r))
        = fun r => deriv (fun r => ψ t (update x i r)) r + deriv (fun r => φ t (update x i r)) r := by
      funext r; exact deriv_fun_add ((sψ.2 t x i).1 r) ((sφ.2 t x i).1 r)
    rw [this]; exact deriv_fun_add ((sψ.2 t x i).2 _) ((sφ.2 t x i).2 _)
  rw [e1, e2]; linear_combination a t x + b t x

theorem beam_slice (h : ℝ) (A : ℂ) (p : E) (t : ℝ) (x : E) (i : Fin 3) :
    (fun r : ℝ => beam h A p t (update x i r)) =
      fun r : ℝ => beam h A p t (update x i 0) * Complex.exp ((Complex.I * p i) * (r : ℂ)) := by
  funext r
  unfold beam
  rw [mul_assoc, ← Complex.exp_add]
  congr 2
  have : (∑ j, p j * update x i r j) = (∑ j, p j * update x i 0 j) + p i * r := by
    rw [← sub_eq_iff_eq_add', ← sum_sub_distrib, sum_eq_single i]
    · simp
    · intro j _ hj; simp [hj]
    · simp
  rw [this]; push_cast; ring

theorem exp_line (B c : ℂ) : (deriv fun r : ℝ => B * Complex.exp (c * (r : ℂ))) = fun r : ℝ => (B * c) * Complex.exp (c * (r : ℂ)) := by
  funext r
  have h1 : HasDerivAt (fun r : ℝ => c * (r : ℂ)) c r := by
    simpa using (Complex.ofRealCLM.hasDerivAt (x := r)).const_mul c
  have h2 := (h1.cexp).const_mul B
  rw [h2.deriv]; ring

theorem exp_line_diff (B c : ℂ) : Differentiable ℝ fun r : ℝ => B * Complex.exp (c * (r : ℂ)) := fun r => by
  have h1 : HasDerivAt (fun r : ℝ => c * (r : ℂ)) c r := by
    simpa using (Complex.ofRealCLM.hasDerivAt (x := r)).const_mul c
  exact ((h1.cexp).const_mul B).differentiableAt

theorem beam_time (h : ℝ) (A : ℂ) (p x : E) : (fun τ : ℝ => beam h A p τ x) =
    fun τ : ℝ => (A * Complex.exp (Complex.I * (∑ j, p j * x j : ℝ))) *
      Complex.exp ((-(Complex.I * (h * (∑ j, p j ^ 2 : ℝ) / 2))) * (τ : ℂ)) := by
  funext τ; unfold beam; rw [mul_assoc, ← Complex.exp_add]; congr 2; ring

theorem beam_smooth (h : ℝ) (A : ℂ) (p : E) : Smooth (beam h A p) := by
  refine ⟨fun x => by rw [beam_time]; exact exp_line_diff _ _, fun t x i => ?_⟩
  rw [beam_slice]; exact ⟨exp_line_diff _ _, by rw [exp_line]; exact exp_line_diff _ _⟩

theorem beam_wave (h : ℝ) (A : ℂ) (p : E) : Wave h (fun _ _ => 0) (beam h A p) := by
  intro t x
  have e1 : deriv (fun τ => beam h A p τ x) t = -(Complex.I * (h * (∑ j, p j ^ 2 : ℝ) / 2)) * beam h A p t x := by
    rw [congrFun (beam_time h A p x |> fun e => e) t, beam_time, exp_line]; ring
  have e2 : ∀ i, d2 (beam h A p t) i x = -((p i : ℂ) ^ 2) * beam h A p t x := fun i => by
    have hx : beam h A p t x = beam h A p t (update x i 0) * Complex.exp ((Complex.I * p i) * ((x i : ℝ) : ℂ)) := by
      have := congrFun (beam_slice h A p t x i) (x i); simpa using this
    unfold d2; rw [beam_slice, exp_line, exp_line, hx]
    have : (Complex.I * (p i : ℂ)) * (Complex.I * p i) = -((p i : ℂ) ^ 2) := by
      linear_combination ((p i : ℂ) ^ 2) * Complex.I_mul_I
    linear_combination (beam h A p t (update x i 0) * Complex.exp ((Complex.I * p i) * ((x i : ℝ) : ℂ))) * this
  have e3 : lap (beam h A p t) x = -((∑ j, p j ^ 2 : ℝ) : ℂ) * beam h A p t x := by
    unfold lap; rw [sum_congr rfl fun i _ => e2 i, ← sum_mul, sum_neg_distrib]; push_cast; ring
  rw [e1, e3]; push_cast
  linear_combination (-(h : ℂ) ^ 2 * (∑ j, (p j : ℂ) ^ 2) / 2 * beam h A p t x) * Complex.I_mul_I

/-- **L1.** Two beams cross in one place, for ever, as one exact solution -/
theorem two_beams (h : ℝ) (A B : ℂ) (p q : E) :
    Wave h (fun _ _ => 0) fun t x => beam h A p t x + beam h B q t x :=
  wave_add (beam_smooth h A p) (beam_smooth h B q) (beam_wave h A p) (beam_wave h B q)

/-- and no single speed describes them: the mean square speed is above the square of the mean -/
theorem two_speeds {m n v w : ℝ} (hm : 0 < m) (hn : 0 < n) (hvw : v ≠ w) :
    ((m * v + n * w) / (m + n)) ^ 2 < (m * v ^ 2 + n * w ^ 2) / (m + n) := by
  have : (m * v ^ 2 + n * w ^ 2) / (m + n) - ((m * v + n * w) / (m + n)) ^ 2 = m * n * (v - w) ^ 2 / (m + n) ^ 2 := by
    field_simp; ring
  have p : 0 < m * n * (v - w) ^ 2 / (m + n) ^ 2 := by
    have := sub_ne_zero.2 hvw; positivity
  linarith

end HEQ1

#print axioms HEQ1.halo_copy
#print axioms HEQ1.mass_copy
#print axioms HEQ1.law_copy
#print axioms HEQ1.asks_law
#print axioms HEQ1.asks_copy
#print axioms HEQ1.all_numberless
#print axioms HEQ1.no_law_in_the_equation
#print axioms HEQ1.three_quarters
#print axioms HEQ1.kappa_zero
#print axioms HEQ1.wave_add
#print axioms HEQ1.two_beams
#print axioms HEQ1.two_speeds
