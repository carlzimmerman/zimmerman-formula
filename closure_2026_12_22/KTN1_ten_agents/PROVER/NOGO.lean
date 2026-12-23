import Mathlib
/-! # KTN1 PROVER, NOGO: the rest energy is Lambda
The part between the two marks is VAC1 `FRE.lean`, copied without change (its header, definitions, theorems). New statements follow, namespace KTN1.
* `offset_is_lambda` (NOGO N1): the full equations with a rest energy s a^2/K are the equations without it, with Lambda + 2 s a^2 in the place of Lambda. For any fields, law at work or not.
* `every_kappa_with_offset`: so with Lambda free, every a0 and every s have the same world.
* `one_lambda` (N2), `no_other_constant` (N3).
* `stack_extra_grows` (WILD): if Newton's pull is an average of max(g - k, 0) over thresholds k ≥ 0, the extra pull never falls as g grows.
Lean certifies that this follows from the equations as written, not that they are the right ones. kappa = 1/2 stays FITTED. -/
-- BEGIN COPY of VAC1 FRE.lean
/-! # FRE: with a clock in free fall the full equations are Einstein's, for every kappa
The covariant equations (E1) to (E4) of QX17, with the stiffness terms of QX17D, are written as partial differential equations on a coordinate patch
(all of R^4) for an ARBITRARY metric. No symmetry, no weak field, no slow motion. `K = 4 pi G`, c = 1, `a` = a0/c^2, `mu` the clock's constant, `gam` the stiffness constant, `Fs` its energy.
* `free_fall`: where the clock runs at rate 1 everywhere and P = 0, lambda = 0, the four equations hold exactly when Einstein's equations with Lambda hold.
* `every_kappa_full`: so one and the same metric, matter and clock solve the theory for every a0, every mu, every stiffness.
* `synchronous`: in coordinates with g^00 = -1, g^0i = 0 (they exist around every point, a textbook fact NOT proved here) the time coordinate is such a clock.
* `no_consequence_full`: whatever the full equations say about a0 alone holds for every a0 > 0.
* `altered_offset`, `altered_rate`: with an energy left in the law at zero pull, or a clock that runs at another even rate, this fails.
Lean certifies that this follows from the equations as written, not that they are the right ones. The law is silent on such a clock: nothing here is about galaxies whose law is at work. -/
open Real Matrix
noncomputable section
namespace FRE

abbrev X := Fin 4 → ℝ
abbrev T2 := X → Matrix (Fin 4) (Fin 4) ℝ

/-- partial derivative -/
def pd (f : X → ℝ) (m : Fin 4) (x : X) : ℝ := fderiv ℝ f x (Pi.single m 1)

/-! ## Geometry -/
/-- square root of minus the determinant -/
def sg (g : T2) (x : X) : ℝ := √(-(g x).det)
/-- Christoffel symbols, first index up -/
def Gam (g : T2) (r m n : Fin 4) (x : X) : ℝ :=
  ∑ s, (g x)⁻¹ r s * (pd (fun y => g y s n) m x + pd (fun y => g y s m) n x - pd (fun y => g y m n) s x) / 2
def Ric (g : T2) (m n : Fin 4) (x : X) : ℝ :=
  ∑ r, (pd (Gam g r m n) r x - pd (Gam g r m r) n x) + ∑ r, ∑ s, (Gam g r r s x * Gam g s m n x - Gam g r n s x * Gam g s m r x)
def Rsc (g : T2) (x : X) : ℝ := ∑ m, ∑ n, (g x)⁻¹ m n * Ric g m n x
/-- Einstein's tensor -/
def Ein (g : T2) (m n : Fin 4) (x : X) : ℝ := Ric g m n x - Rsc g x * g x m n / 2

/-! ## The clock (tau) and what is built from it -/
section clock
variable (g : T2) (τ : X → ℝ)
/-- clock rate Q -/
def Q (x : X) : ℝ := √(-∑ m, ∑ n, (g x)⁻¹ m n * pd τ m x * pd τ n x)
def nd (m : Fin 4) (x : X) : ℝ := -pd τ m x / Q g τ x
def nu (m : Fin 4) (x : X) : ℝ := ∑ k, (g x)⁻¹ m k * nd g τ k x
def hh (m n : Fin 4) (x : X) : ℝ := g x m n + nd g τ m x * nd g τ n x
def l (x : X) : ℝ := log (Q g τ x)
/-- leaf gradient -/
def lg (f : X → ℝ) (m : Fin 4) (x : X) : ℝ := pd f m x + nd g τ m x * ∑ k, nu g τ k x * pd f k x
/-- the clock's acceleration -/
def Acc (m : Fin 4) (x : X) : ℝ := -lg g τ (l g τ) m x
end clock

/-! ## The law and the constants -/
structure Consts where
  (K Lam mu gam : ℝ)
  Fs : ℝ → ℝ
  K_pos : 0 < K
  Fs_zero : Fs 0 = 0
  Fs_flat : deriv Fs 0 = 0

/-- W(p) of the action, p = K |P| -/
def W (K a p : ℝ) : ℝ := a ^ 2 / K * (-(p / a) - log (1 - p / a))
/-- K W'(K |P|) = a p/(a - p) -/
def KW' (a p : ℝ) : ℝ := a * p / (a - p)

/-- the fields: metric, clock, P (index up), multiplier -/
structure Fields where
  g : T2
  τ : X → ℝ
  P : Fin 4 → X → ℝ
  lam : X → ℝ

section eqs
variable (C : Consts) (a : ℝ) (s : ℝ) (F : Fields)
def Pd (m : Fin 4) (x : X) : ℝ := ∑ k, F.g x m k * F.P k x
def Pn (x : X) : ℝ := √(∑ m, Pd F m x * F.P m x)
/-- divergence of P along the leaves -/
def Pi' (x : X) : ℝ := (Q F.g F.τ x * sg F.g x)⁻¹ * ∑ m, pd (fun y => Q F.g F.τ y * sg F.g y * F.P m y) m x
def S (x : X) : ℝ := deriv C.Fs (Pi' F x)
def cD (m : Fin 4) (x : X) : ℝ := pd (S C F) m x - S C F x * pd (l F.g F.τ) m x
def JP (x : X) : ℝ := (sg F.g x)⁻¹ * ∑ m, pd (fun y => sg F.g y * ((1 + C.gam * S C F y) * F.P m y)) m x
def rhoQ (x : X) : ℝ := JP C F x / Q F.g F.τ x + C.mu ^ 2 * (Q F.g F.τ x - 1) / C.K
def divP (x : X) : ℝ := (sg F.g x)⁻¹ * ∑ m, pd (fun y => sg F.g y * F.P m y) m x

def E1 (x : X) : Prop := ∑ m, nd F.g F.τ m x * F.P m x = 0
def E2 (m : Fin 4) (x : X) : Prop :=
  -pd (l F.g F.τ) m x - KW' a (C.K * Pn F x) * (Pd F m x / Pn F x) + C.gam * cD C F m x + F.lam x * nd F.g F.τ m x = 0
def E3 (x : X) : Prop :=
  (sg F.g x)⁻¹ * ∑ m, pd (fun y => sg F.g y * (nu F.g F.τ m y * rhoQ C F y - F.lam y * F.P m y / Q F.g F.τ y)) m x = 0

def TQ (m n : Fin 4) (x : X) : ℝ :=
  F.g x m n * (C.mu ^ 2 * (Q F.g F.τ x - 1) ^ 2 / (2 * C.K)) + C.mu ^ 2 / C.K * Q F.g F.τ x * (Q F.g F.τ x - 1) * nd F.g F.τ m x * nd F.g F.τ n x
/-- `s` is 0 in the theory; the altered copy leaves an energy s a^2/K in the law at zero pull -/
def TW (m n : Fin 4) (x : X) : ℝ :=
  -F.g x m n * (W C.K a (C.K * Pn F x) + s * a ^ 2 / C.K) + KW' a (C.K * Pn F x) * Pd F m x * Pd F n x / Pn F x
def TP (m n : Fin 4) (x : X) : ℝ :=
  F.g x m n * (∑ k, F.P k x * Acc F.g F.τ k x) + (Pd F m x * pd (l F.g F.τ) n x + Pd F n x * pd (l F.g F.τ) m x) + divP F x * nd F.g F.τ m x * nd F.g F.τ n x
  - F.lam x * (nd F.g F.τ m x * Pd F n x + nd F.g F.τ n x * Pd F m x)
  + C.gam * (-F.g x m n * C.Fs (Pi' F x) + Pi' F x * S C F x * hh F.g F.τ m n x + hh F.g F.τ m n x * (∑ k, F.P k x * cD C F k x) - (Pd F m x * cD C F n x + Pd F n x * cD C F m x))
def E4 (Tm : T2) (m n : Fin 4) (x : X) : Prop :=
  Ein F.g m n x + C.Lam * F.g x m n = 2 * C.K * (Tm x m n + TQ C F m n x + TW C a s F m n x + TP C F m n x)

/-- **the theory**, for given matter stress `Tm` -/
structure Theory (Tm : T2) : Prop where
  e1 : ∀ x, E1 F x
  e2 : ∀ m x, E2 C a F m x
  e3 : ∀ x, E3 C F x
  e4 : ∀ m n x, E4 C a s F Tm m n x
end eqs

/-- Einstein's equations with Lambda -/
def Einstein (K Lam : ℝ) (g Tm : T2) : Prop := ∀ m n x, Ein g m n x + Lam * g x m n = 2 * K * Tm x m n

/-- a clock in free fall: rate 1 everywhere, nothing else switched on -/
def freeFall (g : T2) (τ : X → ℝ) : Fields := ⟨g, τ, fun _ _ => 0, fun _ => 0⟩

/-! ## The theorem -/
lemma pd_const (k : ℝ) (m : Fin 4) (x : X) : pd (fun _ => k) m x = 0 := by simp [pd]

/-- **With a clock in free fall the full equations are exactly Einstein's**, whatever a0, mu and the stiffness are. -/
theorem free_fall (C : Consts) (a : ℝ) {g Tm : T2} {τ : X → ℝ} (h : ∀ x, Q g τ x = 1) :
    Theory C a 0 (freeFall g τ) Tm ↔ Einstein C.K C.Lam g Tm := by
  have hl : l g τ = fun _ => 0 := by funext x; simp [l, h]
  have hPi : Pi' (freeFall g τ) = fun _ => 0 := by funext x; simp [Pi', freeFall, pd_const]
  have hS : S C (freeFall g τ) = fun _ => 0 := by funext x; simp [S, hPi, C.Fs_flat]
  have hc : ∀ m x, cD C (freeFall g τ) m x = 0 := fun m x => by simp [cD, hS, pd_const]
  have hP : ∀ m x, Pd (freeFall g τ) m x = 0 := fun m x => by simp [Pd, freeFall]
  have hN : ∀ x, Pn (freeFall g τ) x = 0 := fun x => by simp [Pn, freeFall]
  have hJ : JP C (freeFall g τ) = fun _ => 0 := by funext x; simp [JP, freeFall, pd_const]
  have hr : rhoQ C (freeFall g τ) = fun _ => 0 := by
    funext x; simp only [rhoQ, hJ, zero_div, zero_add]
    rw [show Q (freeFall g τ).g (freeFall g τ).τ x = 1 from h x]; simp
  have hd : ∀ x, divP (freeFall g τ) x = 0 := fun x => by simp [divP, freeFall, pd_const]
  have q : ∀ x, Q (freeFall g τ).g (freeFall g τ).τ x = 1 := h
  have h4 : ∀ m n x, E4 C a 0 (freeFall g τ) Tm m n x ↔ Ein g m n x + C.Lam * g x m n = 2 * C.K * Tm x m n := fun m n x => by
    have e1 : TQ C (freeFall g τ) m n x = 0 := by simp [TQ, q]
    have e2 : TW C a 0 (freeFall g τ) m n x = 0 := by simp [TW, hN, hP, W, KW']
    have e3 : TP C (freeFall g τ) m n x = 0 := by
      simp only [TP, hP, hd, hPi, hc, C.Fs_zero]; simp [freeFall]
    simp only [E4, e1, e2, e3, add_zero]; rfl
  constructor
  · exact fun t m n x => (h4 m n x).1 (t.e4 m n x)
  · intro e
    refine ⟨fun x => by simp [E1, freeFall], fun m x => ?_, fun x => ?_, fun m n x => (h4 m n x).2 (e m n x)⟩
    · have : pd (l (freeFall g τ).g (freeFall g τ).τ) m x = 0 := by
        rw [show l (freeFall g τ).g (freeFall g τ).τ = fun _ => 0 from hl]; exact pd_const 0 m x
      simp only [E2, this, hP, hc]; simp [freeFall]
    · simp only [E3, hr]; simp [freeFall, pd_const]

/-- the constants of the theory with another clock constant and stiffness -/
def Consts.with (C : Consts) (mu gam : ℝ) : Consts := { C with mu := mu, gam := gam }

/-- **One metric, one matter, one clock: every a0, every clock constant, every stiffness length.** -/
theorem every_kappa_full (C : Consts) {g Tm : T2} {τ : X → ℝ} (h : ∀ x, Q g τ x = 1) (e : Einstein C.K C.Lam g Tm) :
    ∀ a mu gam : ℝ, Theory (C.with mu gam) a 0 (freeFall g τ) Tm := fun a mu gam => (free_fall (C.with mu gam) a h).2 e

/-- a0 = kappa c sqrt(G rho) with rho the density of the vacuum, written with Lambda: any kappa gives some a, so any statement about a alone that follows holds for all a -/
theorem no_consequence_full (C : Consts) {g Tm : T2} {τ : X → ℝ} (h : ∀ x, Q g τ x = 1) (e : Einstein C.K C.Lam g Tm) (R : ℝ → Prop)
    (hR : ∀ a F, 0 < a → F.g = g → Theory C a 0 F Tm → R a) : ∀ a, 0 < a → R a :=
  fun a ha => hR a _ ha rfl ((free_fall C a h).2 e)

/-- **Wherever the law's own field P is zero, a0 is in none of the four equations**, whatever the clock does: also when the clock carries the evenly spread cold part -/
theorem pull_off (C : Consts) (a b : ℝ) {F : Fields} (h0 : F.P = fun _ _ => 0) {Tm : T2} (t : Theory C a 0 F Tm) : Theory C b 0 F Tm := by
  have hP : ∀ m x, Pd F m x = 0 := fun m x => by simp [Pd, h0]
  have hN : ∀ x, Pn F x = 0 := fun x => by simp [Pn, h0]
  have hW : ∀ c m n x, TW C c 0 F m n x = 0 := fun c m n x => by simp [TW, hP, hN, W, KW']
  refine ⟨t.e1, fun m x => ?_, t.e3, fun m n x => ?_⟩
  · have := t.e2 m x
    simp only [E2, hP, zero_div, mul_zero] at this ⊢; exact this
  · have := t.e4 m n x
    simp only [E4, hW] at this ⊢; exact this

/-! ## Such clocks -/
/-- in coordinates with g^00 = -1 and g^0i = 0 the time coordinate is a clock in free fall -/
theorem synchronous {g : T2} (h0 : ∀ x, (g x)⁻¹ 0 0 = -1) (x : X) : Q g (fun y => y 0) x = 1 := by
  have p : ∀ m, pd (fun y : X => y 0) m x = if m = 0 then 1 else 0 := fun m => by
    have : fderiv ℝ (fun y : X => y 0) x = ContinuousLinearMap.proj 0 := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).fderiv
    rw [pd, this]; by_cases hm : m = 0
    · subst hm; simp
    · simp [hm, Pi.single_apply, Ne.symm hm]
  simp [Q, p, h0]

/-- flat space, to show that nothing here is empty -/
def eta : T2 := fun _ => diagonal ![-1, 1, 1, 1]

lemma eta_inv (x : X) : (eta x)⁻¹ = eta x := by
  apply inv_eq_right_inv
  rw [eta, diagonal_mul_diagonal, ← diagonal_one]; congr 1; funext i; fin_cases i <;> simp

lemma eta_ein (m n : Fin 4) (x : X) : Ein eta m n x = 0 := by
  have G : ∀ r m n, Gam eta r m n = fun _ => 0 := fun r m n => by funext y; simp [Gam, eta, pd_const]
  have R : ∀ m n x, Ric eta m n x = 0 := fun m n x => by simp [Ric, G, pd_const]
  simp [Ein, Rsc, R]

theorem flat_example (C : Consts) (hL : C.Lam = 0) (a : ℝ) : Theory C a 0 (freeFall eta fun y => y 0) (fun _ => 0) :=
  (free_fall C a (synchronous fun x => by rw [eta_inv]; simp [eta])).2 fun m n x => by simp [eta_ein, hL]

/-! ## Altered copies, proved false -/
/-- had the law kept an energy s a0^2/K at zero pull, one metric could not serve two values of a0 -/
theorem altered_offset (C : Consts) {s a b : ℝ} (hs : s ≠ 0) (ha : 0 < a) (hb : 0 < b) (hab : a ≠ b) (Tm : T2) :
    ¬ (Theory C a s (freeFall eta fun y => y 0) Tm ∧ Theory C b s (freeFall eta fun y => y 0) Tm) := by
  rintro ⟨h1, h2⟩
  have q : ∀ x, Q eta (fun y => y 0) x = 1 := synchronous fun x => by rw [eta_inv]; simp [eta]
  have e1 := h1.e4 1 1 0; have e2 := h2.e4 1 1 0
  simp only [E4, TW] at e1 e2
  have hN : Pn (freeFall eta fun y => y 0) 0 = 0 := by simp [Pn, freeFall]
  have hP : Pd (freeFall eta fun y => y 0) 1 0 = 0 := by simp [Pd, freeFall]
  have g1 : (freeFall eta fun y => y 0).g 0 1 1 = 1 := by simp [freeFall, eta]
  simp only [hN, hP, g1, W, KW', mul_zero, zero_div, sub_zero, log_one, neg_zero, zero_add, add_zero] at e1 e2
  have hK := C.K_pos
  have h0 := e1.symm.trans e2
  have h3 : 2 * C.K * (s * a ^ 2 / C.K) = 2 * C.K * (s * b ^ 2 / C.K) := by linear_combination (-1) * h0
  have u : ∀ y : ℝ, 2 * C.K * (s * y / C.K) = 2 * s * y := fun y => by field_simp
  rw [u, u] at h3
  have h4 : a ^ 2 = b ^ 2 := mul_left_cancel₀ (mul_ne_zero two_ne_zero hs) h3
  have h5 : (a - b) * (a + b) = 0 := by linear_combination h4
  rcases mul_eq_zero.1 h5 with h | h
  · exact hab (by linarith)
  · linarith

/-- a clock that runs twice as fast in flat empty space is not a solution unless mu = 0 -/
theorem altered_rate (C : Consts) (hL : C.Lam = 0) (hmu : C.mu ≠ 0) (a : ℝ) : ¬ Theory C a 0 (freeFall eta fun y => 2 * y 0) (fun _ => 0) := by
  intro h
  have p : ∀ m x, pd (fun y : X => 2 * y 0) m x = if m = 0 then 2 else 0 := fun m x => by
    have : HasFDerivAt (fun y : X => 2 * y 0) ((2:ℝ) • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0)) x :=
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt).const_mul 2
    rw [pd, this.fderiv]; by_cases hm : m = 0
    · subst hm; simp
    · simp [hm, Pi.single_apply, Ne.symm hm]
  have q : ∀ x, Q eta (fun y => 2 * y 0) x = 2 := fun x => by
    rw [Q, eta_inv]; simp only [p]
    rw [show (-∑ m : Fin 4, ∑ n : Fin 4, eta x m n * (if m = 0 then (2:ℝ) else 0) * (if n = 0 then (2:ℝ) else 0)) = 2 ^ 2 by
      simp [eta]; norm_num]
    exact sqrt_sq (by norm_num)
  have e := h.e4 1 1 0
  have l0 : l eta (fun y => 2 * y 0) = fun _ => log 2 := by funext x; simp [l, q]
  have n1 : nd eta (fun y => 2 * y 0) 1 0 = 0 := by simp [nd, p]
  have hK := C.K_pos
  have hPi : Pi' (freeFall eta fun y => 2 * y 0) 0 = 0 := by simp [Pi', freeFall, pd_const]
  simp only [E4, TQ, TW, TP, hPi, C.Fs_zero] at e
  have t0 : 2 * C.K * (C.mu ^ 2 * (2 - 1) ^ 2 / (2 * C.K)) = C.mu ^ 2 := by field_simp; norm_num
  have e' : (0:ℝ) = 2 * C.K * (C.mu ^ 2 * (2 - 1) ^ 2 / (2 * C.K)) := by
    simpa [freeFall, Pn, Pd, W, KW', eta_ein, hL, n1, q, eta, divP, pd_const] using e
  rw [t0] at e'
  exact hmu (pow_eq_zero_iff two_ne_zero |>.1 e'.symm)

end FRE
-- END COPY

namespace KTN1
open FRE MeasureTheory

/-- the same constants with another Lambda -/
def withLam (C : Consts) (L : ℝ) : Consts := { C with Lam := L }

/-- **N1. A rest energy of the law is Lambda.** -/
theorem offset_is_lambda (C : Consts) (a s : ℝ) (F : Fields) (Tm : T2) :
    Theory C a s F Tm ↔ Theory (withLam C (C.Lam + 2 * s * a ^ 2)) a 0 F Tm := by
  have hK := C.K_pos
  have h2 : 2 * C.K * (s * a ^ 2 / C.K) = 2 * s * a ^ 2 := by field_simp
  have key : ∀ m n x, E4 C a s F Tm m n x ↔ E4 (withLam C (C.Lam + 2 * s * a ^ 2)) a 0 F Tm m n x := fun m n x => by
    have hT : TW C a s F m n x = TW (withLam C (C.Lam + 2 * s * a ^ 2)) a 0 F m n x - F.g x m n * (s * a ^ 2 / C.K) := by
      simp only [TW, withLam]; ring
    have e1 : E4 C a s F Tm m n x ↔ Ein F.g m n x + C.Lam * F.g x m n = 2 * C.K * (Tm x m n + TQ C F m n x + TW C a s F m n x + TP C F m n x) := Iff.rfl
    have e2 : E4 (withLam C (C.Lam + 2 * s * a ^ 2)) a 0 F Tm m n x ↔ Ein F.g m n x + (C.Lam + 2 * s * a ^ 2) * F.g x m n =
      2 * C.K * (Tm x m n + TQ C F m n x + TW (withLam C (C.Lam + 2 * s * a ^ 2)) a 0 F m n x + TP C F m n x) := Iff.rfl
    rw [e1, e2, hT]
    constructor
    · intro h; linear_combination h - F.g x m n * h2
    · intro h; linear_combination h + F.g x m n * h2
  constructor
  · exact fun t => ⟨t.e1, t.e2, t.e3, fun m n x => (key m n x).1 (t.e4 m n x)⟩
  · exact fun t => ⟨t.e1, t.e2, t.e3, fun m n x => (key m n x).2 (t.e4 m n x)⟩

/-- **With Lambda free, a rest energy selects nothing:** one metric, matter and clock in free fall serve every a0 and every s. -/
theorem every_kappa_with_offset (C : Consts) (L : ℝ) {g Tm : T2} {τ : X → ℝ} (h : ∀ x, Q g τ x = 1) (e : Einstein C.K L g Tm) (a s : ℝ) :
    Theory (withLam C (L - 2 * s * a ^ 2)) a s (freeFall g τ) Tm := by
  rw [offset_is_lambda, free_fall _ _ h]
  intro m n x
  have := e m n x
  show Ein g m n x + (L - 2 * s * a ^ 2 + 2 * s * a ^ 2) * g x m n = 2 * C.K * Tm x m n
  rw [sub_add_cancel]; exact this

/-- N2. For every a and s exactly one Lambda gives the vacuum density rho -/
theorem one_lambda {K : ℝ} (hK : 0 < K) (ρ a s : ℝ) : ∃! L : ℝ, ρ = (L + 2 * s * a ^ 2) / (2 * K) := by
  refine ⟨2 * K * ρ - 2 * s * a ^ 2, by simp only; field_simp; ring, fun L h => ?_⟩
  simp only at h; rw [h]; field_simp; ring

/-- N3. No other constant (Lambda = 0): kappa^2 = 4 pi/s. This is KDL1 `onescale`. -/
theorem no_other_constant {G ρ s κ a : ℝ} (hG : 0 < G) (hρ : 0 < ρ) (hs : 0 < s) (ha : a = κ * √(G * ρ)) (h : ρ = s * a ^ 2 / (4 * π * G)) :
    κ ^ 2 = 4 * π / s := by
  have hp := pi_pos
  rw [ha, mul_pow, sq_sqrt (by positivity)] at h
  have h1 : ρ * (κ ^ 2 * s) = ρ * (4 * π) := by field_simp at h; linear_combination (-ρ) * h
  rw [eq_div_iff hs.ne']; exact mul_left_cancel₀ hρ.ne' h1

/-- WILD: a law built as an average over thresholds k ≥ 0 has an extra pull that never falls -/
theorem stack_extra_grows (μ : Measure ℝ) [IsProbabilityMeasure μ] (hk : ∀ᵐ k ∂μ, 0 ≤ k) {g1 g2 : ℝ} (h0 : 0 ≤ g1) (h : g1 ≤ g2) :
    g1 - ∫ k, max (g1 - k) 0 ∂μ ≤ g2 - ∫ k, max (g2 - k) 0 ∂μ := by
  have I : ∀ g : ℝ, 0 ≤ g → Integrable (fun k => max (g - k) 0) μ := fun g hg => by
    refine Integrable.mono' (integrable_const g) (by fun_prop) ?_
    filter_upwards [hk] with k hk
    rw [Real.norm_eq_abs, abs_of_nonneg (le_max_right _ _)]
    exact max_le (by linarith) hg
  have h2 : ∫ k, max (g2 - k) 0 ∂μ ≤ ∫ k, (max (g1 - k) 0 + (g2 - g1)) ∂μ := by
    refine integral_mono (I g2 (h0.trans h)) ((I g1 h0).add (integrable_const _)) fun k => ?_
    exact max_le (by linarith [le_max_left (g1 - k) 0]) (by linarith [le_max_right (g1 - k) 0])
  rw [integral_add (I g1 h0) (integrable_const _)] at h2
  simp at h2
  linarith

/-! ## Altered copies, proved false -/

/-- altered N1: "the rest energy changes nothing, Lambda kept" fails already in flat empty space -/
theorem altered_N1 (C : Consts) (hL : C.Lam = 0) {a s : ℝ} (ha : a ≠ 0) (hs : s ≠ 0) :
    ¬ ∀ (F : Fields) (Tm : T2), Theory C a s F Tm ↔ Theory C a 0 F Tm := by
  intro h
  have t0 := flat_example C hL a
  have t1 := (offset_is_lambda C a s _ _).1 ((h _ _).2 t0)
  have q : ∀ x, Q eta (fun y => y 0) x = 1 := synchronous fun x => by rw [eta_inv]; simp [eta]
  have e := (free_fall _ a q).1 t1 1 1 0
  have e' : (C.Lam + 2 * s * a ^ 2) * eta 0 1 1 = 0 := by
    have : Ein eta 1 1 0 + (C.Lam + 2 * s * a ^ 2) * eta 0 1 1 = 2 * C.K * 0 := e
    rw [eta_ein] at this; linarith
  have g1 : eta 0 1 1 = 1 := by simp [eta]
  rw [g1, hL, zero_add, mul_one] at e'
  have : s * a ^ 2 ≠ 0 := by positivity
  exact this (by linarith)

/-- altered N2: "with Lambda = 0 two scales can share one density" -/
theorem altered_N2 {K ρ a b s : ℝ} (hK : 0 < K) (hs : 0 < s) (ha : 0 < a) (hb : 0 < b) (hab : a ≠ b) :
    ¬ (ρ = (0 + 2 * s * a ^ 2) / (2 * K) ∧ ρ = (0 + 2 * s * b ^ 2) / (2 * K)) := by
  rintro ⟨h1, h2⟩
  have h3 := h1.symm.trans h2
  rw [div_left_inj' (by positivity), zero_add, zero_add] at h3
  have h4 : a ^ 2 = b ^ 2 := mul_left_cancel₀ (by positivity : 2 * s ≠ 0) h3
  exact hab ((pow_left_inj₀ ha.le hb.le two_ne_zero).1 h4)

end KTN1
#print axioms KTN1.offset_is_lambda
#print axioms KTN1.every_kappa_with_offset
#print axioms KTN1.one_lambda
#print axioms KTN1.no_other_constant
#print axioms KTN1.stack_extra_grows
#print axioms KTN1.altered_N1
#print axioms KTN1.altered_N2
