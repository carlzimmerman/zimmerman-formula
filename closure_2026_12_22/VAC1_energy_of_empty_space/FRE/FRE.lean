import Mathlib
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
#print axioms FRE.free_fall
#print axioms FRE.every_kappa_full
#print axioms FRE.no_consequence_full
#print axioms FRE.pull_off
#print axioms FRE.synchronous
#print axioms FRE.flat_example
#print axioms FRE.altered_offset
#print axioms FRE.altered_rate
