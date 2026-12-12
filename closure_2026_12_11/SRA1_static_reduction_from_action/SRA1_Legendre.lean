import SRA1_Defs

/-! # SRA1_Legendre: block B (the P slot at P not null, the law's W, the P equation, the Legendre step,
the elimination on the static configuration)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

/-! ## Helpers: the P line through a jet -/

lemma lg_q (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) :
    ∑ a, ∑ b, (jPl j e ε).G a b * (jPl j e ε).P a * (jPl j e ε).P b =
      (∑ a, ∑ b, j.G a b * j.P a * j.P b) + ε * (∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b))
        + ε ^ 2 * (∑ a, ∑ b, j.G a b * e a * e b) := by
  simp only [jPl, Fin.sum_univ_four]; ring

lemma lg_PA (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) :
    ∑ a, ∑ b, (jPl j e ε).G a b * (jPl j e ε).P a * (jPl j e ε).A b =
      (∑ a, ∑ b, j.G a b * j.P a * j.A b) + ε * (∑ a, ∑ b, j.G a b * e a * j.A b) := by
  simp only [jPl, Jet.A_P, Fin.sum_univ_four]; ring

lemma lg_nP (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) :
    ∑ a, (jPl j e ε).nu a * (jPl j e ε).P a = (∑ a, j.nu a * j.P a) + ε * ∑ a, j.nu a * e a := by
  simp only [jPl, Jet.nu_P, Fin.sum_univ_four]; ring

lemma lg_Pi (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) : (jPl j e ε).Pi = j.Pi + ε * piE j e := by
  simp only [jPl, Jet.Pi, Jet.Gm_P, Jet.A_P, piE, Fin.sum_univ_four]; ring

lemma lg_Pn (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) :
    (jPl j e ε).Pn = Real.sqrt ((∑ a, ∑ b, j.G a b * j.P a * j.P b)
      + ε * (∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)) + ε ^ 2 * (∑ a, ∑ b, j.G a b * e a * e b)) := by
  unfold Jet.Pn; rw [lg_q]

/-- the density along the P line, split into its pieces. -/
lemma lg_core (mu gam K : ℝ) {W F : ℝ → ℝ} (j : Jet) (e : Fin 4 → ℝ) {dW dF : ℝ}
    (hW : HasDerivAt (fun ε => W (K * (jPl j e ε).Pn)) dW 0)
    (hF : HasDerivAt (fun ε => gam * F (jPl j e ε).Pi) dF 0) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jPl j e ε))
      (Sg j.G * ((∑ a, ∑ b, j.G a b * e a * j.A b) - dW - dF + j.lam * ∑ a, j.nu a * e a)) 0 := by
  have hfun : ∀ ε, Ldens mu gam K W F (jPl j e ε) = Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) +
      ((∑ a, ∑ b, j.G a b * j.P a * j.A b) + ε * (∑ a, ∑ b, j.G a b * e a * j.A b)) -
      W (K * (jPl j e ε).Pn) - gam * F (jPl j e ε).Pi +
      j.lam * ((∑ a, j.nu a * j.P a) + ε * ∑ a, j.nu a * e a)) := by
    intro ε
    unfold Ldens
    rw [lg_PA, lg_nP]
    rfl
  have h := (((((hasDerivAt_const (0:ℝ) (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K))).add
    (((hasDerivAt_id' (0:ℝ)).mul_const (∑ a, ∑ b, j.G a b * e a * j.A b)).const_add
      (∑ a, ∑ b, j.G a b * j.P a * j.A b))).sub hW).sub hF).add
    ((((hasDerivAt_id' (0:ℝ)).mul_const (∑ a, j.nu a * e a)).const_add (∑ a, j.nu a * j.P a)).const_mul
      j.lam)).const_mul (Sg j.G)
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => hfun ε)).congr_deriv ?_
  ring

lemma lg_Fline (gam : ℝ) {F : ℝ → ℝ} {f1 : ℝ} (j : Jet) (e : Fin 4 → ℝ) (hF : HasDerivAt F f1 j.Pi) :
    HasDerivAt (fun ε => gam * F (jPl j e ε).Pi) (gam * f1 * piE j e) 0 := by
  have hl : HasDerivAt (fun ε : ℝ => j.Pi + ε * piE j e) (1 * piE j e) 0 :=
    ((hasDerivAt_id' (0:ℝ)).mul_const (piE j e)).const_add j.Pi
  have hc := hF.comp_of_eq 0 hl (by simp)
  have h := hc.const_mul gam
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)).congr_deriv (by ring)
  simp only [Function.comp_def, lg_Pi]

/-- the inner square root along the P line, at G(P, P) > 0. -/
lemma lg_Pnline {K : ℝ} (j : Jet) (e : Fin 4 → ℝ) (hq : 0 < ∑ a, ∑ b, j.G a b * j.P a * j.P b) :
    HasDerivAt (fun ε => K * (jPl j e ε).Pn)
      (K * ((∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)) / (2 * j.Pn))) 0 := by
  set q0 := ∑ a, ∑ b, j.G a b * j.P a * j.P b
  set s1 := ∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)
  set s2 := ∑ a, ∑ b, j.G a b * e a * e b
  have hp : HasDerivAt (fun ε : ℝ => q0 + ε * s1 + ε ^ 2 * s2) s1 0 := by
    have h := ((((hasDerivAt_id' (0:ℝ)).mul_const s1).const_add q0).add
      (((hasDerivAt_id' (0:ℝ)).pow 2).mul_const s2))
    refine h.congr_deriv ?_
    simp
  have hs := hp.sqrt (by simpa using hq.ne')
  have h := hs.const_mul K
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)).congr_deriv ?_
  · simp only [lg_Pn, q0, s1, s2]
  · simp [Jet.Pn, q0]

/-- B1: the P slot of the record's density at a general jet with G(P, P) > 0 (no symmetry of G assumed):
d/deps Ldens(P + eps e) = sqrt(-g)[ G(e, A) - W'(K|P|) K (G(e,P) + G(P,e))/(2|P|) - gam F'(Pi) dPi(e) + lam n.e ]. -/
theorem var_P_gen (mu gam K : ℝ) {W F : ℝ → ℝ} {w1 f1 : ℝ} (j : Jet) (e : Fin 4 → ℝ)
    (hq : 0 < ∑ a, ∑ b, j.G a b * j.P a * j.P b) (hW : HasDerivAt W w1 (K * j.Pn)) (hF : HasDerivAt F f1 j.Pi) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jPl j e ε))
      (Sg j.G * ((∑ a, ∑ b, j.G a b * e a * j.A b)
        - w1 * K * (∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)) / (2 * j.Pn)
        - gam * f1 * piE j e + j.lam * ∑ a, j.nu a * e a)) 0 := by
  have hWl := hW.comp_of_eq 0 (lg_Pnline (K := K) j e hq) (by simp [jPl, Jet.Pn])
  have h := lg_core mu gam K j e hWl (lg_Fline gam j e hF)
  refine h.congr_deriv ?_
  ring

/-- B2: the law's W: W(0) = 0, W'(0) = 0, and K W'(s) = a0 s/(a0 - s) on [0, a0). -/
theorem Wlaw_zero (a0 K : ℝ) : Wlaw a0 K 0 = 0 := by simp [Wlaw]

theorem Wlaw_hasDeriv {a0 K s : ℝ} (ha : 0 < a0) (hK : 0 < K) (hs : s < a0) :
    HasDerivAt (Wlaw a0 K) (a0 * s / (K * (a0 - s))) s := by
  have hpos : 0 < 1 - s / a0 := by
    have : s / a0 < 1 := (div_lt_one ha).mpr hs
    linarith
  have h1 : HasDerivAt (fun x : ℝ => 1 - x / a0) (-(1 / a0)) s :=
    ((hasDerivAt_id' s).div_const a0).const_sub 1
  have h2 := h1.log hpos.ne'
  have h3 := ((((hasDerivAt_id' s).div_const a0).neg).sub h2).const_mul (a0 ^ 2 / K)
  have e : Wlaw a0 K = fun x => a0 ^ 2 / K * (-(x / a0) - Real.log (1 - x / a0)) := by
    funext x; rfl
  rw [e]
  refine h3.congr_deriv ?_
  have hd : a0 - s ≠ 0 := by linarith
  have hd' : 1 - s / a0 ≠ 0 := hpos.ne'
  field_simp
  ring

lemma lg_W0 {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) : HasDerivAt (Wlaw a0 K) 0 0 :=
  (Wlaw_hasDeriv ha hK ha).congr_deriv (by simp)

/-- the law's W along the P line, at G(P, P) > 0 or P = 0, inside the domain. -/
lemma lg_Wline {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (j : Jet) (e : Fin 4 → ℝ)
    (hdom : K * j.Pn < a0) (hP : 0 < ∑ a, ∑ b, j.G a b * j.P a * j.P b ∨ j.P = 0) :
    HasDerivAt (fun ε => Wlaw a0 K (K * (jPl j e ε).Pn))
      (a0 * K * (∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)) / (2 * (a0 - K * j.Pn))) 0 := by
  rcases hP with hq | h0
  · have hWl := (Wlaw_hasDeriv ha hK hdom).comp_of_eq 0 (lg_Pnline (K := K) j e hq) (by simp [jPl, Jet.Pn])
    refine hWl.congr_deriv ?_
    have hPn : 0 < j.Pn := Real.sqrt_pos.mpr hq
    have h1 : a0 - K * j.Pn ≠ 0 := by linarith
    field_simp
  · have h := W_sqrt (lg_W0 ha hK) K (∑ a, ∑ b, j.G a b * e a * e b)
    refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)).congr_deriv ?_
    · simp only [lg_Pn, h0, Pi.zero_apply]; simp
    · simp [h0]

/-- B3: with W = Wlaw the P slot has a derivative at every jet inside W's domain, P = 0 included (the |P| kink is
absorbed by W'(0) = 0); the W term is a0 K (G(e,P) + G(P,e))/(2(a0 - K|P|)). -/
theorem var_P_law (mu gam K a0 : ℝ) {F : ℝ → ℝ} {f1 : ℝ} (ha : 0 < a0) (hK : 0 < K) (j : Jet) (e : Fin 4 → ℝ)
    (hdom : K * j.Pn < a0) (hP : 0 < ∑ a, ∑ b, j.G a b * j.P a * j.P b ∨ j.P = 0) (hF : HasDerivAt F f1 j.Pi) :
    HasDerivAt (fun ε => Ldens mu gam K (Wlaw a0 K) F (jPl j e ε))
      (Sg j.G * ((∑ a, ∑ b, j.G a b * e a * j.A b)
        - a0 * K * (∑ a, ∑ b, j.G a b * (e a * j.P b + j.P a * e b)) / (2 * (a0 - K * j.Pn))
        - gam * f1 * piE j e + j.lam * ∑ a, j.nu a * e a)) 0 := by
  exact lg_core mu gam K j e (lg_Wline ha hK j e hdom hP) (lg_Fline gam j e hF)

/-- B3': at gam = 0 the coordinate P slot c has derivative `EPj` (no hypothesis on F). -/
theorem var_P_EPj (mu K a0 : ℝ) {F : ℝ → ℝ} (ha : 0 < a0) (hK : 0 < K) (j : Jet) (c : Fin 4)
    (hdom : K * j.Pn < a0) (hP : 0 < ∑ a, ∑ b, j.G a b * j.P a * j.P b ∨ j.P = 0) :
    HasDerivAt (fun ε => Ldens mu 0 K (Wlaw a0 K) F (jPl j (fun a => if a = c then 1 else 0) ε)) (EPj a0 K j c) 0 := by
  have hF0 : HasDerivAt (fun ε => (0:ℝ) * F (jPl j (fun a => if a = c then 1 else 0) ε).Pi) 0 0 := by
    simp only [zero_mul]; exact hasDerivAt_const _ _
  have h := lg_core mu 0 K j _ (lg_Wline ha hK j (fun a => if a = c then 1 else 0) hdom hP) hF0
  refine h.congr_deriv ?_
  unfold EPj
  congr 1
  generalize a0 - K * j.Pn = D
  fin_cases c <;> simp [Fin.sum_univ_four] <;> ring

/-! ## The P equation -/

lemma lg_inv {a0 σ y : ℝ} (ha : 0 < a0) (hσ : |σ| < a0) :
    y = a0 * σ / (a0 - |σ|) ↔ σ = a0 * y / (a0 + |y|) := by
  have hd : 0 < a0 - |σ| := by linarith
  constructor
  · intro h
    have hy : |y| = a0 * |σ| / (a0 - |σ|) := by
      rw [h, abs_div, abs_mul, abs_of_pos ha, abs_of_pos hd]
    have hs : a0 + |y| = a0 ^ 2 / (a0 - |σ|) := by
      rw [hy]; field_simp; ring
    rw [hs, h]
    field_simp
  · intro h
    have hy0 : 0 < a0 + |y| := by positivity
    have hs : |σ| = a0 * |y| / (a0 + |y|) := by
      rw [h, abs_div, abs_mul, abs_of_pos ha, abs_of_pos hy0]
    have hs2 : a0 - |σ| = a0 ^ 2 / (a0 + |y|) := by
      rw [hs]; field_simp; ring
    rw [hs2, h]
    field_simp

/-- B5: the radial P equation solved: inside W's domain, n1/n = a0 K p/(a0 - K|p|/b) iff p = p*. -/
theorem P_eq_iff {a0 K n n1 b pp : ℝ} (ha : 0 < a0) (hK : 0 < K) (hn : 0 < n) (hb : 0 < b)
    (hdom : K * |pp| / b < a0) :
    n1 / n - a0 * K * pp / (a0 - K * (|pp| / b)) = 0 ↔ pp = pstar a0 K n n1 b := by
  have hσ : |K * pp / b| = K * |pp| / b := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]
  have hdom' : |K * pp / b| < a0 := by rw [hσ]; exact hdom
  have hd : 0 < a0 - K * |pp| / b := by linarith
  have e1 : a0 * K * pp / (a0 - K * (|pp| / b)) = b * (a0 * (K * pp / b) / (a0 - |K * pp / b|)) := by
    rw [hσ, ← mul_div_assoc]
    field_simp
  rw [e1]
  have e2 : n1 / n - b * (a0 * (K * pp / b) / (a0 - |K * pp / b|)) = 0 ↔
      n1 / (n * b) = a0 * (K * pp / b) / (a0 - |K * pp / b|) := by
    rw [sub_eq_zero]
    constructor
    · intro h; rw [div_mul_eq_div_div, h]; field_simp
    · intro h; rw [← h]; field_simp
  rw [e2, lg_inv ha hdom']
  unfold pstar
  constructor
  · intro h; rw [← h]; field_simp
  · intro h; rw [h]; field_simp

/-- B5: p* lies inside W's domain. -/
theorem pstar_dom {a0 K n n1 b : ℝ} (ha : 0 < a0) (hK : 0 < K) (hn : 0 < n) (hb : 0 < b) :
    K * |pstar a0 K n n1 b| / b < a0 := by
  set y := n1 / (n * b)
  have hy0 : 0 < a0 + |y| := by positivity
  have e : K * |pstar a0 K n n1 b| / b = a0 * |y| / (a0 + |y|) := by
    rw [show pstar a0 K n n1 b = b / K * (a0 * y / (a0 + |y|)) from rfl]
    rw [abs_mul, abs_div, abs_div, abs_mul, abs_of_pos hb, abs_of_pos hK, abs_of_pos ha, abs_of_pos hy0]
    field_simp
  rw [e, div_lt_iff₀ hy0]
  nlinarith [abs_nonneg y]

/-! ## The Legendre step -/

lemma lg_gap {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (y σ : ℝ) :
    a0 ^ 2 / K * legH (|y| / a0) - (σ * y / K - Wlaw a0 K |σ|) =
      (a0 ^ 2 * (((1 - |σ| / a0) * (1 + |y| / a0) - 1) -
        (Real.log (1 - |σ| / a0) + Real.log (1 + |y| / a0))) + (|σ| * |y| - σ * y)) / K := by
  unfold legH Wlaw
  generalize Real.log (1 - |σ| / a0) = L1
  generalize Real.log (1 + |y| / a0) = L2
  field_simp
  ring

lemma lg_logs {a0 σ y : ℝ} (ha : 0 < a0) (hσ : |σ| < a0) :
    Real.log (1 - |σ| / a0) + Real.log (1 + |y| / a0) = Real.log ((1 - |σ| / a0) * (1 + |y| / a0)) ∧
      0 < (1 - |σ| / a0) * (1 + |y| / a0) := by
  have hs : 0 < 1 - |σ| / a0 := by
    have : |σ| / a0 < 1 := (div_lt_one ha).mpr hσ
    linarith
  have hu : 0 < 1 + |y| / a0 := by positivity
  exact ⟨(Real.log_mul hs.ne' hu.ne').symm, mul_pos hs hu⟩

/-- B6 (Legendre, one real variable): for |sigma| < a0, sigma y/K - W(|sigma|) <= (a0^2/K) h(|y|/a0). -/
theorem legendre_le {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (y σ : ℝ) (hσ : |σ| < a0) :
    σ * y / K - Wlaw a0 K |σ| ≤ a0 ^ 2 / K * legH (|y| / a0) := by
  have hg := lg_gap ha hK y σ
  obtain ⟨hl, hx⟩ := lg_logs (y := y) ha hσ
  rw [hl] at hg
  have h1 := Real.log_le_sub_one_of_pos hx
  have h2 : σ * y ≤ |σ| * |y| := by rw [← abs_mul]; exact le_abs_self _
  have hn : 0 ≤ (a0 ^ 2 * (((1 - |σ| / a0) * (1 + |y| / a0) - 1) -
      Real.log ((1 - |σ| / a0) * (1 + |y| / a0))) + (|σ| * |y| - σ * y)) / K := by
    apply div_nonneg _ hK.le
    have : 0 ≤ ((1 - |σ| / a0) * (1 + |y| / a0) - 1) - Real.log ((1 - |σ| / a0) * (1 + |y| / a0)) := by
      linarith
    have := mul_nonneg (sq_nonneg a0) this
    linarith
  linarith

/-- B6: equality iff sigma = a0 y/(a0 + |y|) (the maximiser is unique). -/
theorem legendre_eq_iff {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (y σ : ℝ) (hσ : |σ| < a0) :
    σ * y / K - Wlaw a0 K |σ| = a0 ^ 2 / K * legH (|y| / a0) ↔ σ = a0 * y / (a0 + |y|) := by
  have hg := lg_gap ha hK y σ
  obtain ⟨hl, hx⟩ := lg_logs (y := y) ha hσ
  rw [hl] at hg
  set x := (1 - |σ| / a0) * (1 + |y| / a0) with hxdef
  have hy0 : 0 < a0 + |y| := by positivity
  constructor
  · intro heq
    have hz : (a0 ^ 2 * ((x - 1) - Real.log x) + (|σ| * |y| - σ * y)) / K = 0 := by
      rw [← hg]; linarith
    have hz' : a0 ^ 2 * ((x - 1) - Real.log x) + (|σ| * |y| - σ * y) = 0 := by
      rcases div_eq_zero_iff.mp hz with h | h
      · exact h
      · exact absurd h hK.ne'
    have h1 := Real.log_le_sub_one_of_pos hx
    have h2 : σ * y ≤ |σ| * |y| := by rw [← abs_mul]; exact le_abs_self _
    have ha2 : 0 < a0 ^ 2 := by positivity
    have hA : (x - 1) - Real.log x = 0 := by
      by_contra hne
      have : 0 < (x - 1) - Real.log x := lt_of_le_of_ne (by linarith) (Ne.symm hne)
      nlinarith [mul_pos ha2 this]
    have hB : σ * y = |σ| * |y| := by
      have : a0 ^ 2 * ((x - 1) - Real.log x) = 0 := by rw [hA]; ring
      linarith
    have hx1 : x = 1 := by
      by_contra hne
      have := Real.log_lt_sub_one_of_pos hx hne
      linarith
    have hC : |σ| * (a0 + |y|) = a0 * |y| := by
      rw [hxdef] at hx1
      field_simp at hx1
      nlinarith [hx1]
    rw [eq_div_iff hy0.ne']
    rcases lt_trichotomy y 0 with hy | hy | hy
    · have hay : |y| = -y := abs_of_neg hy
      rw [hay] at hB hC ⊢
      have hs : σ = -|σ| := by
        have : (σ + |σ|) * y = 0 := by linarith
        rcases mul_eq_zero.mp this with h | h
        · linarith
        · exact absurd h hy.ne
      rw [hs]; linarith
    · subst hy
      simp at hC
      rcases hC with h | h
      · rw [h]; simp
      · exact absurd h ha.ne'
    · have hay : |y| = y := abs_of_pos hy
      rw [hay] at hB hC ⊢
      have hs : σ = |σ| := by
        have : (σ - |σ|) * y = 0 := by linarith
        rcases mul_eq_zero.mp this with h | h
        · linarith
        · exact absurd h hy.ne'
      rw [hs]; linarith
  · intro h
    have hs : |σ| = a0 * |y| / (a0 + |y|) := by
      rw [h, abs_div, abs_mul, abs_of_pos ha, abs_of_pos hy0]
    have hx1 : x = 1 := by
      rw [hxdef, hs]; field_simp; ring
    have hB : |σ| * |y| = σ * y := by
      rw [← abs_mul]
      apply abs_of_nonneg
      have : σ * y = a0 * y ^ 2 / (a0 + |y|) := by rw [h]; ring
      rw [this]; positivity
    have : a0 ^ 2 / K * legH (|y| / a0) - (σ * y / K - Wlaw a0 K |σ|) = 0 := by
      rw [hg, hx1, hB]; simp
    linarith

/-! ## The elimination on the static configuration -/

lemma lg_lmat {a0 K : ℝ} (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ) {r n n1 b pp pi : ℝ} (hn : 0 < n) (hb : 0 < b) :
    lmat mu 0 K (Wlaw a0 K) F r n n1 b pp pi =
      n * b ^ 3 * r ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) +
        ((K * pp / b) * (n1 / (n * b)) / K - Wlaw a0 K |K * pp / b|)) := by
  have hσ : |K * pp / b| = K * |pp| / b := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]
  unfold lmat
  rw [hσ]
  have : (K * pp / b) * (n1 / (n * b)) / K = pp * n1 / (n * b ^ 2) := by
    field_simp
  rw [this]
  ring

lemma lg_lmatstar {a0 K : ℝ} (ha : 0 < a0) (mu : ℝ) {r n n1 b : ℝ} (hn : 0 < n) (hb : 0 < b) :
    lmatstar a0 mu K r n n1 b =
      n * b ^ 3 * r ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K * legH (|n1 / (n * b)| / a0)) := by
  unfold lmatstar
  have : |n1| / (a0 * n * b) = |n1 / (n * b)| / a0 := by
    rw [abs_div, abs_mul, abs_of_pos hn, abs_of_pos hb]
    field_simp
  rw [this]

/-- B7 (elimination on the static configuration, gam = 0): the matter part is at most its eliminated value, for every
p inside W's domain. -/
theorem lmat_le_lmatstar {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ) {r n n1 b pp pi : ℝ}
    (hn : 0 < n) (hb : 0 < b) (hdom : K * |pp| / b < a0) :
    lmat mu 0 K (Wlaw a0 K) F r n n1 b pp pi ≤ lmatstar a0 mu K r n n1 b := by
  rw [lg_lmat hK mu F hn hb, lg_lmatstar ha mu hn hb]
  have hσ : |K * pp / b| < a0 := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]; exact hdom
  have hc : 0 ≤ n * b ^ 3 * r ^ 2 := by positivity
  apply mul_le_mul_of_nonneg_left _ hc
  have := legendre_le ha hK (n1 / (n * b)) (K * pp / b) hσ
  linarith

lemma lg_pstar_sigma {a0 K n n1 b : ℝ} (hK : 0 < K) (hb : 0 < b) :
    K * pstar a0 K n n1 b / b = a0 * (n1 / (n * b)) / (a0 + |n1 / (n * b)|) := by
  unfold pstar
  field_simp

/-- B7: the value at p = p* is the eliminated value (gam = 0). -/
theorem lmat_pstar {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ) {r n n1 b pi : ℝ}
    (hn : 0 < n) (hb : 0 < b) :
    lmat mu 0 K (Wlaw a0 K) F r n n1 b (pstar a0 K n n1 b) pi = lmatstar a0 mu K r n n1 b := by
  rw [lg_lmat hK mu F hn hb, lg_lmatstar ha mu hn hb]
  have hdom := pstar_dom (n1 := n1) ha hK hn hb
  have hσ : |K * pstar a0 K n n1 b / b| < a0 := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]; exact hdom
  rw [(legendre_eq_iff ha hK (n1 / (n * b)) _ hσ).mpr (lg_pstar_sigma hK hb)]

/-- B7: for r != 0 the value is reached only at p = p*. -/
theorem lmat_eq_iff {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ) {r n n1 b pp pi : ℝ}
    (hr : r ≠ 0) (hn : 0 < n) (hb : 0 < b) (hdom : K * |pp| / b < a0) :
    lmat mu 0 K (Wlaw a0 K) F r n n1 b pp pi = lmatstar a0 mu K r n n1 b ↔ pp = pstar a0 K n n1 b := by
  rw [lg_lmat hK mu F hn hb, lg_lmatstar ha mu hn hb]
  have hσ : |K * pp / b| < a0 := by
    rw [abs_div, abs_mul, abs_of_pos hK, abs_of_pos hb]; exact hdom
  have hc : n * b ^ 3 * r ^ 2 ≠ 0 := by positivity
  rw [mul_right_inj' hc, add_right_inj, legendre_eq_iff ha hK _ _ hσ, ← lg_pstar_sigma (a0 := a0) (n := n)
    (n1 := n1) hK hb]
  constructor
  · intro h
    have : K * pp = K * pstar a0 K n n1 b := by
      have := congrArg (· * b) h
      rwa [div_mul_cancel₀ _ hb.ne', div_mul_cancel₀ _ hb.ne'] at this
    exact mul_left_cancel₀ hK.ne' this
  · intro h; rw [h]

/-- B-witness: p* is not zero on the witness (a0 = K = 1, r = 1). -/
theorem pstar_witness_ne : pstar 1 1 (Nw 1) (deriv Nw 1) (Bw 1) ≠ 0 := by
  have hd : HasDerivAt Nw (1 / 4) 1 := by
    have h := (((hasDerivAt_id' (1:ℝ)).add_const 1).inv (by norm_num)).const_sub 2
    have e : Nw = fun r => 2 - (r + 1)⁻¹ := by funext r; show 2 - 1 / (r + 1) = _; rw [one_div]
    rw [e]
    refine h.congr_deriv ?_
    norm_num
  rw [hd.deriv]
  unfold pstar Nw Bw
  norm_num [abs_of_pos]

end SRA1
end
