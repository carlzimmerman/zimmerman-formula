import QW5Chain5Fields

/-!
# QW5ShortTimeType — the TYPE of the frozen M1-M4 system, reduced to first order in tau

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

The frozen system (QW5_CHAIN5 `MovingFields`, the refined u-form of THEORY.md M1-M4):

    (E1) Q_tau + V Q_u = 0
    (E2) V_tau + V V_u = p/(1-|p|) - (1+Q)/u^2,    p = (Q-C)/u^2
    (E4) C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)

Written as a first-order system in tau for the four unknowns `(Q, V, C, W := C_u)` the tau-principal
matrix is `diag(1, 1, 0, 0)`:

  * `tau_principal_singular` — it is SINGULAR, and the two carrier slots `(C, W)` span its kernel.
    The carrier block therefore carries no tau evolution at all: the frozen system is a
    differential-algebraic system of index one in tau (the constraint determines `C` from `Q` at
    each tau), NOT a Cauchy problem and NOT parabolic (no second-order tau term, no tau damping).
  * `transport_principal_is_scalar`, `transport_char_poly`, `transport_symbol_vanishes` — the
    `(Q,V)` block's u-principal matrix is the SCALAR matrix `V . 1`, with characteristic polynomial
    `(V - lam)^2` and symbol zero at `lam = V`. One characteristic speed, algebraic multiplicity
    two, geometric multiplicity two: symmetric hyperbolic with a DEGENERATE (single, double) speed,
    not strictly hyperbolic.
  * `characteristic_charge`, `characteristic_velocity` — along the single characteristic field
    `X' = V(tau, X)` the transported pair obeys an ODE: charge constant on labels, velocity obeying
    `D/Dtau V = W'(p) - (1+Q)/u^2`. The Lagrangian reduction.
  * `p_form` — the carrier equation in the polarization variable `p` (algebraic identity).
  * `slope_lipschitz` — the scalar Lipschitz constant of `W' = p/(1-|p|)` on the cap:
    `|W'(p1) - W'(p2)| <= |p1 - p2| / (1-p0)^2`.
-/

noncomputable section

namespace QW5ShortTime

open Set Filter Matrix
open scoped Topology

/-! ## 1 · The tau-pencil is singular: the carrier is a constraint -/

/-- The `tau`-principal matrix of the first-order system for `(Q, V, C, W)` with `W = C_u`: only the
two transported components carry a `tau` derivative. -/
def principalTau : Matrix (Fin 4) (Fin 4) ℝ := !![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 0, 0; 0, 0, 0, 0]

/-- **The type of the frozen system.** The `tau`-principal matrix is singular and the two carrier
slots `(C, W)` lie in its kernel: there is no `tau` evolution for the carrier, so the system is a
differential-algebraic (index-one constraint) system in `tau`, not a Cauchy problem. -/
theorem tau_principal_singular :
    Matrix.det principalTau = 0 ∧
      principalTau *ᵥ ![0, 0, 1, 0] = 0 ∧ principalTau *ᵥ ![0, 0, 0, 1] = 0 := by
  have h : principalTau = Matrix.diagonal (fun i : Fin 4 => ![1, 1, 0, 0] i) := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [principalTau, Matrix.diagonal]
  refine ⟨?_, ?_, ?_⟩
  · rw [h, Matrix.det_diagonal, Fin.prod_univ_four]
    simp
  · ext i
    fin_cases i <;>
      simp [principalTau, Matrix.mulVec, dotProduct, Fin.sum_univ_four]
  · ext i
    fin_cases i <;>
      simp [principalTau, Matrix.mulVec, dotProduct, Fin.sum_univ_four]

/-! ## 2 · The transported block: one characteristic speed, double -/

/-- The `u`-principal matrix of the transported pair `(Q,V)`: both components carry the same
coefficient `V`. -/
def principalU2 (V : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![V, 0; 0, V]

/-- The principal matrix of the transported block is a SCALAR matrix (so the system is trivially
symmetrizable: symmetric hyperbolic in the weak sense). -/
theorem transport_principal_is_scalar (V : ℝ) :
    principalU2 V = V • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [principalU2]

/-- Its characteristic polynomial is `(V - lam)^2`: ONE characteristic speed, algebraic
multiplicity two. -/
theorem transport_char_poly (V lam : ℝ) :
    Matrix.det (principalU2 V - lam • (1 : Matrix (Fin 2) (Fin 2) ℝ)) = (V - lam) ^ 2 := by
  have h : principalU2 V - lam • (1 : Matrix (Fin 2) (Fin 2) ℝ) = !![V - lam, 0; 0, V - lam] := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [principalU2]
  rw [h, Matrix.det_fin_two]
  simp
  ring

/-- At the characteristic speed the symbol matrix is ZERO: geometric multiplicity two. The block is
therefore diagonalisable (symmetric hyperbolic) but NOT strictly hyperbolic. -/
theorem transport_symbol_vanishes (V : ℝ) :
    principalU2 V - V • (1 : Matrix (Fin 2) (Fin 2) ℝ) = 0 := by
  rw [transport_principal_is_scalar]
  simp

/-- Exactly one characteristic speed: `det (V . 1 - lam . 1) = 0` iff `lam = V`. -/
theorem transport_speed_unique (V lam : ℝ) :
    Matrix.det (principalU2 V - lam • (1 : Matrix (Fin 2) (Fin 2) ℝ)) = 0 ↔ lam = V := by
  rw [transport_char_poly]
  constructor
  · intro h
    have := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h
    linarith
  · intro h
    subst h
    ring

/-! ## 3 · The characteristic reduction (the Lagrangian form) -/

/-- **E1 along the characteristic.** If `Q` satisfies the transport identity `Q_tau + V Q_u = 0`
and `X` solves `X' = V(tau, X)`, the enclosed charge of the label is constant:
`d/dtau Q(tau, X tau) = 0`. -/
theorem characteristic_charge {Q V : ℝ → ℝ → ℝ} {Qt Qu : ℝ → ℝ → ℝ} {X : ℝ → ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => Q s y) (Qt t y) t)
    (h2 : ∀ t y, HasDerivAt (Q t) (Qu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Qu p.1 p.2) (t, y))
    (hE1 : ∀ t y, Qt t y + Qu t y * V t y = 0)
    (hX : ∀ t, HasDerivAt X (V t (X t)) t) (τ : ℝ) :
    HasDerivAt (fun s => Q s (X s)) 0 τ := by
  have h := QW5Chain5.bivariate_hasDerivAt Q Qt Qu X (V τ (X τ)) τ h1 h2 (c1 τ (X τ))
    (c2 τ (X τ)) (hX τ)
  simpa [hE1 τ (X τ)] using h

/-- **E2 along the characteristic.** Along the same characteristic field, the velocity obeys the
ODE `D/Dtau V = W'(p) - (1+Q)/u^2` with `p = (Q-C)/X^2`: the force law in Lagrangian form. Both
transported components share the one field `X`. -/
theorem characteristic_velocity {V C Q : ℝ → ℝ → ℝ} {Vt Vu : ℝ → ℝ → ℝ} {X : ℝ → ℝ}
    (h1 : ∀ t y, HasDerivAt (fun s => V s y) (Vt t y) t)
    (h2 : ∀ t y, HasDerivAt (V t) (Vu t y) y)
    (c1 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Vt p.1 p.2) (t, y))
    (c2 : ∀ t y, ContinuousAt (fun p : ℝ × ℝ => Vu p.1 p.2) (t, y))
    (hE2 : ∀ t y, Vt t y + Vu t y * V t y
      = (Q t y - C t y) / y ^ 2 / (1 - |(Q t y - C t y) / y ^ 2|) - (1 + Q t y) / y ^ 2)
    (hX : ∀ t, HasDerivAt X (V t (X t)) t) (τ : ℝ) :
    HasDerivAt (fun s => V s (X s))
      ((Q τ (X τ) - C τ (X τ)) / (X τ) ^ 2 / (1 - |(Q τ (X τ) - C τ (X τ)) / (X τ) ^ 2|)
        - (1 + Q τ (X τ)) / (X τ) ^ 2) τ := by
  have h := QW5Chain5.bivariate_hasDerivAt V Vt Vu X (V τ (X τ)) τ h1 h2 (c1 τ (X τ))
    (c2 τ (X τ)) (hX τ)
  simpa [hE2 τ (X τ)] using h

/-! ## 4 · The carrier equation in the polarization variable -/

/-- **The polarization form.** With `A = u^2 p` (i.e. `C = Q - A`), the carrier equation
`A'' - 2 A'/u = Q'' - 2 Q'/u + eta^2 A/(1-|p|)` is the ODE
`(u^2 p')' - 2 p = Q'' - 2 Q'/u + eta^2 u^2 p/(1-|p|)`. Stated with the derivative chain as explicit
hypotheses, so the identity is pure algebra. -/
theorem p_form (u p p' p'' _Q Q' Q'' A A' A'' eta : ℝ) (hu : u ≠ 0)
    (hA : A = u ^ 2 * p) (hA1 : A' = 2 * u * p + u ^ 2 * p')
    (hA2 : A'' = 2 * p + 4 * u * p' + u ^ 2 * p'')
    (hODE : A'' - 2 * A' / u = Q'' - 2 * Q' / u + eta ^ 2 * A / (1 - |p|)) :
    u ^ 2 * p'' + 2 * u * p' - 2 * p = Q'' - 2 * Q' / u + eta ^ 2 * (u ^ 2 * p) / (1 - |p|) := by
  have h1 : u ^ 2 * p'' + 2 * u * p' - 2 * p = A'' - 2 * A' / u := by
    rw [hA2, hA1]
    field_simp
    ring
  rw [h1, ← hA, hODE]

/-! ## 5 · The scalar slope bound: the contraction constant on the cap -/

/-- **The scalar Lipschitz constant of `W'`.** On the cap `|p| <= p0 < 1` the force map
`p |-> p/(1-|p|)` is Lipschitz with constant `1/(1-p0)^2`; this is the constant the short-time
argument consumes. (Case split on the signs; in every case the difference is
`(p1-p2)` over the two positive denominators, up to a numerator that never exceeds `|p1-p2|`.) -/
theorem slope_lipschitz {p0 p1 p2 : ℝ} (_h0 : 0 ≤ p0) (hp0 : p0 < 1)
    (h1 : |p1| ≤ p0) (h2 : |p2| ≤ p0) :
    |p1 / (1 - |p1|) - p2 / (1 - |p2|)| ≤ |p1 - p2| / (1 - p0) ^ 2 := by
  have hp1 : |p1| < 1 := lt_of_le_of_lt h1 hp0
  have hp2 : |p2| < 1 := lt_of_le_of_lt h2 hp0
  have hd : (1 - p0) ^ 2 ≤ (1 - |p1|) * (1 - |p2|) := by nlinarith [abs_nonneg p1, abs_nonneg p2]
  have hn1 : (1 : ℝ) - p1 ≠ 0 := by
    intro h
    have hp : p1 = 1 := by linarith
    rw [hp] at hp1
    norm_num at hp1
  have hn2 : (1 : ℝ) - p2 ≠ 0 := by
    intro h
    have hp : p2 = 1 := by linarith
    rw [hp] at hp2
    norm_num at hp2
  have hp1n : (1 : ℝ) + p1 ≠ 0 := by
    intro h
    have hp : p1 = -1 := by linarith
    rw [hp] at hp1
    norm_num at hp1
  have hp2n : (1 : ℝ) + p2 ≠ 0 := by
    intro h
    have hp : p2 = -1 := by linarith
    rw [hp] at hp2
    norm_num at hp2
  have hpos : (0 : ℝ) < (1 - |p1|) * (1 - |p2|) := by
    have e1 : (0 : ℝ) < 1 - |p1| := by linarith
    have e2 : (0 : ℝ) < 1 - |p2| := by linarith
    exact mul_pos e1 e2
  have hgen : |p1 / (1 - |p1|) - p2 / (1 - |p2|)|
      ≤ |p1 - p2| / ((1 - |p1|) * (1 - |p2|)) := by
    rcases le_total 0 p1 with hs1 | hs1 <;> rcases le_total 0 p2 with hs2 | hs2
    · -- p1 >= 0, p2 >= 0
      have h1' : p1 < 1 := by rw [abs_of_nonneg hs1] at hp1; exact hp1
      have h2' : p2 < 1 := by rw [abs_of_nonneg hs2] at hp2; exact hp2
      have hpos' : (0 : ℝ) < (1 - p1) * (1 - p2) :=
        mul_pos (by linarith) (by linarith)
      have hden : (1 - p1) * (1 - p2) = (1 - |p1|) * (1 - |p2|) := by
        rw [abs_of_nonneg hs1, abs_of_nonneg hs2]
      have e : p1 / (1 - |p1|) - p2 / (1 - |p2|) = (p1 - p2) / ((1 - p1) * (1 - p2)) := by
        rw [abs_of_nonneg hs1, abs_of_nonneg hs2]
        field_simp
        ring
      rw [e, abs_div, abs_of_pos hpos', hden]
    · -- p1 >= 0 >= p2
      have h1' : p1 < 1 := by rw [abs_of_nonneg hs1] at hp1; exact hp1
      have h2' : -p2 < 1 := by rw [abs_of_nonpos hs2] at hp2; exact hp2
      have hpos' : (0 : ℝ) < (1 - p1) * (1 + p2) :=
        mul_pos (by linarith) (by linarith)
      have hden : (1 - p1) * (1 + p2) = (1 - |p1|) * (1 - |p2|) := by
        rw [abs_of_nonneg hs1, abs_of_nonpos hs2]; ring
      have e : p1 / (1 - |p1|) - p2 / (1 - |p2|)
          = (p1 - p2 + 2 * p1 * p2) / ((1 - p1) * (1 + p2)) := by
        rw [abs_of_nonneg hs1, abs_of_nonpos hs2,
          show (1 : ℝ) - (-p2) = 1 + p2 by ring]
        field_simp
        ring
      have hnum0 : (0 : ℝ) ≤ p1 - p2 + 2 * p1 * p2 := by
        nlinarith [mul_nonneg hs1 (by linarith : (0 : ℝ) ≤ 1 + p2),
          mul_nonneg (by linarith : (0 : ℝ) ≤ -p2) (by linarith : (0 : ℝ) ≤ 1 - p1)]
      have hnum : p1 - p2 + 2 * p1 * p2 ≤ |p1 - p2| := by
        have hsub : |p1 - p2| = p1 - p2 := abs_of_nonneg (by linarith)
        rw [hsub]
        nlinarith [mul_nonpos_of_nonneg_of_nonpos hs1 hs2]
      rw [e, abs_div, abs_of_nonneg hnum0, abs_of_pos hpos', hden]
      exact div_le_div_of_nonneg_right hnum (le_of_lt hpos)
    · -- p1 <= 0 <= p2 (mirror image)
      have h1' : -p1 < 1 := by rw [abs_of_nonpos hs1] at hp1; exact hp1
      have h2' : p2 < 1 := by rw [abs_of_nonneg hs2] at hp2; exact hp2
      have hpos' : (0 : ℝ) < (1 + p1) * (1 - p2) :=
        mul_pos (by linarith) (by linarith)
      have hden : (1 + p1) * (1 - p2) = (1 - |p1|) * (1 - |p2|) := by
        rw [abs_of_nonpos hs1, abs_of_nonneg hs2]; ring
      have e : p1 / (1 - |p1|) - p2 / (1 - |p2|)
          = -((p2 - p1 + 2 * p1 * p2) / ((1 + p1) * (1 - p2))) := by
        rw [abs_of_nonpos hs1, abs_of_nonneg hs2,
          show (1 : ℝ) - (-p1) = 1 + p1 by ring]
        field_simp
        ring
      have hnum0 : (0 : ℝ) ≤ p2 - p1 + 2 * p1 * p2 := by
        nlinarith [mul_nonneg hs2 (by linarith : (0 : ℝ) ≤ 1 + p1),
          mul_nonneg (by linarith : (0 : ℝ) ≤ -p1) (by linarith : (0 : ℝ) ≤ 1 - p2)]
      have hnum : p2 - p1 + 2 * p1 * p2 ≤ |p1 - p2| := by
        have hsub : |p1 - p2| = p2 - p1 := by
          rw [abs_of_nonpos (a := p1 - p2) (by linarith : p1 - p2 ≤ 0)]
          ring
        rw [hsub]
        nlinarith [mul_nonpos_of_nonneg_of_nonpos hs2 hs1]
      rw [e, abs_neg, abs_div, abs_of_nonneg hnum0, abs_of_pos hpos', hden]
      exact div_le_div_of_nonneg_right hnum (le_of_lt hpos)
    · -- both <= 0
      have h1' : -p1 < 1 := by rw [abs_of_nonpos hs1] at hp1; exact hp1
      have h2' : -p2 < 1 := by rw [abs_of_nonpos hs2] at hp2; exact hp2
      have hpos' : (0 : ℝ) < (1 + p1) * (1 + p2) :=
        mul_pos (by linarith) (by linarith)
      have hden : (1 + p1) * (1 + p2) = (1 - |p1|) * (1 - |p2|) := by
        rw [abs_of_nonpos hs1, abs_of_nonpos hs2]; ring
      have e : p1 / (1 - |p1|) - p2 / (1 - |p2|) = (p1 - p2) / ((1 + p1) * (1 + p2)) := by
        rw [abs_of_nonpos hs1, abs_of_nonpos hs2,
          show (1 : ℝ) - (-p1) = 1 + p1 by ring, show (1 : ℝ) - (-p2) = 1 + p2 by ring]
        field_simp
        ring
      rw [e, abs_div, abs_of_pos hpos', hden]
  calc |p1 / (1 - |p1|) - p2 / (1 - |p2|)|
      ≤ |p1 - p2| / ((1 - |p1|) * (1 - |p2|)) := hgen
    _ ≤ |p1 - p2| / (1 - p0) ^ 2 := div_le_div_of_nonneg_left (abs_nonneg _) (by positivity) hd

#print axioms tau_principal_singular
#print axioms transport_char_poly
#print axioms transport_speed_unique
#print axioms characteristic_charge
#print axioms characteristic_velocity
#print axioms p_form
#print axioms slope_lipschitz

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
