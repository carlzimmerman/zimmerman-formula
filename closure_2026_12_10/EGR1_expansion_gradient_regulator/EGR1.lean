import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
import Mathlib.Analysis.Complex.Basic

/-!
# EGR1 — a gradient term in the clock's expansion as a regulator

Lane EGR1, criteria `FROZEN_CRITERIA.md` section 2 (E1-E10).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

Imports Mathlib modules only (no record file, never ChainCert, never bare Mathlib).

* `G K m W2 Nb l2 c k = -(Neff) * J / A` is the rate function sigma^2 of the frozen-coefficient mode system,
  with `Neff = Nb - l2 k^2 + c k^4`, `J = k^2 (W2 - K)/W2 - m`, `A = m/K + k^2/W2` (W2 stands for W''(P)).
* E1 derives `sigma^2 A dth = -Neff J dth` from the six linear relations of the criteria (any field with
  i^2 = -1). E2, E10 are algebra on the two-variable mode system. E3-E8 are real analysis of G.
* Limits: these theorems do not derive the mode system from the action; that rests on the numbers lane's
  sympy step (N1). Linear, frozen coefficients, static uniform background.
-/

namespace EGR1

/-- Effective charge coefficient with the regulator: Nb - l2 k^2 + c k^4. -/
noncomputable def Neff (Nb l2 c k : ℝ) : ℝ := Nb - l2 * k ^ 2 + c * k ^ 4
/-- Jeans factor: k^2 (W2 - K)/W2 - m. -/
noncomputable def Jf (K m W2 k : ℝ) : ℝ := k ^ 2 * (W2 - K) / W2 - m
/-- Inertia factor: m/K + k^2/W2. -/
noncomputable def Af (K m W2 k : ℝ) : ℝ := m / K + k ^ 2 / W2
/-- Rate function sigma^2 = -(Neff) J / A (as given by E1; not a conclusion). -/
noncomputable def G (K m W2 Nb l2 c k : ℝ) : ℝ :=
  -(Neff Nb l2 c k) * (Jf K m W2 k) / (Af K m W2 k)

/-- E9: if f (theta_xxx at fixed time) vanishes everywhere, the added term of the charge law d^3(c f), the
energy -(c/2) f^2 and the first variation -c f eta vanish everywhere (c any function, e.g. c(P)). -/
theorem regulator_inert_on_uniform_expansion (c f : ℝ → ℝ) (hf : ∀ x, f x = 0) :
    (∀ x, iteratedDeriv 3 (fun y => c y * f y) x = 0) ∧
    (∀ x, -(c x) / 2 * (f x) ^ 2 = 0) ∧
    (∀ x η : ℝ, -(c x) * f x * η = 0) := by
  have h0 : (fun y => c y * f y) = fun _ => (0 : ℝ) := by
    funext y; rw [hf y, mul_zero]
  refine ⟨fun x => ?_, fun x => ?_, fun x η => ?_⟩
  · rw [h0, iteratedDeriv_const]; simp
  · rw [hf x]; simp
  · rw [hf x]; simp

/-- E10: for th' = -a n, n' = b th (a stands for J/(A k^2), b for k^2 Neff), a n^2 + b th^2 is constant. -/
theorem mode_energy_conserved (th n : ℝ → ℝ) (a b : ℝ)
    (hth : ∀ t, HasDerivAt th (-a * n t) t) (hn : ∀ t, HasDerivAt n (b * th t) t) :
    ∀ t, a * (n t) ^ 2 + b * (th t) ^ 2 = a * (n 0) ^ 2 + b * (th 0) ^ 2 := by
  have hE : ∀ t, HasDerivAt (fun s => a * (n s) ^ 2 + b * (th s) ^ 2) 0 t := by
    intro t
    have hfun : (fun s => a * (n s) ^ 2 + b * (th s) ^ 2)
        = fun s => a * (n s * n s) + b * (th s * th s) := by funext s; ring
    rw [hfun]
    exact ((((hn t).mul (hn t)).const_mul a).add (((hth t).mul (hth t)).const_mul b)).congr_deriv
      (by ring)
  intro t
  exact is_const_of_deriv_eq_zero (fun s => (hE s).differentiableAt)
    (fun s => (hE s).deriv) t 0

/-- E10 (bound): if a > 0 and b > 0 then th^2 <= (conserved energy)/b at all times. -/
theorem mode_bounded_of_positive (th n : ℝ → ℝ) (a b : ℝ)
    (hth : ∀ t, HasDerivAt th (-a * n t) t) (hn : ∀ t, HasDerivAt n (b * th t) t)
    (ha : 0 < a) (hb : 0 < b) :
    ∀ t, (th t) ^ 2 ≤ (a * (n 0) ^ 2 + b * (th 0) ^ 2) / b := by
  intro t
  rw [le_div_iff₀ hb, ← mode_energy_conserved th n a b hth hn t]
  have : 0 ≤ a * (n t) ^ 2 := by positivity
  linarith

/-- E10 instantiated: a = J/(A k^2), b = k^2 Neff. -/
theorem mode_energy_conserved_modes (th n : ℝ → ℝ) (K m W2 Nb l2 c k : ℝ)
    (hth : ∀ t, HasDerivAt th (-(Jf K m W2 k / (Af K m W2 k * k ^ 2)) * n t) t)
    (hn : ∀ t, HasDerivAt n (k ^ 2 * Neff Nb l2 c k * th t) t) :
    ∀ t, Jf K m W2 k / (Af K m W2 k * k ^ 2) * (n t) ^ 2 + k ^ 2 * Neff Nb l2 c k * (th t) ^ 2
      = Jf K m W2 k / (Af K m W2 k * k ^ 2) * (n 0) ^ 2 + k ^ 2 * Neff Nb l2 c k * (th 0) ^ 2 :=
  mode_energy_conserved th n _ _ hth hn

/-- E1: from dS = sigma dth + dPhi, drho = -(m/K) dS, i k dS = W2 dP, dN = drho + i k dP,
-k^2 dPhi = K dN, sigma dN = k^2 Neff dth (K, W2, k nonzero, i^2 = -1) follows
sigma^2 A dth = -Neff J dth. -/
theorem dispersion_from_linear_relations {F : Type*} [Field F] (i : F) (hi : i * i = -1)
    (K m W2 Nb l2 c k σ dth dS dPhi drho dP dN : F)
    (hK : K ≠ 0) (hW : W2 ≠ 0) (hk : k ≠ 0)
    (r1 : dS = σ * dth + dPhi) (r2 : drho = -(m / K) * dS) (r3 : i * k * dS = W2 * dP)
    (r4 : dN = drho + i * k * dP) (r5 : -k ^ 2 * dPhi = K * dN)
    (r6 : σ * dN = k ^ 2 * (Nb - l2 * k ^ 2 + c * k ^ 4) * dth) :
    σ ^ 2 * (m / K + k ^ 2 / W2) * dth
      = -(Nb - l2 * k ^ 2 + c * k ^ 4) * (k ^ 2 * (W2 - K) / W2 - m) * dth := by
  have hP : dP = i * k * dS / W2 := by rw [eq_div_iff hW]; linear_combination -r3
  have hN : dN = -(m / K + k ^ 2 / W2) * dS := by
    rw [r4, r2, hP]; linear_combination (k ^ 2 * dS / W2) * hi
  -- k^2 dS - K A dS = sigma k^2 dth, i.e. J dS = sigma dth k^2
  have hS : (k ^ 2 * (W2 - K) / W2 - m) * dS = σ * k ^ 2 * dth := by
    have e1 : K * (m / K) = m := by field_simp
    have e2 : K * (k ^ 2 / W2) = k ^ 2 * K / W2 := by ring
    have : k ^ 2 * dS = σ * k ^ 2 * dth - K * dN := by linear_combination k ^ 2 * r1 - r5
    rw [hN] at this
    have e3 : (k ^ 2 * (W2 - K) / W2 - m) = k ^ 2 - K * (m / K) - K * (k ^ 2 / W2) := by
      rw [e1]; field_simp; ring
    rw [e3]; linear_combination this
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  apply mul_left_cancel₀ hk2
  -- sigma^2 A dth k^2 = sigma A (J dS) = -J sigma dN = -J k^2 Neff dth
  have hσN : σ * (m / K + k ^ 2 / W2) * dS = -(k ^ 2 * (Nb - l2 * k ^ 2 + c * k ^ 4) * dth) := by
    linear_combination σ * hN - r6
  linear_combination -(σ * (m / K + k ^ 2 / W2)) * hS
    + (k ^ 2 * (W2 - K) / W2 - m) * hσN

/-- E1 over the complex numbers with real parameters (i = Complex.I). -/
theorem dispersion_complex (K m W2 Nb l2 c k : ℝ) (σ dth dS dPhi drho dP dN : ℂ)
    (hK : K ≠ 0) (hW : W2 ≠ 0) (hk : k ≠ 0)
    (r1 : dS = σ * dth + dPhi) (r2 : drho = -((m : ℂ) / K) * dS)
    (r3 : Complex.I * k * dS = W2 * dP) (r4 : dN = drho + Complex.I * k * dP)
    (r5 : -(k : ℂ) ^ 2 * dPhi = K * dN)
    (r6 : σ * dN = (k : ℂ) ^ 2 * (Nb - l2 * (k : ℂ) ^ 2 + c * (k : ℂ) ^ 4) * dth) :
    σ ^ 2 * ((m : ℂ) / K + (k : ℂ) ^ 2 / W2) * dth
      = -((Nb : ℂ) - l2 * (k : ℂ) ^ 2 + c * (k : ℂ) ^ 4) * ((k : ℂ) ^ 2 * (W2 - K) / W2 - m) * dth :=
  dispersion_from_linear_relations Complex.I Complex.I_mul_I (K : ℂ) m W2 Nb l2 c k σ dth dS dPhi
    drho dP dN (by exact_mod_cast hK) (by exact_mod_cast hW) (by exact_mod_cast hk) r1 r2 r3 r4 r5 r6

/-- E2: where G > 0, J != 0, A != 0, k != 0, the pair th = exp(g t), n = -(A k^2 g/J) exp(g t), g = sqrt G,
solves th' = -(J/(A k^2)) n and n' = k^2 Neff th. -/
theorem mode_pair_grows (K m W2 Nb l2 c k : ℝ) (hG : 0 < G K m W2 Nb l2 c k)
    (hJ : Jf K m W2 k ≠ 0) (hA : Af K m W2 k ≠ 0) (hk : k ≠ 0) (t : ℝ) :
    let g := Real.sqrt (G K m W2 Nb l2 c k)
    let th : ℝ → ℝ := fun s => Real.exp (g * s)
    let n : ℝ → ℝ := fun s =>
      -(Af K m W2 k * k ^ 2 * g / Jf K m W2 k) * Real.exp (g * s)
    HasDerivAt th (-(Jf K m W2 k / (Af K m W2 k * k ^ 2)) * n t) t ∧
    HasDerivAt n (k ^ 2 * Neff Nb l2 c k * th t) t := by
  intro g th n
  have hgg : g * g = G K m W2 Nb l2 c k := Real.mul_self_sqrt hG.le
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hE : HasDerivAt (fun s => Real.exp (g * s)) (Real.exp (g * t) * g) t := by
    have := ((hasDerivAt_id t).const_mul g).exp
    simpa using this
  have hG' : G K m W2 Nb l2 c k * Af K m W2 k = -(Neff Nb l2 c k) * Jf K m W2 k := by
    unfold G; field_simp
  constructor
  · refine hE.congr_deriv ?_
    simp only [n]; field_simp
  · refine (hE.const_mul (-(Af K m W2 k * k ^ 2 * g / Jf K m W2 k))).congr_deriv ?_
    have : -(Af K m W2 k * k ^ 2 * g / Jf K m W2 k) * (Real.exp (g * t) * g)
        = -(k ^ 2 * (g * g * Af K m W2 k) / Jf K m W2 k) * Real.exp (g * t) := by ring
    rw [this, hgg, hG']; field_simp; ring


/-- E7 in the variable x = k^2 (core inequality). -/
theorem law_keyed_core (K m lam Nb l2 D Dmax x : ℝ) (hK : 0 < K) (hm : 0 < m) (hlam : 0 < lam)
    (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (hD : 0 ≤ D) (hDm : D ≤ Dmax) (hx : 0 ≤ x) :
    -(Nb - l2 * x + lam * D * x ^ 2) * (x * D / (K + D) - m) / (m / K + x / (K + D))
      ≤ max (l2 ^ 2 / (4 * lam)) (K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2) := by
  set W := K + D with hWdef
  have hW : 0 < W := by linarith
  set u := x / W with hu
  set v := m / K with hv
  have hu0 : 0 ≤ u := div_nonneg hx hW.le
  have hv0 : 0 < v := div_pos hm hK
  have hKv : K * v = m := by rw [hv]; field_simp
  have hWu : W * u = x := by rw [hu]; field_simp
  have hJ : x * D / W - m = u * D - m := by rw [hu]; ring
  rw [hJ]
  set N := Nb - l2 * x + lam * D * x ^ 2 with hN
  set J := u * D - m with hJdef
  set A := v + u with hA
  have hA0 : 0 < A := by rw [hA]; linarith
  set B := max (l2 ^ 2 / (4 * lam)) (K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2) with hB
  have hB1 : l2 ^ 2 / (4 * lam) ≤ B := le_max_left _ _
  have hB2 : K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2 ≤ B := le_max_right _ _
  have hB10 : 0 ≤ l2 ^ 2 / (4 * lam) := by positivity
  have hB0 : 0 ≤ B := le_trans hB10 hB1
  have hBA : 0 ≤ B * A := mul_nonneg hB0 hA0.le
  rw [div_le_iff₀ hA0]
  clear_value W u v N J A B
  rcases le_or_gt 0 J with hJ0 | hJ0
  · rcases le_or_gt 0 N with hN0 | hN0
    · nlinarith [mul_nonneg hN0 hJ0]
    · -- law on, short waves
      have hDpos : 0 < D := by
        rcases eq_or_lt_of_le hD with h | h
        · exfalso; rw [hJdef, ← h] at hJ0; linarith
        · exact h
      have hNbound : -N ≤ l2 ^ 2 / (4 * lam * D) := by
        rw [le_div_iff₀ (by positivity), hN]
        nlinarith [sq_nonneg (2 * lam * D * x - l2), mul_nonneg (mul_nonneg hlam.le hD) hNb]
      have hJA : J ≤ D * A := by
        rw [hJdef, hA]; nlinarith [mul_pos hDpos hv0]
      calc -N * J ≤ (l2 ^ 2 / (4 * lam * D)) * (D * A) :=
            mul_le_mul hNbound hJA hJ0 (by positivity)
        _ = l2 ^ 2 / (4 * lam) * A := by field_simp
        _ ≤ B * A := mul_le_mul_of_nonneg_right hB1 hA0.le
  · rcases le_or_gt N 0 with hN0 | hN0
    · nlinarith [mul_nonneg (neg_nonneg.mpr hN0) (neg_nonneg.mpr hJ0.le)]
    · have hmJ : -J ≤ m := by rw [hJdef]; linarith [mul_nonneg hu0 hD]
      have hJp : 0 ≤ -J := by linarith
      have hNle : N ≤ Nb + lam * D * x ^ 2 := by rw [hN]; linarith [mul_nonneg hl2 hx]
      have hKA : m ≤ K * A := by rw [hA, mul_add, hKv]; linarith [mul_nonneg hK.le hu0]
      have hWA : x ≤ W * A := by rw [hA, mul_add, hWu]; linarith [mul_pos hW hv0]
      have hDx : D * x ≤ m * W := by
        have : u * D < m := by rw [hJdef] at hJ0; linarith
        have h2 := mul_le_mul_of_nonneg_left this.le hW.le
        calc D * x = W * (u * D) := by rw [← hWu]; ring
          _ ≤ W * m := h2
          _ = m * W := by ring
      have hWle : W ≤ K + Dmax := by rw [hWdef]; linarith
      have t1 : Nb * (-J) ≤ K * Nb * A :=
        calc Nb * (-J) ≤ Nb * m := mul_le_mul_of_nonneg_left hmJ hNb
          _ ≤ Nb * (K * A) := mul_le_mul_of_nonneg_left hKA hNb
          _ = K * Nb * A := by ring
      have t2 : x * (-J) ≤ (W * A) * m := mul_le_mul hWA hmJ hJp (by positivity)
      have t3 : lam * D * x ^ 2 * (-J) ≤ lam * (D * x) * W * A * m := by
        have h := mul_le_mul_of_nonneg_left t2 (mul_nonneg (mul_nonneg hlam.le hD) hx)
        calc lam * D * x ^ 2 * (-J) = lam * D * x * (x * (-J)) := by ring
          _ ≤ lam * D * x * ((W * A) * m) := h
          _ = lam * (D * x) * W * A * m := by ring
      have t4 : lam * (D * x) * W * A * m ≤ lam * (m * W) * W * A * m := by
        have h1 : 0 ≤ lam * W * A * m := by positivity
        have h := mul_le_mul_of_nonneg_left hDx h1
        calc lam * (D * x) * W * A * m = lam * W * A * m * (D * x) := by ring
          _ ≤ lam * W * A * m * (m * W) := h
          _ = lam * (m * W) * W * A * m := by ring
      have t5 : lam * (m * W) * W * A * m ≤ lam * m ^ 2 * (K + Dmax) ^ 2 * A := by
        have hW2 : W ^ 2 ≤ (K + Dmax) ^ 2 := pow_le_pow_left₀ hW.le hWle 2
        have h1 : 0 ≤ lam * m ^ 2 * A := by positivity
        have h := mul_le_mul_of_nonneg_left hW2 h1
        calc lam * (m * W) * W * A * m = lam * m ^ 2 * A * W ^ 2 := by ring
          _ ≤ lam * m ^ 2 * A * (K + Dmax) ^ 2 := h
          _ = lam * m ^ 2 * (K + Dmax) ^ 2 * A := by ring
      calc -N * J = N * (-J) := by ring
        _ ≤ (Nb + lam * D * x ^ 2) * (-J) := mul_le_mul_of_nonneg_right hNle hJp
        _ = Nb * (-J) + lam * D * x ^ 2 * (-J) := by ring
        _ ≤ K * Nb * A + lam * m ^ 2 * (K + Dmax) ^ 2 * A := by linarith
        _ = (K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2) * A := by ring
        _ ≤ B * A := mul_le_mul_of_nonneg_right hB2 hA0.le

/-- G at W2 = K + D and c = lam * D, rewritten in x = k^2. -/
theorem G_law_keyed_eq (K m Nb l2 lam D k : ℝ) :
    G K m (K + D) Nb l2 (lam * D) k
      = -(Nb - l2 * k ^ 2 + lam * D * (k ^ 2) ^ 2) * (k ^ 2 * D / (K + D) - m)
          / (m / K + k ^ 2 / (K + D)) := by
  unfold G Neff Jf Af; ring

/-- E7: the law-keyed coefficient c = lam (W2 - K) bounds G uniformly in k and in D in [0, Dmax]. -/
theorem law_keyed_bounded_uniform (K m lam Nb l2 Dmax : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hlam : 0 < lam) (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (_hDmax : 0 ≤ Dmax) :
    ∀ D, 0 ≤ D → D ≤ Dmax → ∀ k,
      G K m (K + D) Nb l2 (lam * D) k
        ≤ max (l2 ^ 2 / (4 * lam)) (K * Nb + lam * m ^ 2 * (K + Dmax) ^ 2) := by
  intro D hD hDm k
  rw [G_law_keyed_eq]
  exact law_keyed_core K m lam Nb l2 D Dmax (k ^ 2) hK hm hlam hNb hl2 hD hDm (sq_nonneg k)

/-- E3: a constant positive coefficient bounds G where the law is on (W2 > K). -/
theorem reg_bounded_law_on (K m W2 Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hNb : 0 ≤ Nb) (hl2 : 0 ≤ l2) (hc : 0 < c) :
    ∃ B, ∀ k, G K m W2 Nb l2 c k ≤ B := by
  have hD : 0 < W2 - K := by linarith
  refine ⟨max (l2 ^ 2 / (4 * (c / (W2 - K)))) (K * Nb + c / (W2 - K) * m ^ 2 * W2 ^ 2),
    fun k => ?_⟩
  have h := law_keyed_bounded_uniform K m (c / (W2 - K)) Nb l2 (W2 - K) hK hm (div_pos hc hD)
    hNb hl2 hD.le (W2 - K) hD.le le_rfl k
  have e1 : K + (W2 - K) = W2 := by ring
  have e2 : c / (W2 - K) * (W2 - K) = c := by field_simp
  rw [e1, e2] at h
  exact h


/-! ## E4 - E6: unbounded rates -/

/-- G in the variable x = k^2 (any k). -/
theorem G_eq_x (K m W2 Nb l2 c k : ℝ) :
    G K m W2 Nb l2 c k
      = -(Nb - l2 * k ^ 2 + c * (k ^ 2) ^ 2) * (k ^ 2 * (W2 - K) / W2 - m)
          / (m / K + k ^ 2 / W2) := by
  unfold G Neff Jf Af; ring

/-- Law off (W2 = K), c > 0, in x = k^2: for every M some x > 0 has M below the rate. -/
theorem law_off_core (K m Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hc : 0 < c) (M : ℝ) :
    ∃ x, 0 ≤ x ∧ M < -(Nb - l2 * x + c * x ^ 2) * (x * (K - K) / K - m) / (m / K + x / K) := by
  set T := 2 * (|M| + 1) / (m * K) with hT
  have hT0 : 0 < T := by positivity
  set x := max (max 1 m) ((|l2| + |Nb| + T) / c) with hx
  have hx1 : 1 ≤ x := le_trans (le_max_left _ _) (le_max_left _ _)
  have hxm : m ≤ x := le_trans (le_max_right _ _) (le_max_left _ _)
  have hxc : (|l2| + |Nb| + T) / c ≤ x := le_max_right _ _
  have hcx : |l2| + |Nb| + T ≤ c * x := by rw [div_le_iff₀ hc] at hxc; linarith
  have hx0 : 0 < x := by linarith
  clear_value x
  refine ⟨x, hx0.le, ?_⟩
  have hN : T * x ≤ Nb - l2 * x + c * x ^ 2 := by
    have h1 := mul_le_mul_of_nonneg_right hcx hx0.le
    have h2 : l2 * x ≤ |l2| * x := mul_le_mul_of_nonneg_right (le_abs_self l2) hx0.le
    have h3 : |Nb| ≤ |Nb| * x := le_mul_of_one_le_right (abs_nonneg Nb) hx1
    have h4 : -Nb ≤ |Nb| := neg_le_abs Nb
    nlinarith
  have hA0 : 0 < m / K + x / K := by positivity
  have hE : -(Nb - l2 * x + c * x ^ 2) * (x * (K - K) / K - m) / (m / K + x / K)
      = (Nb - l2 * x + c * x ^ 2) * m * K / (m + x) := by
    field_simp; ring
  rw [hE, lt_div_iff₀ (by linarith)]
  have hTm : T * x * m * K = 2 * (|M| + 1) * x := by rw [hT]; field_simp
  have hNm : T * x * m * K ≤ (Nb - l2 * x + c * x ^ 2) * m * K := by
    have := mul_le_mul_of_nonneg_right hN (mul_pos hm hK).le
    linarith [this]
  have hMa : M * (m + x) ≤ |M| * (2 * x) := by
    have h1 : M * (m + x) ≤ |M| * (m + x) :=
      mul_le_mul_of_nonneg_right (le_abs_self M) (by linarith)
    have h2 : |M| * (m + x) ≤ |M| * (2 * x) :=
      mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg M)
    linarith
  nlinarith

/-- E4: a constant positive coefficient leaves the rate unbounded where the law is off (W2 = K). -/
theorem reg_unbounded_law_off (K m Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hc : 0 < c) :
    ∀ M, ∃ k, M < G K m K Nb l2 c k := by
  intro M
  obtain ⟨x, hx, h⟩ := law_off_core K m Nb l2 c hK hm hc M
  refine ⟨Real.sqrt x, ?_⟩
  rw [G_eq_x, Real.sq_sqrt hx]
  exact h

/-- Law on (W2 > K), in x = k^2: if -(Neff) ≥ beta x at a large enough x, the rate exceeds M. -/
theorem law_on_core (K m W2 Nb l2 c beta M x : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hb : 0 < beta) (hN : beta * x ≤ -(Nb - l2 * x + c * x ^ 2))
    (hx1 : m * W2 / K ≤ x) (hx2 : 2 * m * W2 / (W2 - K) ≤ x)
    (hx3 : 4 * (|M| + 1) / (beta * (W2 - K)) ≤ x) :
    M < -(Nb - l2 * x + c * x ^ 2) * (x * (W2 - K) / W2 - m) / (m / K + x / W2) := by
  have hW0 : 0 < W2 := by linarith
  have hD : 0 < W2 - K := by linarith
  have hx0 : 0 < x := lt_of_lt_of_le (by positivity) hx1
  have e1 : m * W2 ≤ K * x := by rw [div_le_iff₀ hK] at hx1; linarith
  have e2 : 2 * m * W2 ≤ x * (W2 - K) := by rw [div_le_iff₀ hD] at hx2; linarith
  have e3 : 4 * (|M| + 1) ≤ x * (beta * (W2 - K)) := by
    rw [div_le_iff₀ (mul_pos hb hD)] at hx3; linarith
  have hE : -(Nb - l2 * x + c * x ^ 2) * (x * (W2 - K) / W2 - m) / (m / K + x / W2)
      = (-(Nb - l2 * x + c * x ^ 2)) * (x * (W2 - K) - m * W2) * K / (m * W2 + K * x) := by
    field_simp
  have hden : 0 < m * W2 + K * x := by positivity
  rw [hE, lt_div_iff₀ hden]
  set P := -(Nb - l2 * x + c * x ^ 2) with hP
  set Q := x * (W2 - K) with hQ
  clear_value P Q
  -- M (m W2 + K x) <= |M| 2 K x ;  P (Q - m W2) K >= beta x (Q/2) K
  have hQ2 : Q / 2 ≤ Q - m * W2 := by linarith
  have hQ0 : 0 ≤ Q / 2 := by linarith [mul_pos hm hW0]
  have hlhs : M * (m * W2 + K * x) ≤ |M| * (2 * (K * x)) := by
    have h1 : M * (m * W2 + K * x) ≤ |M| * (m * W2 + K * x) :=
      mul_le_mul_of_nonneg_right (le_abs_self M) hden.le
    have h2 : |M| * (m * W2 + K * x) ≤ |M| * (2 * (K * x)) :=
      mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg M)
    linarith
  have hrhs : beta * x * (Q / 2) * K ≤ P * (Q - m * W2) * K := by
    have h1 : beta * x * (Q / 2) ≤ P * (Q - m * W2) :=
      mul_le_mul hN hQ2 hQ0 (le_trans (by positivity) hN)
    exact mul_le_mul_of_nonneg_right h1 hK.le
  have hkey : |M| * (2 * (K * x)) < beta * x * (Q / 2) * K := by
    have h3 : beta * x * (Q / 2) * K = (x * (beta * (W2 - K))) * (K * x) / 2 := by rw [hQ]; ring
    rw [h3]
    have hKx : 0 < K * x := mul_pos hK hx0
    nlinarith [abs_nonneg M]
  linarith

/-- -(Neff) ≥ x for large x when c < 0. -/
theorem neg_quad_lower (Nb l2 c x : ℝ) (hx1 : 1 ≤ x)
    (hcx : |l2| + |Nb| + 1 ≤ -c * x) : 1 * x ≤ -(Nb - l2 * x + c * x ^ 2) := by
  have hx0 : 0 ≤ x := by linarith
  have h1 := mul_le_mul_of_nonneg_right hcx hx0
  have h2 : -l2 * x ≤ |l2| * x := mul_le_mul_of_nonneg_right (neg_le_abs l2) hx0
  have h3 : |Nb| ≤ |Nb| * x := le_mul_of_one_le_right (abs_nonneg Nb) hx1
  have h4 : Nb ≤ |Nb| := le_abs_self Nb
  nlinarith

/-- E5: a negative constant coefficient leaves the rate unbounded where the law is on. -/
theorem neg_reg_unbounded_law_on (K m W2 Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hc : c < 0) : ∀ M, ∃ k, M < G K m W2 Nb l2 c k := by
  intro M
  have hD : 0 < W2 - K := by linarith
  set x := max (max (max 1 ((|l2| + |Nb| + 1) / -c)) (m * W2 / K))
    (max (2 * m * W2 / (W2 - K)) (4 * (|M| + 1) / (1 * (W2 - K)))) with hx
  have hx1 : 1 ≤ x := by simp [hx]
  have hxc : (|l2| + |Nb| + 1) / -c ≤ x := by simp [hx]
  have hxa : m * W2 / K ≤ x := by simp [hx]
  have hxb : 2 * m * W2 / (W2 - K) ≤ x := by simp [hx]
  have hxd : 4 * (|M| + 1) / (1 * (W2 - K)) ≤ x := by simp [hx]
  clear_value x
  have hcx : |l2| + |Nb| + 1 ≤ -c * x := by
    rw [div_le_iff₀ (by linarith)] at hxc; linarith
  refine ⟨Real.sqrt x, ?_⟩
  rw [G_eq_x, Real.sq_sqrt (by linarith)]
  exact law_on_core K m W2 Nb l2 c 1 M x hK hm hW one_pos
    (neg_quad_lower Nb l2 c x hx1 hcx) hxa hxb hxd

/-- With c = 0 and l2 > 0 the rate is unbounded where the law is on (the unregulated band). -/
theorem zero_reg_unbounded_law_on (K m W2 Nb l2 : ℝ) (hK : 0 < K) (hm : 0 < m) (hW : K < W2)
    (hl2 : 0 < l2) : ∀ M, ∃ k, M < G K m W2 Nb l2 0 k := by
  intro M
  have hD : 0 < W2 - K := by linarith
  set x := max (max (2 * |Nb| / l2) (m * W2 / K))
    (max (2 * m * W2 / (W2 - K)) (4 * (|M| + 1) / (l2 / 2 * (W2 - K)))) with hx
  have hxn : 2 * |Nb| / l2 ≤ x := by simp [hx]
  have hxa : m * W2 / K ≤ x := by simp [hx]
  have hxb : 2 * m * W2 / (W2 - K) ≤ x := by simp [hx]
  have hxd : 4 * (|M| + 1) / (l2 / 2 * (W2 - K)) ≤ x := by simp [hx]
  clear_value x
  have hx0 : 0 ≤ x := le_trans (div_nonneg (mul_nonneg hm.le (by linarith)) hK.le) hxa
  have hN : l2 / 2 * x ≤ -(Nb - l2 * x + 0 * x ^ 2) := by
    rw [div_le_iff₀ hl2] at hxn
    have := le_abs_self Nb
    nlinarith
  refine ⟨Real.sqrt x, ?_⟩
  rw [G_eq_x, Real.sq_sqrt hx0]
  exact law_on_core K m W2 Nb l2 0 (l2 / 2) M x hK hm hW (by positivity) hN hxa hxb hxd

/-- E6: no sign of a constant coefficient works: c > 0 fails where the law is off, c < 0 and
c = 0 fail where the law is on. -/
theorem no_coefficient_sign_works (K m Nb l2 c : ℝ) (hK : 0 < K) (hm : 0 < m) (hl2 : 0 < l2) :
    (0 < c → ∀ M, ∃ k, M < G K m K Nb l2 c k) ∧
    (c < 0 → ∀ W2, K < W2 → ∀ M, ∃ k, M < G K m W2 Nb l2 c k) ∧
    (c = 0 → ∀ W2, K < W2 → ∀ M, ∃ k, M < G K m W2 Nb l2 c k) := by
  refine ⟨fun hc => reg_unbounded_law_off K m Nb l2 c hK hm hc,
    fun hc W2 hW => neg_reg_unbounded_law_on K m W2 Nb l2 c hK hm hW hc,
    fun hc W2 hW => ?_⟩
  subst hc
  exact zero_reg_unbounded_law_on K m W2 Nb l2 hK hm hW hl2


/-! ## E8: a coefficient quadratic in D loses the bound -/

/-- E8: with c = lam D^2 (a coefficient smooth in the law's field at rest) the rate is unbounded
as D -> 0+: for every M there are D in (0, Dmax] and k with M < G. -/
theorem quadratic_keyed_unbounded (K m lam l2 Nb Dmax : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hlam : 0 < lam) (hl2 : 0 < l2) (hNb : 0 ≤ Nb) (hDmax : 0 < Dmax) :
    ∀ M, ∃ D k, 0 < D ∧ D ≤ Dmax ∧ M < G K m (K + D) Nb l2 (lam * D ^ 2) k := by
  intro M
  set D := min (min (min Dmax K) 1)
    (min (l2 / (8 * lam * m * K)) (min (l2 ^ 2 / (8 * lam * (Nb + 1)))
      (l2 ^ 2 / (32 * lam * (|M| + 1))))) with hDdef
  have hD0 : 0 < D := by
    rw [hDdef]
    have h1 : 0 < l2 / (8 * lam * m * K) := by positivity
    have h2 : 0 < l2 ^ 2 / (8 * lam * (Nb + 1)) := by positivity
    have h3 : 0 < l2 ^ 2 / (32 * lam * (|M| + 1)) := by positivity
    simp only [lt_min_iff]
    exact ⟨⟨⟨hDmax, hK⟩, one_pos⟩, h1, h2, h3⟩
  have hDDm : D ≤ Dmax := by simp [hDdef]
  have hDK : D ≤ K := by simp [hDdef]
  have hD1 : D ≤ 1 := by simp [hDdef]
  have hDa : D ≤ l2 / (8 * lam * m * K) := by simp [hDdef]
  have hDb : D ≤ l2 ^ 2 / (8 * lam * (Nb + 1)) := by simp [hDdef]
  have hDc : D ≤ l2 ^ 2 / (32 * lam * (|M| + 1)) := by simp [hDdef]
  clear_value D
  have ha : 8 * lam * m * K * D ≤ l2 := by
    rw [le_div_iff₀ (by positivity)] at hDa; linarith
  have hb : 8 * lam * (Nb + 1) * D ≤ l2 ^ 2 := by
    rw [le_div_iff₀ (by positivity)] at hDb; linarith
  have hc : 32 * lam * (|M| + 1) * D ≤ l2 ^ 2 := by
    rw [le_div_iff₀ (by positivity)] at hDc; linarith
  set x := l2 / (2 * lam * D ^ 2) with hxdef
  have hx0 : 0 < x := by positivity
  clear_value x
  refine ⟨D, Real.sqrt x, hD0, hDDm, ?_⟩
  rw [G_eq_x, Real.sq_sqrt hx0.le]
  set W := K + D with hWdef
  have hW0 : 0 < W := by linarith
  have hWK : W ≤ 2 * K := by linarith
  have hxD : x * D = l2 / (2 * lam * D) := by rw [hxdef]; field_simp
  have hNid : Nb - l2 * x + lam * D ^ 2 * x ^ 2 = Nb - l2 ^ 2 / (4 * lam * D ^ 2) := by
    rw [hxdef]; field_simp; ring
  have hE : -(Nb - l2 * x + lam * D ^ 2 * x ^ 2) * (x * (W - K) / W - m) / (m / K + x / W)
      = (-(Nb - l2 * x + lam * D ^ 2 * x ^ 2)) * (x * D - m * W) * K / (m * W + K * x) := by
    have : W - K = D := by rw [hWdef]; ring
    rw [this]; field_simp
  rw [hE]
  -- F1: -(N) >= l2^2 / (8 lam D^2)
  have hF1 : l2 ^ 2 / (8 * lam * D ^ 2) ≤ -(Nb - l2 * x + lam * D ^ 2 * x ^ 2) := by
    rw [hNid]
    have hDD : D ^ 2 ≤ D := by nlinarith
    have h8 : Nb * (8 * lam * D ^ 2) ≤ l2 ^ 2 := by
      have := mul_le_mul_of_nonneg_left hDD (mul_nonneg hNb (by positivity : (0:ℝ) ≤ 8 * lam))
      nlinarith [mul_pos hlam hD0]
    have e : l2 ^ 2 / (4 * lam * D ^ 2) - l2 ^ 2 / (8 * lam * D ^ 2) = l2 ^ 2 / (8 * lam * D ^ 2) := by
      field_simp; ring
    have hNb' : Nb ≤ l2 ^ 2 / (8 * lam * D ^ 2) := by rw [le_div_iff₀ (by positivity)]; linarith
    linarith
  -- F2: 2 m W <= x D
  have hF2 : 2 * m * W ≤ x * D := by
    rw [hxD, le_div_iff₀ (by positivity)]
    have : 2 * m * W * (2 * lam * D) ≤ 2 * m * (2 * K) * (2 * lam * D) := by
      apply mul_le_mul_of_nonneg_right _ (by positivity)
      nlinarith
    nlinarith
  -- F3: x D <= K x
  have hF3 : x * D ≤ K * x := by nlinarith
  have hden : 0 < m * W + K * x := by positivity
  rw [lt_div_iff₀ hden]
  set P := -(Nb - l2 * x + lam * D ^ 2 * x ^ 2) with hP
  clear_value P
  have hlhs : M * (m * W + K * x) ≤ |M| * (2 * (K * x)) := by
    have h1 : M * (m * W + K * x) ≤ |M| * (m * W + K * x) :=
      mul_le_mul_of_nonneg_right (le_abs_self M) hden.le
    have h2 : |M| * (m * W + K * x) ≤ |M| * (2 * (K * x)) :=
      mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg M)
    linarith
  have hrhs : l2 ^ 2 / (8 * lam * D ^ 2) * (x * D / 2) * K ≤ P * (x * D - m * W) * K := by
    have h1 : l2 ^ 2 / (8 * lam * D ^ 2) * (x * D / 2) ≤ P * (x * D - m * W) :=
      mul_le_mul hF1 (by linarith) (by positivity) (le_trans (by positivity) hF1)
    exact mul_le_mul_of_nonneg_right h1 hK.le
  have hkey : |M| * (2 * (K * x)) < l2 ^ 2 / (8 * lam * D ^ 2) * (x * D / 2) * K := by
    have e : l2 ^ 2 / (8 * lam * D ^ 2) * (x * D / 2) * K
        = (K * x) * (l2 ^ 2 / (16 * lam * D)) := by field_simp; ring
    rw [e]
    have hKx : 0 < K * x := mul_pos hK hx0
    have h2 : 2 * |M| < l2 ^ 2 / (16 * lam * D) := by
      rw [lt_div_iff₀ (by positivity)]
      have hpos : 0 < 32 * lam * D := by positivity
      have e2 : 2 * |M| * (16 * lam * D) + 32 * lam * D = 32 * lam * (|M| + 1) * D := by ring
      linarith
    have h3 := mul_lt_mul_of_pos_left h2 hKx
    linarith
  linarith

end EGR1

#print axioms EGR1.regulator_inert_on_uniform_expansion
#print axioms EGR1.mode_energy_conserved
#print axioms EGR1.mode_bounded_of_positive
#print axioms EGR1.mode_energy_conserved_modes
#print axioms EGR1.dispersion_from_linear_relations
#print axioms EGR1.dispersion_complex
#print axioms EGR1.mode_pair_grows
#print axioms EGR1.law_keyed_core
#print axioms EGR1.G_law_keyed_eq
#print axioms EGR1.law_keyed_bounded_uniform
#print axioms EGR1.reg_bounded_law_on
#print axioms EGR1.G_eq_x
#print axioms EGR1.law_off_core
#print axioms EGR1.reg_unbounded_law_off
#print axioms EGR1.law_on_core
#print axioms EGR1.neg_quad_lower
#print axioms EGR1.neg_reg_unbounded_law_on
#print axioms EGR1.zero_reg_unbounded_law_on
#print axioms EGR1.no_coefficient_sign_works
#print axioms EGR1.quadratic_keyed_unbounded
