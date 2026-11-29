/-
FLH1 MUTATE twin (must FAIL to compile). Lane FLH1, folder closure_2026_11_28/FLH1_field_law_cold_part_not_gathering.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). Same theorems and proofs as FLH1.lean with one
thing made false in each; it certifies nothing and no number, label or verdict.
  L1a factor (Q + 1) -> (Q + 2).            L1b c_s^2 = (Q + 1)/Q.             L1c k_J^2 without the 1/2.
  L2a derivative term doubled.              L2b sign of P' S flipped.          L4a scaling by c^2 instead of c.
  L4b transport at P = 0 equals gamma.      M1 inequality direction reversed.  D1 sign of the -1 flipped.
  W1 gap log10(lower/upper) claimed negative.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace FLH1_MUTATE

theorem L1a_density (Q mu K : ℝ) (hK : K ≠ 0) :
    Q * (mu ^ 2 * (Q - 1) / K) - mu ^ 2 * (Q - 1) ^ 2 / (2 * K) = mu ^ 2 * (Q - 1) * (Q + 2) / (2 * K) := by
  field_simp
  ring

theorem L1b_sound_speed (Q mu K : ℝ) (hK : K ≠ 0) (hQ : Q ≠ 0) (hmu : mu ≠ 0) :
    (mu ^ 2 * (Q - 1) / K) / (Q * (mu ^ 2 / K)) = (Q + 1) / Q ∧
      (Q - 1) / Q = K * (mu ^ 2 * (Q - 1) / K) / (mu ^ 2 * Q) := by
  constructor <;> field_simp

theorem L1c_jeans (Q mu K : ℝ) (hK : K ≠ 0) (hQ : Q ≠ 0) (h1 : Q - 1 ≠ 0) :
    K * (mu ^ 2 * (Q - 1) * (Q + 1) / (2 * K)) / ((Q - 1) / Q) = mu ^ 2 * Q * (Q + 1) ∧
      mu ^ 2 * 1 * (1 + 1) / 2 = mu ^ 2 := by
  constructor
  · field_simp
  · ring

theorem L2a_clock_acceleration_is_gradient (tht thx Phi : ℝ → ℝ) (a b c x : ℝ) (h1 : HasDerivAt tht a x)
    (h2 : HasDerivAt thx b x) (h3 : HasDerivAt Phi c x) :
    HasDerivAt (fun y => tht y + thx y * thx y / 2 + Phi y) (a + 2 * thx x * b + c) x := by
  have h := (h1.add ((h2.mul h2).div_const 2)).add h3
  exact h.congr_deriv (by ring)

theorem L2b_phantom_beside_density (P S : ℝ → ℝ) (p s rho x : ℝ) (hP : HasDerivAt P p x) (hS : HasDerivAt S s x) :
    P x * s = deriv (fun y => P y * S y) x + p * S x ∧
      -rho * S x + P x * s = -(rho + p) * S x + deriv (fun y => P y * S y) x := by
  have h : deriv (fun y => P y * S y) x = p * S x + P x * s := (hP.mul hS).deriv
  constructor <;> rw [h] <;> ring

/-- the 3D frame equation, component i; dv j k = d_k v_j, dP i j = d_j P_i. -/
def E3 (i : Fin 3) (v : Fin 3 → ℝ) (dv : Fin 3 → Fin 3 → ℝ) (P Pt : Fin 3 → ℝ) (dP : Fin 3 → Fin 3 → ℝ) : ℝ :=
  -(Pt i + ∑ j, (dv j j * P i + v j * dP i j)) + ∑ j, P j * dv j i

theorem L4a_frame_equation_homogeneous (i : Fin 3) (v : Fin 3 → ℝ) (dv : Fin 3 → Fin 3 → ℝ) (P Pt : Fin 3 → ℝ)
    (dP : Fin 3 → Fin 3 → ℝ) (c : ℝ) :
    E3 i v dv (fun k => c * P k) (fun k => c * Pt k) (fun k l => c * dP k l) = c ^ 2 * E3 i v dv P Pt dP ∧
      E3 i v dv (fun _ => 0) (fun _ => 0) (fun _ _ => 0) = 0 := by
  constructor <;> simp only [E3, Fin.sum_univ_three] <;> ring

theorem L4b_gamma_terms_vanish (P Pt Px v g a Fp Fpt Fpx : ℝ) (h0 : P = 0) (ht : Pt = 0) (hx : Px = 0) :
    (Pt * (1 + g * Fp) + P * (g * Fpt)) + v * (Px * (1 + g * Fp) + P * (g * Fpx)) = g ∧
      Px - P * a = 0 ∧ (Px - P * a) ^ 5 = 0 := by
  subst h0 ht hx
  refine ⟨by ring, by ring, by ring⟩

theorem M1_cap (mu U f D : ℝ) (hmu : 0 ≤ mu) (hU : 0 < U) (hfD : 0 ≤ f * D) :
    mu ^ 2 * U ≤ f * D ↔ Real.sqrt (f * D / U) ≤ mu := by
  have hq : 0 ≤ f * D / U := div_nonneg hfD hU.le
  have hs := Real.sq_sqrt hq
  have hc : f * D / U * U = f * D := div_mul_cancel₀ _ hU.ne'
  constructor
  · intro h
    have h2 : mu ^ 2 ≤ f * D / U := by rw [le_div_iff₀ hU]; linarith
    calc mu = Real.sqrt (mu ^ 2) := (Real.sqrt_sq hmu).symm
      _ ≤ Real.sqrt (f * D / U) := Real.sqrt_le_sqrt h2
  · intro h
    have h2 : mu ^ 2 ≤ f * D / U := by nlinarith [Real.sqrt_nonneg (f * D / U)]
    nlinarith

theorem D1_demand (x : ℝ) (hx : 0 < x) :
    x ^ 2 * ((1 / x ^ 2 + Real.sqrt ((1 / x ^ 2) ^ 2 + 4 * (1 / x ^ 2))) / 2) - 1 = (Real.sqrt (1 + 4 * x ^ 2) + 1) / 2 := by
  have hx2 : 0 < x ^ 2 := by positivity
  have e : (1 / x ^ 2) ^ 2 + 4 * (1 / x ^ 2) = (1 + 4 * x ^ 2) / (x ^ 2) ^ 2 := by
    field_simp
  rw [e, Real.sqrt_div (by positivity), Real.sqrt_sq hx2.le]
  field_simp
  ring

theorem W1_window_empty (l u : ℝ) (hu : 0 < u) (h : u < l) :
    (¬ ∃ mu : ℝ, l ≤ mu ∧ mu ≤ u) ∧ Real.logb 10 (l / u) < 0 := by
  refine ⟨?_, ?_⟩
  · rintro ⟨m, h1, h2⟩
    linarith
  · exact Real.logb_pos (by norm_num) ((one_lt_div hu).mpr h)

end FLH1_MUTATE
