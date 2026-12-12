import SRA1_Defs

/-! # SRA1_Weak: block D (the weak-field identity with FPC1 A5's L_static, the remainder and its bound, the baryons,
the Euler-Lagrange link)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

/-- sqrt(q^2/a0^2) = |q|/a0. -/
lemma wk_sqrt {a0 : ℝ} (ha : 0 < a0) (q : ℝ) : Real.sqrt (q ^ 2 / a0 ^ 2) = |q| / a0 := by
  rw [show q ^ 2 / a0 ^ 2 = (|q| / a0) ^ 2 by rw [div_pow, sq_abs]]
  exact Real.sqrt_sq (by positivity)

/-- D3 (the identity behind J3, exact): with N = 1 + phi, B = 1 - phi (no slip imposed), q = phi',
lstar = r^2 [ FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) phi q + Rem ]. The density slot of A5's L_static is -Lam/K:
(A) carries the Lambda source that J3's L_static omits. -/
theorem lstar_weak {a0 K : ℝ} (ha : 0 < a0) (hK : K ≠ 0) (Lam mu r φ q : ℝ) (hφ : |φ| < 1) :
    lstar a0 Lam mu K r (1 + φ) q (1 - φ) (-q) =
      r ^ 2 * (FPC1A5.Ldens a0 K mu 0 Lam (-(Lam / K)) φ q + Rem a0 Lam mu K φ q) := by
  obtain ⟨h1, h2⟩ := abs_lt.mp hφ
  have hp : 1 + φ ≠ 0 := by linarith
  have hm : 1 - φ ≠ 0 := by linarith
  have hpm : 1 - φ ^ 2 ≠ 0 := by
    rw [show 1 - φ ^ 2 = (1 + φ) * (1 - φ) by ring]; exact mul_ne_zero hp hm
  have ha0 : a0 ≠ 0 := ha.ne'
  unfold lstar lgrav lmatstar Rem FPC1A5.Ldens FPC1A5.Lgrad FPC1A5.Fj legH
  rw [wk_sqrt ha q, show a0 * (1 + φ) * (1 - φ) = a0 * (1 - φ ^ 2) by ring]
  generalize Real.log (1 + |q| / (a0 * (1 - φ ^ 2))) = L1
  generalize Real.log (1 + |q| / a0) = L2
  field_simp
  ring

/-- D4: the remainder vanishes at phi = 0. -/
theorem Rem_phi_zero (a0 Lam mu K q : ℝ) : Rem a0 Lam mu K 0 q = 0 := by
  simp [Rem]

/-! ## The bound on the remainder -/

lemma wk_h_nonneg {u : ℝ} (hu : 0 ≤ u) : 0 ≤ legH u := by
  unfold legH
  have := Real.log_le_sub_one_of_pos (by linarith : 0 < 1 + u)
  linarith

/-- h(v) - h(u) lies in [0, (v - u) v] for 0 <= u <= v. -/
lemma wk_h_diff {u v : ℝ} (hu : 0 ≤ u) (huv : u ≤ v) :
    0 ≤ legH v - legH u ∧ legH v - legH u ≤ (v - u) * v := by
  have hu1 : 0 < 1 + u := by linarith
  have hv1 : 0 < 1 + v := by linarith
  have hA := Real.log_le_sub_one_of_pos (div_pos hv1 hu1)
  have hB := Real.log_le_sub_one_of_pos (div_pos hu1 hv1)
  rw [Real.log_div hv1.ne' hu1.ne'] at hA
  rw [Real.log_div hu1.ne' hv1.ne'] at hB
  have eA : (1 + v) / (1 + u) - 1 = (v - u) / (1 + u) := by field_simp; ring
  have eB : (1 + u) / (1 + v) - 1 = -((v - u) / (1 + v)) := by field_simp; ring
  rw [eA] at hA
  rw [eB] at hB
  have hA' : (v - u) / (1 + u) ≤ v - u := div_le_self (by linarith) (by linarith)
  have hB' : (v - u) - (v - u) / (1 + v) = (v - u) * v / (1 + v) := by field_simp; ring
  have hB'' : (v - u) * v / (1 + v) ≤ (v - u) * v :=
    div_le_self (mul_nonneg (by linarith) (by linarith)) (by linarith)
  unfold legH
  constructor <;> linarith

lemma wk_T1 {φ q : ℝ} (hφ : |φ| ≤ 1 / 2) : |q ^ 2 * φ / (1 - φ)| ≤ 2 * (|φ| * q ^ 2) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  have hp : 0 < 1 - φ := by linarith
  rw [abs_div, abs_mul, abs_of_nonneg (sq_nonneg q), abs_of_pos hp, div_le_iff₀ hp]
  nlinarith [mul_nonneg (mul_nonneg (sq_nonneg q) (abs_nonneg φ)) (by linarith : (0:ℝ) ≤ 1 - 2 * φ)]

lemma wk_T2 {φ Lam : ℝ} (hφ : |φ| ≤ 1 / 2) :
    |Lam * (2 * φ ^ 3 - φ ^ 4) / 2| ≤ 2 * (|φ| * (|Lam| * φ ^ 2)) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  have e : Lam * (2 * φ ^ 3 - φ ^ 4) / 2 = (Lam * φ ^ 2) * φ * ((2 - φ) / 2) := by ring
  rw [e, abs_mul, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg φ)]
  have h3 : |(2 - φ) / 2| ≤ 2 := by
    rw [abs_le]; constructor <;> linarith
  have h4 : 0 ≤ |Lam| * φ ^ 2 * |φ| := by positivity
  calc |Lam| * φ ^ 2 * |φ| * |(2 - φ) / 2| ≤ |Lam| * φ ^ 2 * |φ| * 2 := mul_le_mul_of_nonneg_left h3 h4
    _ = 2 * (|φ| * (|Lam| * φ ^ 2)) := by ring

lemma wk_T3 {φ mu : ℝ} (hφ : |φ| ≤ 1 / 2) :
    |mu ^ 2 * φ ^ 2 / 2 * ((1 - φ) ^ 3 / (1 + φ) - 1)| ≤ 6 * (|φ| * (mu ^ 2 * φ ^ 2)) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  have hp : 0 < 1 + φ := by linarith
  have e : (1 - φ) ^ 3 / (1 + φ) - 1 = φ * ((φ * (3 - φ) - 4) / (1 + φ)) := by
    field_simp; ring
  have hg : |(φ * (3 - φ) - 4) / (1 + φ)| ≤ 12 := by
    rw [abs_div, abs_of_pos hp, div_le_iff₀ hp, abs_le]
    constructor <;> nlinarith
  rw [e, abs_mul, abs_mul, abs_of_nonneg (by positivity : (0:ℝ) ≤ mu ^ 2 * φ ^ 2 / 2)]
  have h4 : 0 ≤ mu ^ 2 * φ ^ 2 / 2 * |φ| := by positivity
  calc mu ^ 2 * φ ^ 2 / 2 * (|φ| * |(φ * (3 - φ) - 4) / (1 + φ)|)
      = mu ^ 2 * φ ^ 2 / 2 * |φ| * |(φ * (3 - φ) - 4) / (1 + φ)| := by ring
    _ ≤ mu ^ 2 * φ ^ 2 / 2 * |φ| * 12 := mul_le_mul_of_nonneg_left hg h4
    _ = 6 * (|φ| * (mu ^ 2 * φ ^ 2)) := by ring

lemma wk_T4 {a0 φ q : ℝ} (ha : 0 < a0) (hφ : |φ| ≤ 1 / 2) :
    |a0 ^ 2 * ((1 + φ) * (1 - φ) ^ 3 * legH (|q| / (a0 * (1 - φ ^ 2))) - legH (|q| / a0))| ≤
      3 * (|φ| * q ^ 2) + 3 * (|φ| * (a0 ^ 2 * legH (|q| / a0))) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  set u := |q| / a0 with hu_def
  set D := 1 - φ ^ 2 with hD_def
  have hu : 0 ≤ u := by positivity
  have hφ2 : φ ^ 2 ≤ 1 / 4 := by nlinarith
  have hD1 : 3 / 4 ≤ D := by rw [hD_def]; linarith
  have hD2 : D ≤ 1 := by rw [hD_def]; nlinarith
  have hDp : 0 < D := by linarith
  have hv : |q| / (a0 * D) = u / D := by rw [hu_def, div_div]
  rw [hv]
  set v := u / D with hv_def
  have huv : u ≤ v := by rw [hv_def, le_div_iff₀ hDp]; nlinarith
  obtain ⟨hd0, hd1⟩ := wk_h_diff hu huv
  have hvu : (v - u) * v ≤ |φ| * u ^ 2 := by
    have e : (v - u) * v = u ^ 2 * φ ^ 2 / D ^ 2 := by
      have hφD : φ ^ 2 = 1 - D := by rw [hD_def]; ring
      rw [hv_def, hφD]; field_simp
    rw [e, div_le_iff₀ (by positivity)]
    have hab : |φ| ≤ 1 / 2 := hφ
    have hsq : φ ^ 2 = |φ| ^ 2 := (sq_abs φ).symm
    have hD2' : 9 / 16 ≤ D ^ 2 := by nlinarith
    rw [hsq]
    nlinarith [mul_nonneg (mul_nonneg (sq_nonneg u) (abs_nonneg φ)) (by linarith : (0:ℝ) ≤ D ^ 2 - |φ|)]
  set c := (1 + φ) * (1 - φ) ^ 3 with hc_def
  have hc0 : 0 ≤ c := by rw [hc_def]; apply mul_nonneg <;> [linarith; (apply pow_nonneg; linarith)]
  have h3 : -(1 / 8) ≤ φ ^ 3 ∧ φ ^ 3 ≤ 1 / 8 := by
    constructor
    · nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ φ + 1 / 2) (sq_nonneg φ)]
    · nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ 1 / 2 - φ) (sq_nonneg φ)]
  have hc1 : |c - 1| ≤ 3 * |φ| := by
    rw [hc_def, show (1 + φ) * (1 - φ) ^ 3 - 1 = φ * (-2 + 2 * φ ^ 2 - φ ^ 3) by ring, abs_mul]
    have hb : |-2 + 2 * φ ^ 2 - φ ^ 3| ≤ 3 := by
      rw [abs_le]; constructor <;> nlinarith [sq_nonneg φ, h3.1, h3.2]
    have := mul_le_mul_of_nonneg_left hb (abs_nonneg φ)
    linarith
  have hc2 : c ≤ 5 / 2 := by
    have := (abs_le.mp hc1).2
    have hab : |φ| ≤ 1 / 2 := hφ
    linarith
  have hh := wk_h_nonneg hu
  have hsplit : c * legH v - legH u = (c - 1) * legH u + c * (legH v - legH u) := by ring
  have hX : |c * legH v - legH u| ≤ 3 * |φ| * legH u + 3 * (|φ| * u ^ 2) := by
    rw [hsplit]
    have e1 : |(c - 1) * legH u| ≤ 3 * |φ| * legH u := by
      rw [abs_mul, abs_of_nonneg hh]; exact mul_le_mul_of_nonneg_right hc1 hh
    have e2 : |c * (legH v - legH u)| ≤ 3 * (|φ| * u ^ 2) := by
      rw [abs_of_nonneg (mul_nonneg hc0 hd0)]
      have hpos : 0 ≤ |φ| * u ^ 2 := by positivity
      calc c * (legH v - legH u) ≤ 5 / 2 * ((v - u) * v) := by
            apply mul_le_mul hc2 hd1 hd0 (by norm_num)
        _ ≤ 3 * (|φ| * u ^ 2) := by linarith
    calc |(c - 1) * legH u + c * (legH v - legH u)|
        ≤ |(c - 1) * legH u| + |c * (legH v - legH u)| := abs_add_le _ _
      _ ≤ _ := add_le_add e1 e2
  have hq2 : a0 ^ 2 * u ^ 2 = q ^ 2 := by
    rw [hu_def, div_pow, sq_abs]; field_simp
  rw [abs_mul, abs_of_nonneg (sq_nonneg a0)]
  calc a0 ^ 2 * |c * legH v - legH u| ≤ a0 ^ 2 * (3 * |φ| * legH u + 3 * (|φ| * u ^ 2)) :=
        mul_le_mul_of_nonneg_left hX (sq_nonneg a0)
    _ = 3 * (|φ| * (a0 ^ 2 * u ^ 2)) + 3 * (|φ| * (a0 ^ 2 * legH u)) := by ring
    _ = 3 * (|φ| * q ^ 2) + 3 * (|φ| * (a0 ^ 2 * legH u)) := by rw [hq2]

/-- D4: the remainder is O(|phi|) relative to the four leading terms, with the constant 40, on |phi| <= 1/2
(sra1_check.py K11: worst sampled ratio 5.75; the constant is not sharp). -/
theorem Rem_bound {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (Lam mu φ q : ℝ) (hφ : |φ| ≤ 1 / 2) :
    |Rem a0 Lam mu K φ q| ≤
      40 * |φ| * (q ^ 2 / K + mu ^ 2 * φ ^ 2 / K + |Lam| * φ ^ 2 / K + a0 ^ 2 / K * legH (|q| / a0)) := by
  obtain ⟨h1, h2⟩ := abs_le.mp hφ
  have hm : 1 - φ ≠ 0 := by linarith
  set A1 := q ^ 2 * φ / (1 - φ)
  set A2 := Lam * (2 * φ ^ 3 - φ ^ 4) / 2
  set A3 := mu ^ 2 * φ ^ 2 / 2 * ((1 - φ) ^ 3 / (1 + φ) - 1)
  set A4 := a0 ^ 2 * ((1 + φ) * (1 - φ) ^ 3 * legH (|q| / (a0 * (1 - φ ^ 2))) - legH (|q| / a0))
  have e : Rem a0 Lam mu K φ q = (A1 - A2 + A3 + A4) / K := by
    have k1 : q ^ 2 * φ / (K * (1 - φ)) = q ^ 2 * φ / (1 - φ) / K := by rw [div_div, mul_comm K]
    simp only [Rem, A1, A2, A3, A4]
    rw [k1]
    ring
  have eR : 40 * |φ| * (q ^ 2 / K + mu ^ 2 * φ ^ 2 / K + |Lam| * φ ^ 2 / K + a0 ^ 2 / K * legH (|q| / a0)) =
      (40 * (|φ| * q ^ 2) + 40 * (|φ| * (mu ^ 2 * φ ^ 2)) + 40 * (|φ| * (|Lam| * φ ^ 2)) +
        40 * (|φ| * (a0 ^ 2 * legH (|q| / a0)))) / K := by
    ring
  rw [e, eR, abs_div, abs_of_pos hK]
  apply div_le_div_of_nonneg_right _ hK.le
  have b1 := wk_T1 (q := q) hφ
  have b2 := wk_T2 (Lam := Lam) hφ
  have b3 := wk_T3 (mu := mu) hφ
  have b4 := wk_T4 (q := q) ha hφ
  have hh := wk_h_nonneg (u := |q| / a0) (by positivity)
  have n1 : 0 ≤ |φ| * q ^ 2 := by positivity
  have n2 : 0 ≤ |φ| * (mu ^ 2 * φ ^ 2) := by positivity
  have n3 : 0 ≤ |φ| * (|Lam| * φ ^ 2) := by positivity
  have n4 : 0 ≤ |φ| * (a0 ^ 2 * legH (|q| / a0)) := by positivity
  have t : |A1 - A2 + A3 + A4| ≤ |A1| + |A2| + |A3| + |A4| := by
    calc |A1 - A2 + A3 + A4| ≤ |A1 - A2 + A3| + |A4| := abs_add_le _ _
      _ ≤ |A1 - A2| + |A3| + |A4| := by gcongr; exact abs_add_le _ _
      _ ≤ |A1| + |A2| + |A3| + |A4| := by gcongr; exact abs_sub _ _
  linarith

/-- D5: the remainder is not zero (J3's form is not exact on the configuration): Rem = -11/96 at a0 = K = mu = 1,
Lam = 0, phi = 1/2, q = 0. -/
theorem Rem_ne : Rem 1 0 1 1 (1 / 2) 0 = -(11 / 96) := by
  simp [Rem, legH]
  norm_num

/-- D6: the baryons enter by hand (not in (A)'s Lean density): adding -rho_b phi moves A5's density slot. -/
theorem Ldens_baryons (a0 K μK C Λ ρ1 ρ2 φ q : ℝ) :
    FPC1A5.Ldens a0 K μK C Λ ρ1 φ q - ρ2 * φ = FPC1A5.Ldens a0 K μK C Λ (ρ1 + ρ2) φ q := by
  unfold FPC1A5.Ldens; ring

/-- D8: A5's spherical Euler-Lagrange equation of the leading density (density slot rho_b - Lam/K): the AQUAL equation
with muB, the mass term, and the Lambda source -Lam r^2. -/
theorem EL_link {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (ρb Φ : ℝ → ℝ) (r : ℝ) :
    FPC1A5.ELsph a0 K mu 0 Lam (fun s => ρb s - Lam / K) Φ r = 0 ↔
      deriv (fun s => s ^ 2 * (DRV1.muB (|deriv Φ s| / a0) * deriv Φ s)) r + r ^ 2 * (mu ^ 2 * Φ r)
        = K * (r ^ 2 * ρb r) - Lam * r ^ 2 := by
  rw [FPC1A5.ELsph_iff ha hK]
  have e : K * (r ^ 2 * (ρb r - Lam / K)) = K * (r ^ 2 * ρb r) - Lam * r ^ 2 := by
    field_simp
  rw [e, add_zero]

end SRA1
end
