import DRV1.Perturb
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Order.Filter.Basic

/-!
# DRV1.PNDerive — the post-Newtonian field equations derived from the action (addendum A2, item (iv), S12d)

Lane DRV1, addendum A2 (criteria FROZEN_CRITERIA_A2.md, origin fedeb9a3b6).
* `extrinsic_static`: on static, shift-free slices K_ij = 0, so the kinetic terms K_ij K^ij - (1 + c_2) K^2 vanish.
* `christoffel_conformal`: for gamma_ij = e^(2 zeta) delta_ij the Christoffel symbols computed from the metric's
  first derivatives are delta^k_i z_j + delta^k_j z_i - delta_ij z_k (pointwise jets, Fin 3 sums).
* `R3_conformal`: the Ricci scalar from those symbols and their derivatives is -e^(-2 zeta) (4 lap zeta +
  2 |grad zeta|^2); `accel_sq`: a_i a^i = e^(-2 zeta) |grad n|^2 for N = e^n; `density_static`: with sqrt(gamma) =
  e^(3 zeta), N sqrt(gamma) [R3 + alpha_c a^2] = e^(n + zeta) [-(4 lap zeta + 2 |grad zeta|^2) + alpha_c |grad n|^2].
* `radial_jets`: for radial functions lap = f'' + 2 f'/r and |grad f|^2 = f'^2.
* `ibp_radial`: KM3's Lagrangian equals L1 = r^2 e^(n+zeta) [4 n' zeta' + 2 zeta'^2 + alpha_c n'^2] plus the total
  derivative of -4 r^2 e^(n+zeta) zeta'.
* `EL_n_formula`, `EL_z_formula`: the Euler-Lagrange expressions dL1/dn - (dL1/dn')' and dL1/dzeta - (dL1/dzeta')',
  with the derivatives of the fluxes computed in Lean, equal e^(n+zeta) Bn and e^(n+zeta) Bz (jet polynomials).
* `series_n`, `series_z`: on KM3's ansatz the brackets are e^2 (m^2/r^2) eqN + e^3 C3 + e^4 C4 (no O(1), O(e) term);
  `coeff2_n`, `coeff2_z`: E/e^2 -> (m^2/r^2) eqN (resp. eqZ) as e -> 0, so the order-e^2 field equations are A1's
  `eqN = 0`, `eqZ = 0` and `beta_one` applies (`beta_from_action`).
* `linear_symbols`: the quadratic part of the same density plus the dust coupling -16 pi G rho* N gives, for plane
  waves (lap -> -k^2) with phi = n, psi = -zeta, exactly A1's `ppnH`, `ppnT` (KM1's static system).
RESIDUAL: (1) the ADM split of the covariant action into N sqrt(gamma) [K terms + R3 + alpha_c a^2] and the dust
coupling -rho* N are taken as the action's form (not derived from a covariant variation here); (2) the first
variation of a Lagrangian L(r, psi, psi') with L nonlinear in psi: the Euler-Lagrange expression is used as the
stationarity condition (ELV1's proved variation covers k(r) L(psi') + j(r) psi only).
-/

open Filter Topology

namespace DRV1

/-! ## Static slices -/

/-- K_ij = (d_t gamma_ij - D_i N_j - D_j N_i)/(2N): zero on static, shift-free slices. -/
theorem extrinsic_static (N dtg DN1 DN2 c2 : ℝ) (hN : N ≠ 0) (hdt : dtg = 0) (h1 : DN1 = 0) (h2 : DN2 = 0) :
    (dtg - DN1 - DN2) / (2 * N) = 0 ∧
    ((dtg - DN1 - DN2) / (2 * N)) ^ 2 - (1 + c2) * ((dtg - DN1 - DN2) / (2 * N)) ^ 2 = 0 := by
  subst hdt h1 h2; simp

/-! ## The conformally flat 3-metric, pointwise -/

/-- Kronecker delta on Fin 3. -/
def kd (i j : Fin 3) : ℝ := if i = j then 1 else 0

/-- Christoffel symbols Gamma^k_ij of e^(2 zeta) delta from the gradient z = d zeta. -/
def chr (z : Fin 3 → ℝ) (k i j : Fin 3) : ℝ := kd k i * z j + kd k j * z i - kd i j * z k

/-- d_l Gamma^k_ij from the Hessian H = d d zeta (Gamma is linear in d zeta). -/
def dchr (H : Fin 3 → Fin 3 → ℝ) (l k i j : Fin 3) : ℝ := kd k i * H j l + kd k j * H i l - kd i j * H k l

/-- The Christoffel symbols from the metric: Gamma^k_ij = (1/2) g^kl (d_i g_lj + d_j g_il - d_l g_ij) with
g_ab = e^(2 zeta) delta_ab, d_c g_ab = 2 e^(2 zeta) z_c delta_ab, g^ab = e^(-2 zeta) delta_ab. -/
theorem christoffel_conformal (zeta : ℝ) (z : Fin 3 → ℝ) (k i j : Fin 3) :
    (1 / 2) * ∑ l : Fin 3, Real.exp (-2 * zeta) * kd k l *
        (2 * Real.exp (2 * zeta) * z i * kd l j + 2 * Real.exp (2 * zeta) * z j * kd i l
          - 2 * Real.exp (2 * zeta) * z l * kd i j) = chr z k i j := by
  have he : Real.exp (-2 * zeta) * Real.exp (2 * zeta) = 1 := by
    rw [← Real.exp_add]; simp
  unfold chr
  generalize Real.exp (-2 * zeta) = Ei at *
  generalize Real.exp (2 * zeta) = E at *
  fin_cases k <;> fin_cases i <;> fin_cases j <;>
    simp [Fin.sum_univ_three, kd] <;> linear_combination (z _) * he

/-- Ricci tensor R_ij = d_k Gamma^k_ij - d_j Gamma^k_ik + Gamma^k_kl Gamma^l_ij - Gamma^k_jl Gamma^l_ik. -/
def ricci (z : Fin 3 → ℝ) (H : Fin 3 → Fin 3 → ℝ) (i j : Fin 3) : ℝ :=
  ∑ k : Fin 3, dchr H k k i j - ∑ k : Fin 3, dchr H j k i k
    + ∑ k : Fin 3, ∑ l : Fin 3, (chr z k k l * chr z l i j - chr z k j l * chr z l i k)

/-- The trace delta^ij R_ij for a symmetric Hessian: -(4 lap zeta + 2 |grad zeta|^2). -/
theorem ricci_trace (z : Fin 3 → ℝ) (H : Fin 3 → Fin 3 → ℝ) (hH : ∀ a b, H a b = H b a) :
    ∑ i : Fin 3, ricci z H i i
      = -(4 * (H 0 0 + H 1 1 + H 2 2) + 2 * (z 0 ^ 2 + z 1 ^ 2 + z 2 ^ 2)) := by
  have h01 := hH 0 1; have h02 := hH 0 2; have h12 := hH 1 2
  simp [ricci, dchr, chr, kd, Fin.sum_univ_three]
  linear_combination (0 : ℝ) * h01

/-- R3 = g^ij R_ij = e^(-2 zeta) delta^ij R_ij = -e^(-2 zeta) (4 lap zeta + 2 |grad zeta|^2). -/
theorem R3_conformal (zeta : ℝ) (z : Fin 3 → ℝ) (H : Fin 3 → Fin 3 → ℝ) (hH : ∀ a b, H a b = H b a) :
    ∑ i : Fin 3, ∑ j : Fin 3, Real.exp (-2 * zeta) * kd i j * ricci z H i j
      = -Real.exp (-2 * zeta) * (4 * (H 0 0 + H 1 1 + H 2 2) + 2 * (z 0 ^ 2 + z 1 ^ 2 + z 2 ^ 2)) := by
  have : ∑ i : Fin 3, ∑ j : Fin 3, Real.exp (-2 * zeta) * kd i j * ricci z H i j
      = Real.exp (-2 * zeta) * ∑ i : Fin 3, ricci z H i i := by
    simp [Fin.sum_univ_three, kd]; ring
  rw [this, ricci_trace z H hH]; ring

/-- a_i = d_i ln N = d_i n; a_i a^i = g^ij a_i a_j = e^(-2 zeta) |grad n|^2. -/
theorem accel_sq (zeta : ℝ) (w : Fin 3 → ℝ) :
    ∑ i : Fin 3, ∑ j : Fin 3, Real.exp (-2 * zeta) * kd i j * w i * w j
      = Real.exp (-2 * zeta) * (w 0 ^ 2 + w 1 ^ 2 + w 2 ^ 2) := by
  simp [Fin.sum_univ_three, kd]; ring

/-- sqrt(det gamma) = sqrt(e^(6 zeta)) = e^(3 zeta), and N sqrt(gamma) [R3 + alpha a^2] is KM3's density. -/
theorem density_static (n zeta alpha lap gz2 gn2 : ℝ) :
    Real.sqrt (Real.exp (6 * zeta)) = Real.exp (3 * zeta) ∧
    Real.exp n * Real.exp (3 * zeta) * (-Real.exp (-2 * zeta) * (4 * lap + 2 * gz2) + alpha * (Real.exp (-2 * zeta) * gn2))
      = Real.exp (n + zeta) * (-(4 * lap + 2 * gz2) + alpha * gn2) := by
  constructor
  · rw [show 6 * zeta = 2 * (3 * zeta) by ring, Real.exp_mul, Real.sqrt_eq_iff_mul_self_eq]
    · rw [← Real.exp_mul, ← Real.exp_add]; congr 1; ring
    · positivity
    · positivity
  · have e1 : Real.exp n * Real.exp (3 * zeta) * Real.exp (-2 * zeta) = Real.exp (n + zeta) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    linear_combination (-(4 * lap + 2 * gz2) + alpha * gn2) * e1

/-- Radial jets: for f(|x|) at |x| = r > 0, grad = f' x / r and Hessian = f'' x x^T / r^2 + (f'/r)(delta - x x^T/r^2);
then lap = f'' + 2 f'/r and |grad|^2 = f'^2. -/
theorem radial_jets (x : Fin 3 → ℝ) (r f1 f2 : ℝ) (hr : r ≠ 0) (hx : x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 = r ^ 2) :
    (∑ i : Fin 3, (f2 * x i * x i / r ^ 2 + f1 / r * (kd i i - x i * x i / r ^ 2))) = f2 + 2 * f1 / r ∧
    (∑ i : Fin 3, (f1 * x i / r) ^ 2) = f1 ^ 2 := by
  have e1 : (∑ i : Fin 3, (f2 * x i * x i / r ^ 2 + f1 / r * (kd i i - x i * x i / r ^ 2)))
      = f2 * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) / r ^ 2 + f1 / r * (3 - (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) / r ^ 2) := by
    simp [Fin.sum_univ_three, kd]; ring
  have e2 : (∑ i : Fin 3, (f1 * x i / r) ^ 2) = f1 ^ 2 * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2) / r ^ 2 := by
    simp [Fin.sum_univ_three]; ring
  rw [e1, e2, hx]
  constructor
  · field_simp; ring
  · field_simp

/-! ## The radial Lagrangian: integration by parts and Euler-Lagrange -/

/-- KM3's radial Lagrangian density (lap zeta = zeta'' + 2 zeta'/r). -/
noncomputable def LKM3 (alpha r n zeta N1 Z1 Z2 : ℝ) : ℝ :=
  r ^ 2 * Real.exp (n + zeta) * (-(4 * (Z2 + 2 * Z1 / r) + 2 * Z1 ^ 2) + alpha * N1 ^ 2)

/-- The first-order Lagrangian. -/
noncomputable def L1 (alpha r n zeta N1 Z1 : ℝ) : ℝ :=
  r ^ 2 * Real.exp (n + zeta) * (4 * N1 * Z1 + 2 * Z1 ^ 2 + alpha * N1 ^ 2)

/-- Integration by parts: along fields n, zeta with n' = N1, zeta' = Z1, zeta'' = Z2, KM3's density is L1 plus the
derivative of T = -4 r^2 e^(n + zeta) zeta'. -/
theorem ibp_radial (alpha r : ℝ) (n zeta Z : ℝ → ℝ) (N1 Z1 Z2 : ℝ) (hr : r ≠ 0)
    (hn : HasDerivAt n N1 r) (hz : HasDerivAt zeta Z1 r) (hZ : HasDerivAt Z Z2 r) (hZr : Z r = Z1) :
    HasDerivAt (fun s => -4 * s ^ 2 * Real.exp (n s + zeta s) * Z s)
      (LKM3 alpha r (n r) (zeta r) N1 Z1 Z2 - L1 alpha r (n r) (zeta r) N1 Z1) r := by
  have he : HasDerivAt (fun s => Real.exp (n s + zeta s)) (Real.exp (n r + zeta r) * (N1 + Z1)) r :=
    (hn.add hz).exp
  have h := ((((hasDerivAt_pow 2 r).const_mul (-4)).mul he).mul hZ)
  refine h.congr_deriv ?_
  unfold LKM3 L1; simp only [Pi.mul_apply]; rw [hZr]; norm_num; field_simp; ring

/-- Bracket of the n-equation: E_n = e^(n + zeta) Bn. -/
def Bn (alpha r N1 N2 Z1 Z2 : ℝ) : ℝ :=
  -N1 ^ 2 * alpha * r ^ 2 - 2 * N1 * Z1 * alpha * r ^ 2 - 4 * N1 * alpha * r - 2 * N2 * alpha * r ^ 2
    - 2 * Z1 ^ 2 * r ^ 2 - 8 * Z1 * r - 4 * Z2 * r ^ 2

/-- Bracket of the zeta-equation: E_zeta = e^(n + zeta) Bz. -/
def Bz (alpha r N1 N2 Z1 Z2 : ℝ) : ℝ :=
  N1 ^ 2 * alpha * r ^ 2 - 4 * N1 ^ 2 * r ^ 2 - 4 * N1 * Z1 * r ^ 2 - 8 * N1 * r - 4 * N2 * r ^ 2
    - 2 * Z1 ^ 2 * r ^ 2 - 8 * Z1 * r - 4 * Z2 * r ^ 2

/-- Euler-Lagrange for n: dL1/dn = L1 (n enters through e^(n + zeta)), dL1/dn' = r^2 e^(n+zeta) (4 zeta' + 2 alpha n');
the derivative of that flux is computed here, and dL1/dn - (dL1/dn')' = e^(n + zeta) Bn. -/
theorem EL_n_formula (alpha r : ℝ) (n zeta Nf Zf : ℝ → ℝ) (N1 N2 Z1 Z2 : ℝ)
    (hn : HasDerivAt n N1 r) (hz : HasDerivAt zeta Z1 r) (hN : HasDerivAt Nf N2 r) (hZ : HasDerivAt Zf Z2 r)
    (hNr : Nf r = N1) (hZr : Zf r = Z1) :
    ∃ P', HasDerivAt (fun s => s ^ 2 * Real.exp (n s + zeta s) * (4 * Zf s + 2 * alpha * Nf s)) P' r ∧
      L1 alpha r (n r) (zeta r) N1 Z1 - P' = Real.exp (n r + zeta r) * Bn alpha r N1 N2 Z1 Z2 := by
  have he : HasDerivAt (fun s => Real.exp (n s + zeta s)) (Real.exp (n r + zeta r) * (N1 + Z1)) r :=
    (hn.add hz).exp
  have h := ((hasDerivAt_pow 2 r).mul he).mul ((hZ.const_mul 4).add (hN.const_mul (2 * alpha)))
  refine ⟨_, h, ?_⟩
  unfold L1 Bn; simp only [Pi.add_apply, Pi.mul_apply]; rw [hNr, hZr]; norm_num; ring

/-- Euler-Lagrange for zeta: dL1/dzeta = L1, dL1/dzeta' = r^2 e^(n + zeta) (4 n' + 4 zeta'). -/
theorem EL_z_formula (alpha r : ℝ) (n zeta Nf Zf : ℝ → ℝ) (N1 N2 Z1 Z2 : ℝ)
    (hn : HasDerivAt n N1 r) (hz : HasDerivAt zeta Z1 r) (hN : HasDerivAt Nf N2 r) (hZ : HasDerivAt Zf Z2 r)
    (hNr : Nf r = N1) (hZr : Zf r = Z1) :
    ∃ P', HasDerivAt (fun s => s ^ 2 * Real.exp (n s + zeta s) * (4 * Nf s + 4 * Zf s)) P' r ∧
      L1 alpha r (n r) (zeta r) N1 Z1 - P' = Real.exp (n r + zeta r) * Bz alpha r N1 N2 Z1 Z2 := by
  have he : HasDerivAt (fun s => Real.exp (n s + zeta s)) (Real.exp (n r + zeta r) * (N1 + Z1)) r :=
    (hn.add hz).exp
  have h := ((hasDerivAt_pow 2 r).mul he).mul ((hN.const_mul 4).add (hZ.const_mul 4))
  refine ⟨_, h, ?_⟩
  unfold L1 Bz; simp only [Pi.add_apply, Pi.mul_apply]; rw [hNr, hZr]; norm_num; ring

/-! ## KM3's ansatz: the series in e -/

/-- the ansatz jets: n = -e m/r + e^2 b m^2/r^2, zeta = e c1 m/r + e^2 d m^2/r^2 -/
noncomputable def aN1 (e m r b : ℝ) : ℝ := e * m / r ^ 2 - 2 * e ^ 2 * b * m ^ 2 / r ^ 3
noncomputable def aN2 (e m r b : ℝ) : ℝ := -2 * e * m / r ^ 3 + 6 * e ^ 2 * b * m ^ 2 / r ^ 4
noncomputable def aZ1 (e m r c1 d : ℝ) : ℝ := -e * c1 * m / r ^ 2 - 2 * e ^ 2 * d * m ^ 2 / r ^ 3
noncomputable def aZ2 (e m r c1 d : ℝ) : ℝ := 2 * e * c1 * m / r ^ 3 + 6 * e ^ 2 * d * m ^ 2 / r ^ 4

/-- The ansatz jets are the derivatives of the ansatz. -/
theorem ansatz_derivs (e m b c1 d r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun s => -e * m / s + e ^ 2 * b * m ^ 2 / s ^ 2) (aN1 e m r b) r ∧
    HasDerivAt (fun s => aN1 e m s b) (aN2 e m r b) r ∧
    HasDerivAt (fun s => e * c1 * m / s + e ^ 2 * d * m ^ 2 / s ^ 2) (aZ1 e m r c1 d) r ∧
    HasDerivAt (fun s => aZ1 e m s c1 d) (aZ2 e m r c1 d) r := by
  have h1 : ∀ (A : ℝ), HasDerivAt (fun s : ℝ => A / s) (-A / r ^ 2) r := fun A =>
    ((hasDerivAt_const r A).div (hasDerivAt_id r) hr).congr_deriv (by simp)
  have h2 : ∀ (A : ℝ), HasDerivAt (fun s : ℝ => A / s ^ 2) (-2 * A / r ^ 3) r := fun A =>
    ((hasDerivAt_const r A).div (hasDerivAt_pow 2 r) (pow_ne_zero 2 hr)).congr_deriv
      (by field_simp; norm_num; ring)
  have h3 : ∀ (A : ℝ), HasDerivAt (fun s : ℝ => A / s ^ 3) (-3 * A / r ^ 4) r := fun A =>
    ((hasDerivAt_const r A).div (hasDerivAt_pow 3 r) (pow_ne_zero 3 hr)).congr_deriv
      (by field_simp; norm_num; ring)
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact ((h1 (-e * m)).add (h2 (e ^ 2 * b * m ^ 2))).congr_deriv (by unfold aN1; field_simp; ring)
  · exact ((h2 (e * m)).sub (h3 (2 * e ^ 2 * b * m ^ 2))).congr_deriv (by unfold aN2; field_simp; ring)
  · exact ((h1 (e * c1 * m)).add (h2 (e ^ 2 * d * m ^ 2))).congr_deriv (by unfold aZ1; field_simp; ring)
  · exact ((h2 (-e * c1 * m)).sub (h3 (2 * e ^ 2 * d * m ^ 2))).congr_deriv (by unfold aZ2; field_simp; ring)

/-- Bn on the ansatz: no O(1) and O(e) term; O(e^2) = (m^2/r^2) eqN. -/
theorem series_n (alpha e m b c1 d r : ℝ) (hr : r ≠ 0) :
    Bn alpha r (aN1 e m r b) (aN2 e m r b) (aZ1 e m r c1 d) (aZ2 e m r c1 d)
      = e ^ 2 * (m ^ 2 / r ^ 2 * eqN alpha b d c1)
        + e ^ 3 * (-4 * m ^ 3 * (alpha * b * c1 - alpha * b - alpha * d + 2 * c1 * d) / r ^ 3)
        + e ^ 4 * (-4 * m ^ 4 * (alpha * b ^ 2 + 2 * alpha * b * d + 2 * d ^ 2) / r ^ 4) := by
  unfold Bn aN1 aN2 aZ1 aZ2 eqN; field_simp; ring

/-- Bz on the ansatz: no O(1) and O(e) term; O(e^2) = (m^2/r^2) eqZ. -/
theorem series_z (alpha e m b c1 d r : ℝ) (hr : r ≠ 0) :
    Bz alpha r (aN1 e m r b) (aN2 e m r b) (aZ1 e m r c1 d) (aZ2 e m r c1 d)
      = e ^ 2 * (m ^ 2 / r ^ 2 * eqZ alpha b d c1)
        + e ^ 3 * (-4 * m ^ 3 * (alpha * b + 2 * b * c1 - 4 * b + 2 * c1 * d - 2 * d) / r ^ 3)
        + e ^ 4 * (4 * m ^ 4 * (alpha * b ^ 2 - 4 * b ^ 2 - 4 * b * d - 2 * d ^ 2) / r ^ 4) := by
  unfold Bz aN1 aN2 aZ1 aZ2 eqZ; field_simp; ring

/-- The full Euler-Lagrange expression on the ansatz, divided by e^2, tends to its e^2 coefficient: the prefactor
e^(n + zeta) -> 1 and the bracket has no O(1), O(e) term. -/
theorem coeff2_limit (C2 C3 C4 : ℝ) (u : ℝ → ℝ) (hu : Continuous u) (hu0 : u 0 = 0) :
    Tendsto (fun e => Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) / e ^ 2) (𝓝[≠] 0) (𝓝 C2) := by
  have hc : Tendsto (fun e => Real.exp (u e) * (C2 + e * C3 + e ^ 2 * C4)) (𝓝 0) (𝓝 C2) := by
    have : Continuous (fun e => Real.exp (u e) * (C2 + e * C3 + e ^ 2 * C4)) := by fun_prop
    have h := this.tendsto 0
    simpa [hu0] using h
  apply (hc.mono_left nhdsWithin_le_nhds).congr'
  filter_upwards [self_mem_nhdsWithin] with e he
  have he0 : e ≠ 0 := he
  field_simp

/-- If the field equation holds at every small e != 0, its e^2 coefficient vanishes. -/
theorem coeff2_zero (C2 C3 C4 : ℝ) (u : ℝ → ℝ) (hu : Continuous u) (hu0 : u 0 = 0)
    (hE : ∀ᶠ e in 𝓝[≠] (0 : ℝ), Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) = 0) : C2 = 0 := by
  have h1 := coeff2_limit C2 C3 C4 u hu hu0
  have h2 : Tendsto (fun e : ℝ => Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) / e ^ 2)
      (𝓝[≠] 0) (𝓝 0) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [hE] with e he; rw [he]; simp
  exact tendsto_nhds_unique h1 h2

/-- beta = 1 from the action: if both derived Euler-Lagrange equations hold on the ansatz at order e^2 (their e^2
coefficients vanish) with the exterior gamma = 1, then b = 0 (beta = 1 + b = 1) and zeta_2 = (alpha_c - 2)/8. -/
theorem beta_from_action (alpha b d m r : ℝ) (ha : alpha ≠ 2) (hm : m ≠ 0) (hr : r ≠ 0)
    (hn : m ^ 2 / r ^ 2 * eqN alpha b d gammaExt = 0) (hz : m ^ 2 / r ^ 2 * eqZ alpha b d gammaExt = 0) :
    b = 0 ∧ d = (alpha - 2) / 8 := by
  have hc : m ^ 2 / r ^ 2 ≠ 0 := by positivity
  exact beta_one alpha b d ha ((mul_eq_zero.mp hn).resolve_left hc) ((mul_eq_zero.mp hz).resolve_left hc)

/-! ## The linear (KM1) system from the same density -/

/-- Linear order: the quadratic density 4 grad n . grad zeta + 2 |grad zeta|^2 + alpha |grad n|^2 - 16 pi G rho* n has
fluxes d/d(grad n) = 4 grad zeta + 2 alpha grad n and d/d(grad zeta) = 4 grad n + 4 grad zeta; for plane waves
(div grad -> -k^2) the Euler-Lagrange equations are k^2 (4 zeta + 2 alpha n) - 16 pi G rho = 0 and
k^2 (4 n + 4 zeta) = 0. With phi = n, psi = -zeta they are A1's ppnH and -ppnT (KM1's static system). -/
theorem linear_symbols (G k alpha rho n zeta : ℝ) :
    -(-k ^ 2 * (4 * zeta + 2 * alpha * n)) - 16 * Real.pi * G * rho = ppnH G k alpha rho n (-zeta) ∧
    -(-k ^ 2 * (4 * n + 4 * zeta)) = -ppnT k n (-zeta) := by
  unfold ppnH ppnT; constructor <;> ring

end DRV1
