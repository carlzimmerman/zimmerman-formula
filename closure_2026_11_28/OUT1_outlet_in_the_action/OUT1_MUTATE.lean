/-
OUT1 MUTATE twin (must FAIL to compile). Lane OUT1, folder closure_2026_11_28/OUT1_outlet_in_the_action.
Written on 2026-11-29, after the lane landed, for a deposit (disclosed). Same definitions, theorems and proofs as
OUT1.lean with one thing made false in each theorem; it certifies nothing and no number, label or verdict.
  O1 sign of n.dl in lambda flipped.         O2 sign of gamma n.dF' in lambda flipped (the lane's MT2).
  O3 sign of W in the energy density.        O4 c_s^2 = (Q + 1)/Q.
  O5 group-speed bound reversed.             O6 ram + need = 2 F_T.
  O7 factor 2 dropped in the needed c_s^2.   O8 density ratio inverted.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace OUT1_MUTATE

def eta (i j : Fin 4) : ℝ := if i = j then (if i = 0 then -1 else 1) else 0
def nU (i : Fin 4) : ℝ := if i = 0 then 1 else 0
def nD (i : Fin 4) : ℝ := if i = 0 then -1 else 0
def hh (i j : Fin 4) : ℝ := eta i j + nD i * nD j
def sym2 (a b : Fin 4 → ℝ) (i j : Fin 4) : ℝ := a i * b j + b i * a j
def PD (PU : Fin 4 → ℝ) (i : Fin 4) : ℝ := eta i i * PU i
def calD (dl dF : Fin 4 → ℝ) (Fp : ℝ) (i : Fin 4) : ℝ := dF i - Fp * dl i
def PdotA (PU dl : Fin 4 → ℝ) : ℝ := ∑ a, PU a * (-dl a)

def TP (PU dl dF : Fin 4 → ℝ) (lam gam F Fp Pi divP : ℝ) (i j : Fin 4) : ℝ :=
  eta i j * PdotA PU dl + sym2 (PD PU) dl i j + divP * nD i * nD j - lam * sym2 nD (PD PU) i j
    + gam * (-eta i j * F + Pi * Fp * hh i j + hh i j * (∑ a, PU a * calD dl dF Fp a)
      - sym2 (PD PU) (calD dl dF Fp) i j)
noncomputable def TW (PU : Fin 4 → ℝ) (K Wp W Pabs : ℝ) (i j : Fin 4) : ℝ := -eta i j * W + K * Wp * PD PU i * PD PU j / Pabs
noncomputable def TQ (mu Q K : ℝ) (i j : Fin 4) : ℝ :=
  eta i j * mu ^ 2 * (Q - 1) ^ 2 / (2 * K) + mu ^ 2 / K * Q * (Q - 1) * nD i * nD j
def mom (T : Fin 4 → Fin 4 → ℝ) (k : Fin 4) : ℝ := ∑ m, ∑ n, nU m * T m n * hh n k
def ennT (T : Fin 4 → Fin 4 → ℝ) : ℝ := ∑ m, ∑ n, nU m * nU n * T m n

theorem O1_lambda (l0 gam Fp d0 lam K Wp Pabs : ℝ) :
    (∀ n : Fin 4, hh 0 n = 0) ∧
    ((-l0) * (1 + gam * Fp) + gam * d0 - K * Wp * 0 / Pabs + lam * (-1) = 0 ↔
      lam = (1 + gam * Fp) * l0 + gam * d0) ∧
    ((0 : ℝ) * (1 + gam * Fp) + gam * d0 - K * Wp * 0 / Pabs + lam * (-1) = 0 ↔ lam = gam * d0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro n
    fin_cases n <;> simp [hh, eta, nD]
  · constructor <;> intro h <;> simp at h ⊢ <;> linarith
  · constructor <;> intro h <;> simp at h ⊢ <;> linarith

theorem O2_no_clock_frame_energy_flux (PU dl dF : Fin 4 → ℝ) (gam F Fp Pi divP K Wp W Pabs mu Q : ℝ)
    (h0 : PU 0 = 0) (k : Fin 4) :
    mom (TP PU dl dF ((1 + gam * Fp) * (-dl 0) - gam * dF 0) gam F Fp Pi divP) k = 0 ∧
      mom (TW PU K Wp W Pabs) k = 0 ∧ mom (TQ mu Q K) k = 0 := by
  refine ⟨?_, ?_, ?_⟩ <;>
    fin_cases k <;> simp [mom, TP, TW, TQ, hh, eta, nU, nD, sym2, PD, calD, PdotA, Fin.sum_univ_four, h0] <;> ring

theorem O3_energy_density (PU dl dF : Fin 4 → ℝ) (lam gam F Fp divP K Wp W Pabs mu Q : ℝ) (hK : K ≠ 0)
    (h0 : PU 0 = 0) :
    ennT (TP PU dl dF lam gam F Fp (divP - PdotA PU dl) divP) + ennT (TW PU K Wp W Pabs) + ennT (TQ mu Q K)
      = mu ^ 2 * (Q ^ 2 - 1) / (2 * K) - W + (divP - PdotA PU dl) + gam * F := by
  simp only [ennT, TP, TW, TQ, hh, eta, nU, nD, sym2, PD, calD, PdotA, Fin.sum_univ_four, h0]
  simp
  field_simp
  ring

theorem O4_dust_branch (Q mu K : ℝ) (hK : K ≠ 0) (hmu : mu ≠ 0) (hQ : Q ≠ 0) (hQ1 : Q - 1 ≠ 0) (hQ2 : Q + 1 ≠ 0) :
    Q * (mu ^ 2 * (Q - 1) / K) - mu ^ 2 * (Q - 1) ^ 2 / (2 * K) = mu ^ 2 * (Q ^ 2 - 1) / (2 * K) ∧
      (mu ^ 2 * (Q - 1) / K) / (mu ^ 2 * Q / K) = (Q + 1) / Q ∧
      (mu ^ 2 * (Q - 1) ^ 2 / (2 * K)) / (mu ^ 2 * (Q ^ 2 - 1) / (2 * K)) = (Q - 1) / (Q + 1) := by
  have hq : Q ^ 2 - 1 = (Q - 1) * (Q + 1) := by ring
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    ring
  · field_simp
  · rw [hq]
    field_simp

theorem O5_leaf_mode (Pi K f gam Fpp k om vg : ℝ) (hom : 0 < om)
    (hdisp : om ^ 2 = Pi * (K * f + gam * Fpp * k ^ 2)) (hvg : om * vg = Pi * gam * Fpp * k)
    (hA : 0 ≤ Pi * gam * Fpp) (hB : 0 ≤ Pi * (K * f)) :
    Pi * gam * Fpp ≤ vg ^ 2 ∧
      (∀ Pi' : ℝ, Pi' ≤ 0 → 0 ≤ K * f → Pi' * (K * f + gam * 0 * k ^ 2) ≤ 0) := by
  refine ⟨?_, ?_⟩
  · have e1 : om ^ 2 * vg ^ 2 = (Pi * gam * Fpp * k) ^ 2 := by rw [← hvg]; ring
    have e2 : om ^ 2 * (Pi * gam * Fpp) = (Pi * gam * Fpp) * (Pi * (K * f)) + (Pi * gam * Fpp * k) ^ 2 := by
      rw [hdisp]; ring
    have h3 : om ^ 2 * vg ^ 2 ≤ om ^ 2 * (Pi * gam * Fpp) := by
      rw [e1, e2]; nlinarith [mul_nonneg hA hB]
    exact le_of_mul_le_mul_left h3 (by positivity)
  · intro Pi' hP hKf
    nlinarith [mul_nonneg (neg_nonneg.mpr hP) hKf]

theorem O6_need (FT vk Qd : ℝ) (hs : 0 < vk * Qd) (hF : vk * Qd < FT) :
    vk * Qd + (1 - 1 / (FT / (vk * Qd))) * FT = 2 * FT ∧
      0 < (1 - 1 / (FT / (vk * Qd))) * FT ∧ (1 - 1 / (FT / (vk * Qd))) * FT < FT := by
  have hF0 : FT ≠ 0 := by linarith
  have e : (1 - 1 / (FT / (vk * Qd))) * FT = FT - vk * Qd := by
    rw [one_div_div]
    field_simp
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem O7_needed_sound_speed (rho v c sig : ℝ) (hr : 0 < rho) (hs0 : 0 < sig) (hs1 : sig < 1) (hc : c ≠ 0) :
    ((rho * c ^ 2 / 2) * sig = (rho * v ^ 2) * (1 - sig) ↔ c ^ 2 = v ^ 2 * (1 - sig) / sig) ∧
      (c ^ 2 = 2 * v ^ 2 * (1 - sig) / sig → v ^ 2 / c ^ 2 = sig / (2 * (1 - sig))) := by
  have hs : sig ≠ 0 := hs0.ne'
  have h1s : 2 * (1 - sig) ≠ 0 := by
    have : 0 < 2 * (1 - sig) := by linarith
    exact this.ne'
  have hc2 : c ^ 2 ≠ 0 := pow_ne_zero 2 hc
  refine ⟨?_, ?_⟩
  · rw [eq_div_iff hs]
    constructor
    · intro h
      have h2 : rho * (c ^ 2 * sig) = rho * (2 * v ^ 2 * (1 - sig)) := by linear_combination 2 * h
      exact mul_left_cancel₀ hr.ne' h2
    · intro h
      linear_combination (rho / 2) * h
  · intro h
    rw [eq_div_iff hs] at h
    rw [div_eq_div_iff hc2 h1s]
    linear_combination (-1 : ℝ) * h

theorem O8_one_constant_mu (ks r1 r2 c1 c2 : ℝ) (hk : 0 < ks) (h1 : 0 < r1) (h2 : 0 < r2) (hc1 : 0 ≤ c1)
    (hc2 : 0 ≤ c2) (e1 : c1 ^ 2 = ks * r1) (e2 : c2 ^ 2 = ks * r2) :
    c1 = c2 * Real.sqrt (r2 / r1) := by
  rw [← Real.sqrt_sq hc1, ← Real.sqrt_sq hc2, e1, e2, ← Real.sqrt_mul (by positivity)]
  congr 1
  field_simp

end OUT1_MUTATE
