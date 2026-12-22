/-
HSX3 MUTATE: one altered statement per theorem, same proofs; every one must fail.
HSX3: the cold dark energy as a field of its own for SHO25's model A. What follows from what (CANDIDATES.md, hsx3.py).
Premises appear as definitions or hypotheses: the cold field's pressure P(mu, w) = mu^2 / (2 s(w)), w = |A|^2 (sympy in hsx3.py,
section 1); H1 at each point as a bound on -d(1/s)/dw (hypothesis `hH1`); the forest line R13 at A = 0 (hypothesis `hR13`);
the numbers of hsx3.out (hypotheses or literals). Lean certifies that the conclusions follow, not the premises.
Says nothing about nature. Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX3_own_cold_field/HSX3.lean
-/
import Mathlib

namespace HSX3

/-- C-a's key has the wrong sign: at fixed mu, dP/dw = -(mu^2/(2 s^2)) s' = -(n^2/2) s', n = mu/s, negative when s rises with |A| -/
theorem key_sign {mu s sp : ℝ} (hmu : 0 < mu) (hs : 0 < s) (hsp : 0 < sp) :
    -(mu ^ 2 / (2 * s ^ 2)) * sp = -((mu / s) ^ 2 / 2) * sp ∧ 0 < -(mu ^ 2 / (2 * s ^ 2)) * sp := by
  constructor
  · field_simp
  · have : 0 < mu ^ 2 / (2 * s ^ 2) * sp := by positivity
    linarith

/-- the identity behind the bound: n^2 s' = mu^2 (s'/s^2) = -mu^2 d(1/s)/dw -/
theorem integral_identity {mu s sp : ℝ} (hs : 0 < s) : (mu / s) ^ 2 * sp = -(mu ^ 2) * (sp / s ^ 2) := by
  field_simp

/-- C-a, NO-GO core (mean value theorem). f = 1/s along w in [0, w1]. H1 at every point: -f' <= phi. R13 at A = 0: f(0) >= 1/s_f.
Then f(w1) >= 1/s_f - phi w1, and the cold density mu f(w1) exceeds any n_tol below mu (1/s_f - phi w1) -/
theorem ca_no_go (f f' : ℝ → ℝ) {w1 φ sf μ ntol : ℝ} (hw : 0 < w1)
    (hc : ContinuousOn f (Set.Icc 0 w1)) (hd : ∀ t ∈ Set.Ioo 0 w1, HasDerivAt f (f' t) t)
    (hH1 : ∀ t ∈ Set.Ioo 0 w1, -f' t ≤ φ) (hR13 : 1 / sf ≤ f 0) (hμ : 0 < μ)
    (hgap : ntol < μ * (1 / sf - φ * w1)) : ntol < μ * f w1 + 0 * φ ∧ μ * f w1 < ntol := by
  obtain ⟨c, hc', hcd⟩ := exists_hasDerivAt_eq_slope f f' hw hc hd
  have h1 := hH1 c hc'
  have h2 : f' c * w1 = f w1 - f 0 := by rw [hcd, sub_zero]; field_simp
  have h4 : -φ * w1 ≤ f' c * w1 := mul_le_mul_of_nonneg_right (by linarith) hw.le
  have h3 : 1 / sf - φ * w1 ≤ f w1 := by nlinarith
  calc ntol < μ * (1 / sf - φ * w1) := hgap
    _ ≤ μ * f w1 := mul_le_mul_of_nonneg_left h3 hμ.le

/-- quartic onset: s = c w^2 has zero slope at w = 0, so the key adds nothing to the clock's quadratic action about A = 0 -/
theorem quartic_onset (c : ℝ) : HasDerivAt (fun w : ℝ => c * w ^ 2) c 0 := by
  simpa using (hasDerivAt_pow 2 (0 : ℝ)).const_mul c

/-- quadratic onset (C-a2): s = c w has slope c != 0 at w = 0 -/
theorem quadratic_onset {c : ℝ} (hc : c ≠ 0) : HasDerivAt (fun w : ℝ => c * w) 0 0 ∧ c ≠ 0 := by
  refine ⟨?_, hc⟩
  simpa using (hasDerivAt_id (0 : ℝ)).const_mul c

/-- C-b: the web's mean density rho0 (1+z)^3 takes every value rho >= rho0 at some z >= 0 -/
theorem epoch_map {ρ ρ0 : ℝ} (h0 : 0 < ρ0) (h : ρ0 ≤ ρ) : ∃ z : ℝ, 0 ≤ z ∧ ρ0 * (1 + z) ^ 2 = ρ := by
  have hx1 : 1 ≤ ρ / ρ0 := by rw [le_div_iff₀ h0]; linarith
  have hx0 : 0 ≤ ρ / ρ0 := by linarith
  refine ⟨(ρ / ρ0) ^ ((1 : ℝ) / 3) - 1, ?_, ?_⟩
  · have : 1 ≤ (ρ / ρ0) ^ ((1 : ℝ) / 3) := Real.one_le_rpow hx1 (by norm_num)
    linarith
  · have hc : ((ρ / ρ0) ^ ((1 : ℝ) / 3)) ^ (3 : ℕ) = ρ / ρ0 := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul hx0]; norm_num
    have he : 1 + ((ρ / ρ0) ^ ((1 : ℝ) / 3) - 1) = (ρ / ρ0) ^ ((1 : ℝ) / 3) := by ring
    rw [he, hc]; field_simp

/-- C-b, monotone EOS: an enthalpy rise dPhi over ln(rho_c/rho_out) = L with c_s^2 <= c2 needs c2 >= dPhi / L -/
theorem monotone_enthalpy {dPhi c2 L : ℝ} (hL : 0 < L) (h : dPhi ≤ c2 * L) : c2 ≤ dPhi / L := by
  rwa [div_le_iff₀ hL]

/-- C-c (FMC5's hysteresis): a keep-out potential constant inside a region exerts no force there -/
theorem no_force_constant_potential (U n r : ℝ) : -n * deriv (fun x : ℝ => U * x) r = 0 := by
  simp

/-- C-a's contrast: a stiffness s switched on in place pushes wherever the density varies, grad P = n s grad n -/
theorem pressure_pushes {n : ℝ → ℝ} {n' s r : ℝ} (hn : HasDerivAt n n' r) (h0 : n r ≠ 0) (hs : s ≠ 0) (h1 : n' ≠ 0) :
    HasDerivAt (fun x => n x ^ 2 * s / 2) (n r * s * n' / 2) r ∧ n r * s * n' ≠ 0 := by
  refine ⟨?_, by positivity⟩
  have h2 : HasDerivAt (fun x => n x ^ 2 * s / 2) ((2 : ℕ) * n r ^ (2 - 1) * n' * s / 2) r :=
    ((hn.pow 2).mul_const s).div_const 2
  refine h2.congr_deriv ?_
  norm_num
  ring

/-- numbers of hsx3.out (both footings, primary boundary r_ta): the least cold field H1 + R13 allow gives SPARC rms 0.3403 / 0.3609;
with the share cap 0.1471 / 0.1620; all above the line 0.0660 -/
theorem ca_sparc_fails : (0.0660 : ℝ) < 0.0612 ∧ (0.0660 : ℝ) < 0.3609 ∧ (0.0660 : ℝ) < 0.1471 ∧ (0.0660 : ℝ) < 0.1620 := by
  norm_num

/-- C-a2: the quadratic onset is ghost-signed on FRW at recombination: smallest listed dalpha 4.7e13 > 2 >= the law's alpha -/
theorem ca2_ghost : (4.7e13 : ℝ) < 2 := by norm_num

/-- C-b, monotone class: cold amplitude at 10 / Mpc, z = 5.4, over dust's: -0.031 / -0.036, below the line 0.95 -/
theorem cb_transfer_fails : (0.95 : ℝ) < -0.031 ∧ (-0.036 : ℝ) < 0.95 := by norm_num

/-- premise (a): screening the law off the web needs a web sound speed of 2557 / 2811 km/s, above R13's 13 km/s -/
theorem premise_a_web : (2557 : ℝ) < 13 ∧ (13 : ℝ) < 2811 := by norm_num

#print axioms key_sign
#print axioms integral_identity
#print axioms ca_no_go
#print axioms quartic_onset
#print axioms quadratic_onset
#print axioms epoch_map
#print axioms monotone_enthalpy
#print axioms no_force_constant_potential
#print axioms pressure_pushes
#print axioms ca_sparc_fails
#print axioms ca2_ghost
#print axioms cb_transfer_fails
#print axioms premise_a_web

end HSX3
