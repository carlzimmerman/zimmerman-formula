import BHS1.Variations

/-! BHS1 A6 MUTATE twin: each statement below is FALSE and must fail to compile (exit 1). The proofs are A6's own,
copied verbatim. -/

namespace BHS1.A6.Mutate
open Real BHS1.A5 BHS1.A6

/-- (M-a) Jacobi with the wrong sign: d sqrt(-g) = +(1/2) sqrt(-g) g_nm dG^mn. -/
theorem mutA (G E : M4) (hd : det4 G < 0) :
    HasDerivAt (fun ε => Sg (lineM G E ε)) ((1 / 2) * Sg G * ∑ m, ∑ n, gl G n m * E m n) 0 := by
  have h0 : lineM G E 0 = G := by funext a b; simp [lineM]
  have hpos : 0 < -det4 G := by linarith
  have hq : -det4 (lineM G E 0) ≠ 0 := by rw [h0]; exact hpos.ne'
  have hs : Real.sqrt (-det4 G) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hn : HasDerivAt (fun ε => -det4 (lineM G E ε)) (-∑ a, ∑ b, cof G a b * E a b) 0 := (det_line G E).neg
  have hs' : HasDerivAt (fun ε => Real.sqrt (-det4 (lineM G E ε)))
      ((-∑ a, ∑ b, cof G a b * E a b) / (2 * Real.sqrt (-det4 (lineM G E 0)))) 0 := hn.sqrt hq
  have h1 : HasDerivAt (fun ε => (Real.sqrt (-det4 (lineM G E ε)))⁻¹)
      (-((-∑ a, ∑ b, cof G a b * E a b) / (2 * Real.sqrt (-det4 (lineM G E 0)))) /
        Real.sqrt (-det4 (lineM G E 0)) ^ 2) 0 := hs'.inv (by rw [h0]; exact hs)
  unfold Sg
  refine h1.congr_deriv ?_
  rw [h0]
  have hsq : Real.sqrt (-det4 G) ^ 2 = -det4 G := Real.sq_sqrt hpos.le
  have hd' : det4 G ≠ 0 := hd.ne
  have key : ∑ m, ∑ n, gl G n m * E m n = (∑ a, ∑ b, cof G a b * E a b) / det4 G := by
    simp only [gl, Finset.sum_div]
    exact Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => by ring
  rw [key]
  set sc := ∑ a, ∑ b, cof G a b * E a b
  set q := Real.sqrt (-det4 G)
  have hdq : det4 G = -q ^ 2 := by rw [hsq]; ring
  rw [hdq]
  have hq0 : q ≠ 0 := hs
  fs_close

/-- (M-b) the gamma_L term of the P variation with the wrong sign. -/
theorem mutB (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (j : Jet) (hP : j.P = 0) (hdP : j.dP = 0) (c : Fin 4) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jP j c ε))
      (Sg j.G * (∑ b, j.G c b * j.A b + j.lam * j.nu c +
        -gam * dF0 * ((∑ a, ∑ b, j.G a b * j.Gm c a b) + ∑ b, j.G c b * j.A b))) 0 := by
  have hfun : ∀ ε, Ldens mu gam K W F (jP j c ε) = Sg j.G * (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K) +
      ε * (∑ b, j.G c b * j.A b) - W (K * Real.sqrt (ε ^ 2 * j.G c c)) - gam * F (ε * piC j c) +
        j.lam * (ε * j.nu c)) := by
    intro ε
    unfold Ldens
    rw [PA_jP, Pn_jP, Pi_jP j hdP, nP_jP]
    rfl
  have hFc : HasDerivAt (fun ε => F (ε * piC j c)) (dF0 * (1 * piC j c)) 0 :=
    (by simpa using hF : HasDerivAt F dF0 ((0:ℝ) * piC j c)).comp (0:ℝ) ((hasDerivAt_id' 0).mul_const (piC j c))
  have h := (((((hasDerivAt_const (0:ℝ) (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K))).add
    ((hasDerivAt_id' 0).mul_const (∑ b, j.G c b * j.A b))).sub (W_sqrt hW K (j.G c c))).sub
      (hFc.const_mul gam)).add (((hasDerivAt_id' 0).mul_const (j.nu c)).const_mul j.lam)).const_mul (Sg j.G)
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => hfun ε)).congr_deriv ?_
  simp only [piC]; ring

end BHS1.A6.Mutate
