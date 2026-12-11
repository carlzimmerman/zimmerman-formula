import BHS1.Covariant

/-! BHS1 A5 MUTATE twin: each statement below is FALSE and must fail to compile (exit 1). -/

namespace BHS1.A5.Mutate
open BHS1.A5

/-- (M-a) F(0) = 3/7 != 0: the metric equation picks up -(g/2)(-gam F(0)) and must not vanish. -/
theorem mutA (s M Lam mu gam K : ℝ) (hs : s ^ 2 = 1) (W F : ℝ → ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 3 / 7)
    {x : X} (hx : x ∈ D (US M Lam)) (b c : Fin 4) : Eg (vS s M Lam) Lam mu gam K W F b c x = 0 := by
  simp only [Eg, sds_einstein hs hx, Q_one, Pi_zero, hW0, hF0]; simp

/-- (M-b) wrong f: v built with 3 Lam/2 while the equation carries Lam. -/
theorem mutB (s M Lam : ℝ) (hs : s ^ 2 = 1) {x : X} (hx : x ∈ D (US M (3 * Lam / 2))) (b c : Fin 4) :
    Ein (vS s M (3 * Lam / 2)) Lam b c x = 0 := by
  rw [Ein_cf (v1 := v1S s M (3 * Lam / 2)) (v2 := v2S s M (3 * Lam / 2)) isOpen_US (fun r hr => US_ne hr)
    (fun r hr => v_hasDeriv hr) (fun r hr => v1_hasDeriv hr) Lam hx]
  have hr := US_ne hx.1
  have h1 := I1 hs hx.1
  have h2 := I2 hs hx.1
  have h3 := I3 hs hx.1
  have k0 := hw0 (M := M) (Lam := Lam) hr
  have k2 := hw2 (M := M) (Lam := Lam) hr
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Ecf, Matrix.cons_val] <;>
    first
    | ring1
    | (field_simp; ring1)
    | linear_combination k0 - h1

end BHS1.A5.Mutate
