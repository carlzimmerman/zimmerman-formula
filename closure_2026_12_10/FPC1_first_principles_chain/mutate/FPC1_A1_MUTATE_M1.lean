import ELV1.Bianchi
/-! FPC1 A1 MUTATE A1-M1 (must FAIL to compile): Friedmann with 4 pi/3 in place of 8 pi/3, from Einstein's equation
    G^{mu nu} = 8 pi G T^{mu nu} on flat FRW. The proof script is A1-T1's, unchanged. Information only. -/
open Real ELV1.FRW
theorem FPC1_A1_M1_false {a a' a'' ρ p : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t) {G : ℝ}
    (hE : ∀ y μ ν, Gup a y μ ν = (8 * π * G) * TT a ρ p (y 0) μ ν) (t : ℝ) :
    (a' t / a t) ^ 2 = 4 * π * G / 3 * ρ t := by
  have h := hE (fun _ => t) 0 0
  rw [ELV1.FRW.einstein ha hda hda'] at h
  have h00 : TT a ρ p t 0 0 = ρ t := congrFun (TT00 a ρ p) t
  simp only [GT, ite_true] at h
  rw [h00] at h
  have hx := (ha t).ne'
  rw [div_pow]
  field_simp
  field_simp at h
  linarith
