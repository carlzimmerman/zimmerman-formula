import ELV1.Bianchi
/-! FPC1 A1 MUTATE A1-M2 (must FAIL to compile): "rho_Lambda constant" claimed for a component with pressure 0
    instead of -rho, the rest separately conserved. The proof script is ELV1's `lambda_const_of_einstein`, unchanged.
    Information only. -/
open ELV1.FRW DRV1
theorem FPC1_A1_M2_false {a a' a'' ρL ρL' ρm ρm' pm : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t) (hρm : ∀ t, HasDerivAt ρm (ρm' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν = k * TT a (fun t => ρL t + ρm t) (fun t => 0 + pm t) (y 0) μ ν)
    (hm : ∀ x ν, divT a ρm pm x ν = 0) : ∀ t, ρL t = ρL 0 := by
  have htot := (conservation_iff ha hda (fun t => (hρL t).add (hρm t))).mp
    (conservation_of_einstein ha hda hda' hk hE)
  have hmat := (conservation_iff ha hda hρm).mp hm
  have h0 : ∀ t, HasDerivAt ρL 0 t := by
    intro t
    have e : ρL' t = 0 := by
      have h1 := htot t; have h2 := hmat t
      simp only [Pi.add_apply] at h1
      linear_combination h1 - h2
    rw [← e]; exact hρL t
  exact rho_const_of_bianchi h0
