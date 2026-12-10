import ELV1.FRW

namespace ELV1.FRW
open DRV1

theorem lambda_rho_const_mutant {a a' ρ ρ' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (hρ : ∀ t, HasDerivAt ρ (ρ' t) t) (hcons : ∀ x ν, divT a ρ (fun t => (-1 / 2) * ρ t) x ν = 0) :
    ∀ t, ρ t = ρ 0 := by
  have hc := (conservation_iff ha hda hρ).mp hcons
  have h0 : ∀ t, HasDerivAt ρ 0 t := by
    intro t
    have e : ρ' t = 0 := by have := hc t; simp only [add_neg_cancel, mul_zero, add_zero] at this; exact this
    rw [← e]; exact hρ t
  exact rho_const_of_bianchi h0

end ELV1.FRW
