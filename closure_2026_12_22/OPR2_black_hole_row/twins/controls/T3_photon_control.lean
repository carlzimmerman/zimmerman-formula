import OPR2_Main
/-! Control: the same text unaltered; it must compile. Information only; adopts nothing; moves no gate word. -/
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
example (s M Lam : ℝ) (hs : s ^ 2 = 1) (x : BHS1.A5.X) (hx : x ∈ D6 (BHW1.UW M Lam)) (hc : Real.cos (x 2) = 0)
    (kT kP : ℝ) (hk : kT ≠ 0)
    (h : (∑ b, ∑ c, g (vS s M Lam) b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0) ∧
      ∀ a, ∑ b, ∑ c, Gam (vS s M Lam) a b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0) : x 1 = 3 * M :=
  ((photon_sphere s M Lam hs x hx hc kT kP hk).mp h).1
