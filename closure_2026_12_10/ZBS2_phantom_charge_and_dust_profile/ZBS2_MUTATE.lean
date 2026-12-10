-- ZBS2 MUTATE (planted false): law taken off the clock (|grad Phi - grad chi|^2): the Noether charge is the dust term
-- only, KN = -c, while the Phi equation still carries the law term b. The identity claimed below is false.
theorem poisson_source_is_charge_off_clock (lapPhi b c k KN : Int)
    (hPhi : lapPhi - b + c = k) (hN : KN = -c) : lapPhi = k + KN := by omega
