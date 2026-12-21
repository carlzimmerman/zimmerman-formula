# SHO34 departures

1. Several round 1 numbers were worked out by hand before CANDIDATES.md was written. They are listed there under "known by hand".
2. R1 was written down after round 1 had shown the average matter density (1.12 critical densities). R7 is a scan of R1. Neither is blind.
3. R9's check was changed twice after its first runs. The first couplings (1, 1, D) had no stationary point; the second version of the check compared two sets of couplings and overlooked a
   second stationary point. The final check tests the stated condition at each stationary point. No kappa is involved.
4. Main theorem A first assumed that the integral of f over history stays bounded. That is false for matter, whose integral grows with time. The premise was replaced by "the average
   goes to zero", with `matter_dilutes` for the case of matter.
5. The script was run once with only round 1 in it; `sho34.out` is the final run with all rounds.
