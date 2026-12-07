# A0ZB4: why do the MUSE-DARK galaxies sit below the a0 law in A0ZB3?

**Question.** A0ZB3 found the halo-free MUSE-DARK data sit below every a0(z) branch; flat a0 would need a0 x 0.70. This lane
asks which of three causes is responsible: pressure support (the asymmetric-drift correction), a miscalibrated baryon mass
(IMF, H2 scaling), or a genuinely lower a0. It uses two splits proposed by the outside model Neon: by v/sigma, and by the
shape of the a0 residual against g_obs / g_b. It uses A0ZB3's data and construction only. The criteria, including
planted-world tests of whether each split can recover a known cause, were frozen first.

**Answer.**
- **UNDECIDED, for every branch and footing.** The planted-world tests failed. A planted 30 % drift error was recovered
  only 14 % of the time. A planted pure a0 offset was mistaken for a mass error 27 % of the time. Neither split may
  attribute the gap.
- **Information, not graded.** The gap depends strongly on v/sigma:
  - rotation-dominated discs (v/sigma ~ 3) sit ABOVE flat a0 (+0.15 dex);
  - pressure-dominated ones (v/sigma ~ 0.8) sit 0.28 dex below.
  - The deficit lives where the pressure correction dominates, and it is too large for a 30 % drift-coefficient error.

Adopts nothing. Details: `RESULT.md`. Lean: `A0ZB4.lean` exit 0, `A0ZB4_MUTATE.lean` exit 1.
