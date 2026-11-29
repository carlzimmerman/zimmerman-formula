# AMW1 AMENDMENT A1 (written while amw1_arith.py runs for the first time, before any of its output was read)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

1. **B1 verdict, where G3 can be read.** The criteria say "CLOSED if G3 fires at 60 r_M". No hot-gas measurement exists at
   60 r_M (BR: the missing 1.4e11 Msun is "likely" at 400-500 kpc, unmeasured). G3 is therefore read where gas is measured:
   ZH at 196 kpc and BR at 250 kpc (about 20-30 r_M for the matched-mass cells). B1 per side: **CLOSED** if G3 fires at both
   measured radii, or the side's G4 fires; **OPEN** if G3 fires at neither; **PARTLY OPEN** otherwise. The need at 60 r_M
   and its ratio to the measured gas at 250 kpc (a lower bound on the gas there) are reported, never graded. B1 never sets
   the label (section 6 of the criteria: B2 does); it is reported with it.
2. **Bracket fits** (mu-bracket, bins 1-14 + 2-halo) use a 0.1 grid then Nelder-Mead; the frozen 0.05 grid + Nelder-Mead
   is kept for the primary fit, which alone is jackknifed.
3. The script computes form B's own R200c by a vectorised bisection (same definition as frozen).
