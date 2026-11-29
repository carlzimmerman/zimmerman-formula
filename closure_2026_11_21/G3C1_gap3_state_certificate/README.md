# G3C1: Lean certificate of the state of gap 3 (2026-11-23)

Scratch lane, untracked (commit freeze until Gaia DR4). It certifies algebra and printed graded numbers, not any
simulation. The theory is NOT closed: kappa = 1/2 enters as a hypothesis (FITTED), and gap 3 is open at dwarf masses.

- `G3C1.lean`: 12 theorems, no `sorry`; compiles with exit 0 (`compile.txt`), built from `fable_independent_2026/lean_2026`
  with `lake env lean`.
- `G3C1_MUTATE.lean`: claims one mass-independent gain lifts the 9.0 dwarf to 0.794 and keeps the 10.45 giant at or
  below 1.26; it fails with exit 1 (`compile_MUTATE.txt`), as it should.

What it certifies (T1-T6 in the file header):
- the law's held-charge fraction X(x) obeys X^2 + X = x^2, and is positive and strictly increasing;
- with R_k proportional to M^(1/3) and r_M to M^(1/2), x_k falls with mass, so the law's demand per baryon is larger for
  lighter galaxies, and a same-at-every-mass delivered charge gives a strictly smaller D for dwarfs (DRQ1's structural
  reading);
- no mass-independent gain meets both the dwarf floor and the giant ceiling on DRQ1 / CLA2's numbers (SNK1's route), and
  SNK1's lowest eps-0.5 giant gain oversupplies even on its own lower 10.45 reference;
- the identity Lambda = 32 pi a0^2 / c^4 at kappa = 1/2;
- (T7, added after EFD1) the small-scale boost that delivers dwarfs oversupplies giants, and the smaller boost already
  breaks the Lyman-alpha forest gate by thousands.

Lanes whose results it rests on (each re-run by the lead from a copy, outputs identical): CLA2, CLA3, CLA4, DRQ1, ESW1,
SNK1, EFD1 (closure_2026_11_21/). ATR1 stopped at step 0 (ALREADY CLOSED by closure_2026_11_22 HRE1/HRE2/SKE1).

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
