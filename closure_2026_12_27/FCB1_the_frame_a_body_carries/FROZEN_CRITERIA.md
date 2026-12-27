# FCB1: does a body carry the preferred frame along, and does that save the covariant modified-inertia paper's action? Rules, fixed before the calculation

2026-12-27. The paper is "A local, generally covariant field theory of modified inertia", version 9 (10.5281/zenodo.25697849).
SRM1 (`../SRM1_the_suns_own_motion/RESULT.md`) left one way through: a preferred frame that moves with the Sun. The paper's Sec. 5.2
says that the equation of the frame around a real body is not solved. This lane solves it to leading order and asks whether it helps.

**Not blind.** Hand estimates were made before these rules: a body should carry the frame in proportion to (1 - mu) times its
gravitational binding energy over its rest energy, divided by lambda - 1, and a body that carries its frame fully should lose the law.

## The equation

From the paper's action, at low speed and weak field, with U the local velocity of the frame (a gradient, by its Theorem 2):

- matter: L = (1/2) v^2 - Phi - (1/2)(1 - mu(chi)) |v - U|^2 per unit mass;
- frame: the energy density (lambda - 1) c^2 (div U)^2 / (16 pi G), from the K^2 term with xi = 1; the eta term and the mixing with the metric are
  estimated separately.

Each star counts as one body, with one mu for all its matter, as in SRM1 and in the paper's Sec. 10.

## What is computed

- **A.** The frame around a moving ball, exactly for uniform density, numerically for a star-like density (polytrope n = 3), and the
  speed that is left between body and frame. Checked by a second method.
- **B.** How far gravitation alone, without the matter coupling, carries the frame.
- **C.** The values of lambda - 1 that three demands allow, for the three functions of SRM1, nine memory times from 0 to very long,
  and both a0 values, never pooled:
  - **S, the Sun:** it passes SRM1's test (not FAILS) in a frame at rest with the Galaxy, with the Sun's own carrying counted.
  - **T, a lone star:** a star like the Sun without companions, at the Sun's place in the Galaxy (230 km/s at 8.2 kpc), keeps at least
    half of the extra pull that the law gives it.
  - **G, galaxies** (printed, without a vote): the scale on which matter carries the frame, and what is left for a galaxy.
- **D.** Whether the Sun itself, with its planets, follows the law on its way round the Galaxy in this action, at any lambda - 1.

## Words

- **For C, per function and a0:** NO SETTING WORKS if at every memory time the largest lambda - 1 that S allows is below the smallest
  that T allows by a factor of ten or more. A SETTING WORKS if at some memory time they overlap. CANNOT TELL between.
- **For D:** THE SUN LOSES THE LAW if it keeps less than a tenth of the law's extra pull; KEEPS IT above a half; else CANNOT TELL.
- **FRAGILE** if a word changes when the star is a uniform ball instead of a polytrope, when T asks for a tenth or nine tenths instead
  of half, or when S asks for PASSES instead of not FAILS.

## Checks that must hold, or no word is given

1. The energy with U follows from the paper's action by expansion, not by quotation; at lambda = 1 the frame term vanishes.
2. The exact ball solves the equation and all matching conditions, and agrees with a numerical minimum of the energy.
3. The weak-carrying limit equals the closed form with the binding energy; the strong limit equals a rigid ball.
4. With carrying switched off, SRM1's numbers come back.
5. An independent derivation of A by an agent that has not seen this page's formula agrees within 5 per cent.

## What this cannot say

Leading order in v/c and Phi/c^2; steady motion (the frame settles faster than anything moves, because the paper needs its speed to be at
least that of light); no strong gravity. Nothing about frames other than the paper's khronon.

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED; footings never pooled.
