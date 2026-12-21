# NO-SELECTION (A, global constraints), NO-SELECTION (B, logarithms)

**A.** The published constraints do weigh empty space, but the law hardly enters. The average is ruled by ordinary mass, not by a0. It gives a negative or zero dark energy, or, with
one disputed choice, a positive one that has the right size only if cosmic history ends about now.
**B.** If one hidden scale makes both a0 and the dark energy, the logarithm cancels out of kappa. What is left is a coupling and a number of the hidden sector, both free.
34 trials, two of them repeats. kappa = 1/2 stays FITTED. Information only; adopts nothing. Not blind.

## 1. K206's number

It holds as a number, and it is not the main obstacle.
- Own path (linear power spectrum, adopted law): the law's average falls short by 4.0 to 6.2 powers of ten, depending on whether the cosmic field is taken as the source of the
  law or as the total pull. With all matter in galaxies and the field followed to 1 Mpc: 5.1. K206 said five.
- The reason is that the average field of the universe is weak (about 0.01 a0), not only that galaxies fill little space.
- K206 compared sizes and left out the matter term. In sequestering the average also contains -rho_m/4. That term is about 1000 times the law's term even in the most generous case, and it is **negative**.

## 2. A: candidates

F = V - 2P is the law's Lagrangian function, p the extra pull, P its integral. kappa^2 = 8 pi/V. Schemes and ids are in `PRIOR.md`.

| id | average | kappa canonical / alt | killed by |
|---|---|---|---|
| A1 | sequestering, whole matter sector | none (V = -29) | negative; needs a universe that ends |
| A2 | total action averages to zero, L_m = 0 | none (V = -59) | negative |
| A3 | law alone, over volume | 55 / 46 | MISS, weak cosmic field |
| A4 | law alone, weighted by its own field energy | 4e-6 / 3e-6 | MISS, ruled by the surfaces of stars |
| A5 | law alone, weighted by the cold component | 79, 11, 4.3 / 66, 9.2, 3.5 (dwarf, galaxy, cluster) | MISS, depends on the object |
| A6 | horizon volume, static observers | 4.98 / 4.12 | MISS; V = 0 also solves it; observers at rest in the cosmos feel no pull there and get V = 0 |
| A7 | a0 itself a global variable | free | V is an input, and a0 comes out near 1e-14 m/s^2 |
| A8 | local four-form versions | free | flux ratio (repeat of K279, K303) |
| A9 | whole future | none (V to 0) | no dark energy |
| **R1** | A2 with L_m = -rho_m, history ends today | **0.613 / 0.507** | see below |
| R2 | R1, only baryons as particles | none (V = -41) | negative |
| R3 | A6 with the RAR kernel | 5.84 / 4.83 | MISS |
| R4 | A6 with the trace | 12.5 / 10.3 | MISS |
| R7 | R1 ending at a = 0.8, 1.2, 1.5, 2 | 0.54, 0.69, 0.84, 1.16 / 0.45, 0.57, 0.69, 0.96 | depends on the end of the universe |
| R8 | a pure number C allowed in the constraint | every value | free |
| R11 | A6 with a level L a0 | free | needs L above 3 |

**R1 is not a hit.**
1. It says dark energy = half the average matter density over all of history. a0 is not in it. "kappa" is there the measured a0 (0.59 on the record's scale) divided by that density.
2. The size is right because today's matter density is near the dark energy density, and history was cut today. At a = 2 it has left the window on canonical.
3. The paper that proposes the constraint takes L_m = 0 for matter, which gives A2: negative. With the cold dark energy as a field fluid (R2) it is negative again.
4. It was written down after the average had been seen.

A1 and A2 use the observed expansion history. A universe with the negative constant they give would have another history, so their sizes are indicative; the signs are not affected.
None of these schemes makes Newton's constant drift, since the global variables are constant. Local tests are not touched.

## 3. A: the general statement

Class: <alpha V + C + f(state)> = 0, with any normalised average (any weight), alpha and C pure numbers.

1. alpha = 0: V is not seen (`constraint_blind`).
2. alpha not 0: V = -(C + <f>)/alpha (`constraint_fixes_V`).
3. **C allowed:** every kappa occurs (`constant_every_kappa`). C is what the constraint assigns to empty space, put in by hand.
4. **C forbidden:** kappa is a function of cosmic data and a0 only, so **yes, there is a prediction**. But if |f| <= eps everywhere, kappa^2 >= 8 pi |alpha|/eps (`weak_field_bound`).
   With the law alone that is A3. With matter, the value follows the matter density averaged up to the end of time.
5. **The whole future:** if the average of f thins out to zero, V goes to -C/alpha. With C = 0 there is no dark energy; with C free every kappa is reached
   (**main theorem A**, `global_constraint_dichotomy`; `matter_dilutes` gives the premise for mass that thins out).
6. For any constraint O(V, state), linear or not: if one V serves every history, an empty one included, then O(V, empty) = 0 (`universal_is_empty_value`). So a constant that does not depend on
   history contains no cosmic datum. It is what the constraint says about empty space.

In short: a global constraint gives a kappa that depends on history, or one that was written into it. A6 is the one case found with neither (its state depends on V, so it lies outside points 1 to 5).
It gives a pure number, and it misses: kappa^2 >= 3 pi/2 for any law whose pull stays below a0 (`horizon_volume_bound`).

## 4. B: candidates

| id | setup | kappa canonical / alt | killed by |
|---|---|---|---|
| B1 | hidden confining sector, coupled to the square of the pull | none | mu falls with the pull, no law (main theorem B); energy negative |
| B2 | scale-invariant field, one log | none | V < 0 at every stable point (`log_vacuum_wrong_sign`) |
| **B3** | phonon of a hidden condensate, a0 = alpha^3 Lam^2/M_P | 5.01 alpha^3/sqrt(c_rho) | alpha and c_rho free |
| B4 | field of mass sqrt(a0 M_P), energy with ln(M_P^2/m^2) | 10.6 / 8.80 at xi = 1 | mass free, needs xi near 450 |
| B5 | V = b ln(Planck acceleration/a0) | 0.420 / 0.348 at b = 1 | b free; repeat of SHO26's example |
| B6 | V = ln(horizon entropy) | 0.299 / 0.247 | MISS, no action; a log term in the entropy shifts the energy by 1e-120 |
| B7 | order-one coupling of the pull to a hidden current | none | responds at 1e31 a0 |
| R5 | B3, conformal coupling alpha^2 = 1/6 | 0.341 / 0.282 at c_rho = 1 | c_rho free; MISS at 1 |
| R6 | coupling linear in the pull | free | a law is allowed, but the bare term must be cancelled exactly, and the level and the energy are two numbers |
| R9 | B2 with two loops | free | V > 0 needs D > 8 V/chi^4: couplings of equal order, loop series not under control |
| R10 | B3 with supersymmetry setting the zero, c_rho > 0 | free | alpha free; any breaking elsewhere above a meV swamps it |
| R12 | B3 inside A1 | none | the average removes the hidden energy too (`sequester_removes_hidden`): A1 and B exclude each other |
| R13 | V's log follows the expansion rate | free | drift is small, 0.4 per cent since redshift 2; b still free |

**Can hbar enter only through a logarithm?** Not in kappa, if one scale makes both. With a0 = ca Lam^2/M_P and rho = cr Lam^4, kappa^2 = 8 pi ca^2/cr. The scale and its logarithm drop out
(`one_scale_log_drops`). A kappa that still depends on ln = 142 needs a second input beside that scale: its coefficient b, which no symmetry found here sets (`log_every_kappa`).

**Is there a healthy setup with both from one scale?** B3 has the right structure and the right size: sqrt(a0 M_P) = 0.77 meV against 2.24 meV for the dark energy, so V = 72 is their ratio to
the fourth power. Two things fix the number: the coupling to matter alpha (`one_scale_every_kappa`; kappa = 1/2 needs 0.46 at c_rho = 1) and the energy number c_rho. The known way to weigh the
hidden vacuum, the trace anomaly, gives the negative sign for a QCD-like sector. Supersymmetry gives the positive sign and fails on the visible world. I did not test B3's stability, its cold
component or the Solar System; its extra pull keeps growing at strong field, so it needs a screen.

**Main theorem B** (`ground_state_mu_falls`). Premises: the hidden sector sits in its state of least energy, and the energy of every trial state is linear in the square of the pull. Conclusion: mu never rises
with the pull. This covers strongly coupled sectors. It does not cover coupling linear in the pull (R6), excited states, or a static state that is not a minimum.

## 5. Trials

34 in the script: 18 in round 1, 16 in rounds 2 to 4 (A5 counts three times, R7 four times). A8 and B5 are repeats. Swing total before this round 344, with this lane 378; other lanes not included.
In the window on at least one footing: four, R1 and three of R7. They are one formula cut at different times, and a0 is not in it. No evidence.

## 6. Certified and not certified

- `SHO34.lean`: 19 theorems, axioms propext, Classical.choice, Quot.sound only, exit 0. Lean certifies that conclusions follow from premises, not the premises.
- `SHO34_MUTATE.lean`: 17 altered copies, each has an error of its own, exit 1. The two helper lemmas `Avg.const` and `Avg.affine` stay unaltered.
- `sho34.py`: 12 of 12, exit 0, under a second. MUTATE flips the sign of the trace of matter: the A1/A2 check fails, exit 1.
- Not in Lean: the trace formula for the law; the constraints of A1 and A2 (from the papers and by hand); that the static-patch average obeys V <= 4 L sqrt(V/3); all numbers; B3's a0 (from its paper); B4; B6; B7.

## 7. Open

- Constraints whose weight depends on V, as in A6, are not classified. Only one weight and two laws were tried.
- A reason that sets alpha and c_rho together in B3, for instance one symmetry for the coupling and the energy. None found, none excluded.
- The five-dimensional lapse version (2604.08659) was not worked through.
- Literature: a few searches; five papers read in part.
