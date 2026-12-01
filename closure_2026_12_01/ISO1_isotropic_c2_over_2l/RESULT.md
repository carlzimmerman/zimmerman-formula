# ISO1 RESULT: is there an isotropic principle that gives a0 = c^2 / (2 l), l = c / sqrt(G rho)?

**Overall word: HALF ONLY: THE LENGTH IS NOT ISOTROPIC.** Split premise A as a0 = f c^2 / L with L = c / sqrt(lambda G rho).
It needs f = 1/2 and lambda = 1.

- **The factor 1/2 has an isotropic reason.** A body that starts from rest and reaches speed c over a distance L at
  constant acceleration has a = c^2 / (2 L). That is plain kinematics: no mass, no horizon, no preferred direction.
- **The length has none.** Ten isotropic dynamical lengths of a uniform medium were tested: Poisson, Jeans (reduced and
  wavelength), free-fall, Gauss-ball tidal, de Sitter, Einstein static, Schwarzschild ball, Raychaudhuri and the Einstein
  equation. Every one has lambda = rational x pi^(+-1): 4 pi, 1 / pi, 32 / (3 pi), 4 pi / 3, 8 pi / 3, 8 pi.
  lambda = 1 comes only from writing c / sqrt(G rho) by dimensional analysis, or from counting Poisson's source per unit
  solid angle. The first is premise A itself; the second is the unit convention of PEV1 Q0 and K275.

So premise A's 1/2 can be given an isotropic reading, but its length cannot. Over every admissible pair, kappa^2 has an
odd pi-degree (-3, -1, 1, 3), so none is 1/2.

Criteria: CRITERIA.md, frozen and committed alone (9ab7988636) before any script; sha256 in CRITERIA_SHA256.txt. No
amendments. Script iso1.py; output iso1.out / .json, exit 0. MUTATE run iso1_MUTATE.out / .json exits 1 as required.
Lean ISO1.lean compiles (compile.txt, exit 0); ISO1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Part L: lengths (word NO ISOTROPIC LENGTH c/sqrt(G rho))

| length | lambda | pi-degree |
|---|---|---|
| Poisson; reduced Jeans 1/k_J; Einstein static radius | 4 pi | +1 |
| Jeans wavelength 2 pi / k_J | 1 / pi | -1 |
| free-fall c t_ff | 32 / (3 pi) | -1 |
| Gauss-ball tidal | 4 pi / 3 | +1 |
| de Sitter radius; Schwarzschild ball | 8 pi / 3 | +1 |
| Raychaudhuri (w = -1); Einstein equation | 8 pi | +1 |
| dimensional c / sqrt(G rho) (not in any equation; premise A) | 1 | 0 |
| per-steradian Poisson (unit convention) | 1 | 0 |

Every isotropic equation that a uniform density enters carries the full solid angle, 4 pi, from Gauss's law. Or it
carries pi from a period or a wavelength, as in the Jeans wavelength and the free-fall time. Dividing that 4 pi out
amounts to measuring flux per steradian. That is a change of units for G, and PEV1 showed it shifts every row's
pi-degree together.

## Part F: factors (word ISOTROPIC 1/2 FACTOR EXISTS)

| factor | f | admissible? |
|---|---|---|
| F1 uniform acceleration from rest to c over L | 1/2 | yes |
| F2 Rindler horizon at L; F3 circular motion at c | 1 | yes |
| F4 Gibbons-Hawking / Unruh | 2 pi, 1 / (2 pi) | yes |
| F5 surface gravity, F6 escape speed | 1/2 | no: needs a mass, and an isotropic mass is (4 pi / 3) rho R^3 |
| F7 photon sphere | 1/3 | no: needs a mass |
| F8 direction averages (one-sided flux 1/4 gives f = 1/2) | 1/2, 1/sqrt2, 1/sqrt3, 1/sqrt6 | no: needs movers; a w = -1 vacuum has none |

## Admissible pairs inside the window

The canonical 2 sigma window [0.227, 0.607] holds 0.282, 0.293, 0.326, 0.461 and 0.564. All are pi-odd. Two are not on
ELM1's list: 0.282 = 1 / (2 sqrt pi), from the Jeans wavelength with F1, and 0.293, from free-fall with / 2 pi, where
kappa^2 has pi-degree -3. 0.461 is again the de Sitter / Gibbons-Hawking value. These belong to the pi-odd menu ELM1 already
reported, and none is proposed.

## What this means

- Premise A is now pinned to one ingredient. The 1/2 has a clean isotropic reading, uniform acceleration to c, so the
  factor needs no horizon and no cube. The only ingredient with no physical source is the length c / sqrt(G rho), with
  no 4 pi.
- That length appears in no isotropic equation of motion or field equation for a density. Obtaining it requires either
  writing it down by dimensional analysis, or measuring the source per steradian.
- The remaining route to 1/2 by deduction is therefore a reason to measure the vacuum's gravitational source per unit
  solid angle. Every candidate so far turned out to be a unit convention (PEV1, K275). The measurement route still needs
  a0 to about 2.8 %.

## Checks

- Known answers KA1-KA5 pass:
  - de Sitter lambda = 8 pi / 3 and Poisson lambda = 4 pi;
  - free-fall lambda = 32 / (3 pi);
  - F1 algebra;
  - numerical direction averages 1/2, 1/3 and one-sided 1/4;
  - dimensional length with F1 = ELM1's c7.V2 = 1/2.
- Twins bite:
  - TW1 (per-steradian length treated as dynamical) changes the word to ISOTROPIC PRINCIPLE GIVES c^2/2l.
  - TW2 (vacuum movers plus the dimensional length treated as dynamical) changes it the same way.
  - TW3 (Poisson 4 pi -> 1) changes it the same way.
- Lean: F1 (c^2 = 2 a L gives a = c^2 / (2 L)); (1/4) q pi is never 1/4 for rational q (irrational_pi); and
  (4 pi) / (4 pi) = 1.

## Limits

- The lengths are a list of the standard isotropic dynamical lengths, with GR + rho covered more widely by PID1's 84
  constructions. A non-standard isotropic equation in which G rho appears without 4 pi is not ruled out. It would have
  to come with its own reason for dropping Gauss's solid angle.
- F1 is admissible as kinematics. Nothing here says why the a0 sector should be "the acceleration that reaches c over L".
  That is a reading, not a mechanism.

## Register

Row K856 (family PS, class menu with the five admissible window values, half 0) is appended to
kappa_attempts_register.csv in a separate commit.
