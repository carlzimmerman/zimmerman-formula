# Why the attempts failed, by reason

All 848 register rows were read by script and given one primary reason (`regmap.py`: keyword rules plus hand corrections; row lists in
`map_rows.txt`). Many rows have more than one reason, so the counts are a rough guide, good to perhaps ten per cent. 303 rows are not attempts
(audits, data, Lean bookkeeping, tests that do not see kappa). 545 are.

Notation: kappa^2 = 8 pi/V, V = vacuum energy in units a0^2/(8 pi G). The window 0.47 to 0.71 is V = 49.9 to 113.8.

| reason | rows | argument | premises | loophole |
|---|---|---|---|---|
| F free ratio | 136 | A change of couplings multiplies kappa by any number and leaves every premise true (Lean `orbit_no_selection`) | the theory has such a family of couplings | a premise the change breaks: a symmetry that ties two couplings, or a condition on the vacuum itself. This is the real door |
| P answer put in | 98 | posit, identity, circle or tuned insertion | - | none; not physics |
| M wrong fixed number | 70 | Matching a0 to c H gives kappa = 2.894 x a simple number; Einstein's 8 pi leaves one power of pi | one acceleration, c H; simple factors | the "one pi" theorem forbids exactly 1/2, not the window (`one_pi_never_half`). The window needs a factor 0.16 to 0.25 |
| C menu | 62 | several readings equally good | no rule to choose | a second prediction that picks one |
| U unhealthy or wrong law | 46 | ghost, wrong sign, or no sqrt(gN a0) | differs by row. For P1: a healthy pull never falls, so V is infinite (SHO2, SHO9, SHO10) | a repulsive vector (fails equal fall, SHO12); a zero of energy other than P1 (SHO13) |
| Z zero mode | 34 | Adding a constant to the action changes the dark energy and no static equation (Lean `zero_mode`) | the constant is allowed; only the metric equation sees it | a symmetry that acts on the constant; or no constant at all. Regions A and B |
| B only a bound or no root | 29 | monotone function, no stationary point | one-variable extremum | none seen |
| S traded for a shape or cutoff | 20 | kappa^2 = 8 pi/Delta(shape); every Delta has a shape | P1 | a principle that fixes the shape. Shapes with a fixed Delta gave 0.6 to 26, too small |
| X excluded | 16 | value near the window, second prediction or data fail | - | none |
| Q integers and topology | 14 | the integer multiplies both quantities or only Lambda | a0 is not itself a flux unit | a0 and Lambda as fluxes with one common normalisation: the ratio of normalisations is again free (K144, K622) |
| H hbar | 12 | a0 from hbar misses by tens of orders | particle or Planck scale enters | hbar cancels against an entropy count (K126, K127); that needs a second postulate |
| E surroundings | 8 | a0 depends on mass, epoch or filling factor | local matter in the condition | none |

The 168 trials of this swing fall in S, F, M and U. The outside idea log (35 entries) falls in C, H and F; the five-lane wave in Z, F and Q.

## The loopholes checked

1. **Free ratio.** The theorem needs a family that keeps every premise. It says nothing about a theory where the vacuum constant and the law
   come from one function with no added constant (region A) or are exchanged by a symmetry (region B).
2. **Zero mode.** It is a statement about static equations. The expansion does see the constant, so the same function could in principle do
   both jobs. Tried here as region A.
3. **Algebraic against pi.** It rules out exactly 1/2, never "near 1/2". It must not be used against a value in the window.
4. **Healthy pull never falls.** It closes P1 for single carriers and clocks. It does not close other definitions of zero energy. It does
   close region B as far as single carriers go (Lean `inversion_excludes_rising_pull`).
5. **hbar.** Applies only if a particle or Planck scale is in the formula.
