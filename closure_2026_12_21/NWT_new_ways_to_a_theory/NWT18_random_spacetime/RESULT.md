# ALREADY DONE for the published theory: it fails at the first test, the shape of the pull (L313, L314). The wider idea, tested here, FAILS AT (mass scaling); its one rescue FAILS AT (planets).

| case | canonical (9.3603e-11) | alt (1.1312e-10) |
|---|---|---|
| published theory (arXiv:2402.19459) | ALREADY DONE, fails at the shape | ALREADY DONE, fails at the shape |
| A: noise that does not depend on the matter, any response | FAILS AT (mass scaling) | FAILS AT (mass scaling) |
| B: noise variance in whole powers of the mass, smooth response | FAILS AT (mass scaling) | FAILS AT (mass scaling) |
| C: the rescue, constant-size response with matter-made noise | FAILS AT (planets) | FAILS AT (planets) |

Information only; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Not reviewed by a second agent.

## For a non-physicist

Suppose space itself jitters at random. Could the average of the jitter be the extra pull seen in galaxies? The extra pull has a
fingerprint: make a galaxy four times heavier and the pull only doubles. Jitter does something else. It blurs. Any rule that is
blurred by a fixed jitter becomes a plain straight-line rule for weak pulls: four times the mass, four times the pull. Real galaxies do not
do that. If the matter itself makes the jitter, the *size* of the jitter can carry the right fingerprint, but jitter points every way
at once, so it does not pull inward. One can force it to work with two hand-made rules, but those rules also tug on the planets thousands
of times more than is allowed.

## 1. What was already on record

`real_research/cq_gravity_2026/README.md`: the published theory's extra pull is a constant, which gives a lensing slope of 0 against
0.537 +- 0.026 (L313, A5), and its noise does not depend on the matter, so what it adds is uniform (L314). Read at source here: the
theory's plain average of the potential is exactly Newton's (its eq. 5); the constant pull is a conditional average, tied to the
cosmological constant and not to the galaxy's mass.

## 2. The scaling statement (new here)

**A. Fixed noise.** Let the pull be the average of F(g_N + s xi): F any direction-respecting response with finite mean square, xi Gaussian,
s > 0 and independent of the matter. The average is smooth in g_N, and its slope is at most sqrt(<|F|^2>)/s, which is finite. Reversing
g_N reverses the pull, so even powers are absent. Hence below the noise the pull goes as g_N, or g_N^3 if the first term vanishes.
If instead g_N is the smooth average as a function of the pull, the pull goes as g_N or g_N^(1/3). **The power 1/2 never appears.**
- Numbers: five responses, the law itself among them, all give slope 1.0000 below the noise; without noise the law gives 1/2 (MUTATE, exit 1).
- KiDS slope below 1e-13 m/s^2 is 0.537 +- 0.026: 1 is off by 17.6 sigma, 1/3 by 7.7 sigma.
- So noise does not make the law, it erases it. If the law is put in first, fixed noise in g_N must stay below 1.6e-15 m/s^2 per axis
  on both footings (1.7e-5 a0 canonical, 1.4e-5 a0 alt), or the KiDS slope would exceed its value by more than 2 sigma.
- NXI1 is not a counterexample: it averages the *size* of a vector, and the direction is put back by hand.

**B. Matter-made noise.** With variance going as M^p, p whole, centred noise enters only through even orders, so at low mass the mean pull goes
as whole powers of M. At p = 1 the *rms* does go as M^(1/2), but it has no direction. The published theory's own second-order equation
(eq. 22) needs variance going as M^(1/2)/r^2: the law written into the noise.

**C. What it takes to get M^(1/2).** A response of constant size 1.880 a0 along the total field, and noise of variance a0 g_N, give exactly
sqrt(a0 g_N) far out (`rescue_deep_law`). That is two rules put in by hand, with no field equation. The shape stays within 0.072 dex of the
law (line 0.110). Near the Sun the constant pull is left over, 1.76e-10 / 2.13e-10 m/s^2, and moves the planets' perihelia 1923 to 13898
(canonical) and 2323 to 16796 (alt) times more than allowed. A screen would be a third rule. Stopped here.

## 3. Laboratory (sizes only, no word)

- For 1e11 solar masses at 10 kpc, eq. 22 needs a random pull of 2.6e-7 / 2.7e-7 m/s^2, about 2200 times the extra pull itself.
- The theory's white noise at the published torsion-balance bound (1e-42) leaves 3e-22 m/s^2 averaged over one star and one orbit:
  short by 10^15. Over the whole galaxy and 1 Gyr: short by 10^21. Even over 1 cm and 1000 s: short by 10^3.
- Other noise is not excluded this way: a slowly varying or common jitter escapes these experiments. Without a spectrum: NOT EVALUABLE.

## 4. What this does not say

It does not exclude random spacetime, only averaged noise as the origin of the galaxy law. Not covered: noise with no finite mean square,
variance in fractional powers of the mass (the law put in by hand), memory effects that make the noise depend on the galaxy's history, and the
separate proposal that diffusion in the early universe leaves something acting like cold matter. Lensing was not reached. More: `DEPARTURES.md`.

## 5. Files

`nwt18.py` (`nwt18.out`; `NWT18_MUTATE=1` exits 1 and changes the class A word). `NWT18.lean`: 5 theorems, standard axioms, exit 0;
`NWT18_TWIN.lean`: all 5 wrong copies fail, exit 1. `compile.sh` reruns both.
