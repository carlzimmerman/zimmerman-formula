# CAP1 RESULT: SHAPE CLASS FOUND, a0 INPUT. Hard exclusion driven linearly by the size of the total field gives the cap exactly; it does not say what a0 is, and it is not a derivation

Criteria be68839c16, departure 1 ca81b31527 (a frozen twin that could not bite, replaced before any class was run).
NOT BLIND; the frozen expectation was this word. Canonical / alt, never pooled. kappa = 1/2 FITTED. Form B, rule 6 and
P9 stay ADOPTED. Adopts nothing. The one half is not re-read here.

One script fault was fixed before grading: the M5 check compared a symbolic integral whose branch sympy could not
simplify; it now checks W(0) = 0 and dW/dp = p / (1 - p). No graded number moved.

Controls: K0 PASS (the law's p = g - g_N equals a0 g / (a0 + g) to 3.5e-15; RSM1's 0.062 dex, 5.017 % and 29.276 %
reproduced). MUTATE: twin 1 (1 - exp(-x)) reads MISS 0.041 dex with cap 1/2, twin 2 reads cap ZERO: both bite. Lean
`CAP1.lean` exit 0, `CAP1_MUTATE.lean` exit 1.

## The table (`cap1.out`)

| class | weak field (M2) | curve (M1) | cap (M3) | word |
|---|---|---|---|---|
| A1 hard rods / excluded volume | slope one needs one equality | EXACT | a0 | PRODUCES THE CAP |
| A2 two-state occupancy (Langmuir, Michaelis-Menten) | one equality | EXACT | a0 | PRODUCES THE CAP |
| A3 two processes in series (dead time, velocity saturation) | one equality | EXACT | a0 | PRODUCES THE CAP |
| D1 ring (one-loop) resummation, sum x^k / k | one equality | EXACT | a0 | PRODUCES THE CAP |
| A4 occupancy driven by the square of the field | p starts at g^2: Newton in weak fields | - | - | NOT MOND |
| B1 dipoles aligning (Langevin) | no g^2 term: g_N goes as g^3 | - | - | NOT MOND |
| B2 two orientations (tanh) | no g^2 term | - | - | NOT MOND |
| C1 square-root cap (standard mu) | deep regime exists | MISS 0.104 dex | 0 (dies as a0^2 / 2g) | DIFFERENT CURVE |
| C2 horizon temperature difference | deep regime exists | MISS 0.062 dex | a0 / 2 | DIFFERENT CURVE |
| C3 Bose occupation (McGaugh's function) | deep regime exists | MISS 0.020 dex | 0 (dies exponentially) | DIFFERENT CURVE |
| C4 paralyzable dead time | deep regime exists | MISS 0.086 dex | 0 | DIFFERENT CURVE |

## What a mechanism for the cap has to have (read off the gates)

1. **Hard exclusion.** A finite number of slots, each free or taken, or carriers of a fixed size that cannot overlap,
   or a fixed dead time per event. The cap is "all slots taken". The three textbook forms (A1, A2, A3) are one law.
2. **Drive linear in the size of the total field.** The response must depend on |g|, not on g^2: p = |g| - g^2 / a0.
   Mechanisms that are analytic and odd in the field (anything that works by alignment) have no deep regime at all.
   Driving the occupancy by g^2 (as in optical saturation) gives Newton in weak fields.
3. **One equality in weak fields (M2).** In every exact class the weak-field response is s g with s = P_s / a_s, and
   s < 1 gives Newton with a rescaled constant. The deep regime needs s = 1 exactly: the medium must pass the whole
   field when far from saturation. No class here explains that; it is the deep regime's scale invariance, put in.
4. **Not literal in space or time (M4).** A rod of length c^2 / a0 is 7.00 / 5.79 Hubble radii; a dead time c / a0 is
   101.5 / 84.0 Gyr, 7.35 / 6.09 ages of the universe. FAILS LITERAL on both footings. Only state-space readings
   (occupancy, where just the ratio g / a0 enters) survive.
5. **A switch (M7).** Every exact class leaves a constant extra pull a0 in strong fields: at Earth's orbit 2557 / 3091
   times the record's inner-planet bound, unscreened. A mechanism for the cap must also turn it off there. On the
   record that is form B's screening inside L*, which is also why gate G2 (wide binaries) fails.
6. **a0 (M6): INPUT in every exact class** (rod length, half-occupancy field, limiting rate, loop coupling).

## M5, and a limit

Frozen M5 reads MATCHES for the four exact classes, but it carries no extra content: for an isotropic response it
follows from M1 (W is the integral of the drive over the response). The stricter question, whether RTS1's W is the
class's own free energy with the field as the thermodynamic conjugate of the density, reads NO: the conjugate of a
hard-rod density is ln(n / (1 - n)) + n / (1 - n), and of a lattice-gas occupancy ln(n / (1 - n)). The field maps to
the pressure of the rods, or the fugacity of a site. So the match is at the level of an equation of state, not of the
action's variational structure.

## Part B (`PRIOR_ART.md`, provisional): PARTLY KNOWN

No published derivation of exactly this curve from an exclusion mechanism was found; one unvetted 2026 preprint claims
it from two-state activation statistics; the nearest published mechanism (fermion statistics on a holographic screen)
gives a different strong-field tail. The Solar System problem of the cap is well documented.

## What this is and is not

It is a specification: the class of mechanism, four requirements a candidate must meet, and a list of popular
mechanisms that cannot be it. It is not a mechanism of origin: nothing says what the slots are, why the weak-field
slope is one, or what sets a0. LANE WORD: **SHAPE CLASS FOUND, a0 INPUT.**
