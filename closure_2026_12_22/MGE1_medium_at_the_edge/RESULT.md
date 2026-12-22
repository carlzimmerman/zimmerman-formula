# MGE1: a medium on the edge of collapse gives the law's exact shape, not its number. kappa stays FITTED

2026-12-22. Criteria `FROZEN_CRITERIA.md` (810e754567, committed alone before any program). Not blind: worked out by hand first, outcome guessed SHAPE ONLY 0.95. No independent review yet.
Information only; adopts nothing; no gate word moves. Footings are never pooled.

## Verdict

**SHAPE ONLY on both footings.** kappa is NOT derived.

**What works.** Take a thin medium whose pieces are held by a constant force and jostled by heat. Its free energy in a pull g is -n kT [x - ln(1 + x)], x = g/a0. Put next to Newton's energy, with the medium's weight just balancing what holds it (the edge of collapse), this is form B's own function. The one further choice is that the heights are one-sided (see "What is left open").
So the law's shape follows from one simple energy, and with it the law gets a field equation. That is more than the same average had in PGL1, where it was a rule for one body.

**What does not.** The number is the product of two things the medium does not fix, how fast its pieces move and how dense it is:

kappa = sqrt(4 pi) x (s/c) x sqrt(rho_m/rho)

| gate | canonical | alt |
|---|---|---|
| M shape | PASS, simulation within 0.5 per cent, x 0.01 to 30 | PASS |
| K number | FAIL. At the footing's own density, 1/2 needs pieces at 0.141 c = c/(4 sqrt(pi)). Pieces at c/sqrt(3) give 2.05 | FAIL, same |
| T time | FAIL. As thin as dark energy, it settles in 14.3 Gyr whatever kappa is | FAIL, 11.8 Gyr |
| E edge | FAIL. Denser or hotter moves it further over the edge, nothing brings it back. The balance must hold to 1 part in 1000 | FAIL |
| H halo | FAIL. Inside a normal halo the medium's own scale follows the pull, sqrt(2) apart at every radius, so the weak-pull part never opens | FAIL |

## Why this matters beyond the one idea

For any medium of this kind a0 = speed x rate, with rate = sqrt(4 pi G rho_m).
- **Fast enough means dense and slow.** To settle in 50 Myr it must be at least 82,000 (canonical) or 56,000 (alt) times denser than the footing's density, 0.007 Msun/pc^3, with pieces no faster than 148 or 178 km/s. Those are the numbers of a galaxy's own halo. Then neither c nor the dark energy's density enters a0, and a0 being near c sqrt(G rho) would be an accident.
- **As thin as dark energy means slow.** Then c and rho enter as they should, but galaxies are younger than the settling time.

So a medium that acts only through its weight cannot be local, quick and tied to dark energy at once. This is the same wall as NWT1 (a passive medium must be dense or travel with the galaxy), now with the number in it. What escapes: a medium that couples to matter more strongly than by weight (then the strength of the coupling is a new free number), or a constant of nature.

## What is left open

- **What could hold it at the edge.** Clumps that drop out of the medium would thin it until it stops collapsing, as newborn stars and clouds hold gas discs near their edge. That was not in the criteria and is not worked out. It would help with gate E only, not with the number or the time.
- **The one-sided heights.** The pieces must stand on a floor that turns with the pull. Held evenly from all sides by the same constant force, they would respond more, not less, as the pull grows. No reason for a floor is given.

## Checks

- `python3 mge1.py` repeats every number; the control with a spring instead of a constant force fails gate M by 63 per cent and exits 1, as wanted. The two weakest pulls are read from the spread of heights (linear response), because the shift itself is too small to count.
- Lean: 14 theorems, 14 altered copies proved false, standard axioms only (`bash compile.sh`). They certify the algebra and the averages, not the medium.
- The line of 1 Gyr in gate T is a choice; 11.8 and 14.3 Gyr miss it by a factor 12 to 14.

**Credit.** Gravity as a polarised medium, and the sign: Blanchet 2007, https://arxiv.org/abs/astro-ph/0605637. The average 1/(1 + g/a0): PGL1 (K867). Halo-made a0: K135, K265. A quick web search found no earlier use of this energy; that is not proof that there is none.

Register row K871.
