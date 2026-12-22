# MGE1: a medium on the edge of collapse gives the law's exact shape, and brings kappa down to one missing number. kappa stays FITTED

2026-12-22. Criteria `FROZEN_CRITERIA.md` (810e754567, committed alone before any program). Not blind: worked out by hand first, outcome guessed SHAPE ONLY 0.95.
Independent review: CONFIRMED WITH CORRECTIONS (`audit/AUDIT.md`). All its corrections are in this page; section 2 was added after it and was not reviewed.
Information only; adopts nothing; no gate word moves. Footings are never pooled.

## Verdict

**SHAPE ONLY on both footings.** kappa is NOT derived.

**What works.** Take a thin medium whose pieces are held by a constant force and jostled by heat. Its free energy in a pull g is -n kT [x - ln(1 + x)], x = g/a0. Put next to Newton's energy, on the edge of collapse, this is form B's own function. So the shape follows from one simple energy, and with it the law gets a field equation. PGL1 had the same average only as a rule for one body.

**What goes in**, besides the edge itself: the heights are one-sided, on a floor that turns with the pull; they are counted from the undisturbed mean height (without that there is no solution for weak pulls); a heat bath keeps the temperature fixed (without it the function is another one). The criteria's line that nothing but the edge is put in says too much.

**What does not work.** Nothing in the medium fixes the number:

kappa = sqrt(4 pi) x (s/c) x sqrt(rho_m/rho), s = speed of the pieces, rho_m = their density

| gate | canonical | alt |
|---|---|---|
| M shape | PASS (Lean; the average also by simulation, within 0.5 per cent, x 0.01 to 30) | PASS |
| K number | FAIL. At the footing's own density, 1/2 needs pieces at 0.141 c. Pieces at c/sqrt(3) give 2.05 | FAIL, same |
| T time | FAIL. As thin as dark energy, the full answer takes at least 20.2 Gyr, whatever kappa is | FAIL, 16.8 Gyr |
| E edge | FAIL. Nothing brings the medium back to the edge; if it could also gather, it would go further over. The balance must hold to about 1 part in 500 | FAIL |
| H halo | FAIL. In the flat part of a halo the medium's own scale follows the pull, sqrt(2) apart at every radius. Halo cores were not tested | FAIL |

The times are least times for any holding force and any friction (review; Lean `least_time` from the bound on the lean). The review's simulation is slower still at weak pulls. The first version said 14.3 / 11.8 Gyr, which is only the medium's shortest scale.

## 1. What this says about quick and local

This is for a passive medium in thermal balance that acts through its weight and answers a weak pull.
- **Quick means dense and slow-moving.** To settle in 50 Myr it must be at least 82,000 (canonical) or 56,000 (alt) times denser than the footing's density, about 0.007 Msun/pc^3, with pieces no faster than 148 or 178 km/s. Those are the numbers of a galaxy's own halo. Then neither c nor the dark energy's density enters a0.
- **As thin as dark energy means slow.** Galaxies turn and change in far less than 17 to 20 Gyr.

NWT1 found the same wall for a medium that must follow a moving galaxy.

## 2. The way out, and what is then missing (added after the review)

Let matter pull on the pieces harder than by weight, by a charge q in place of the mass m, and let them pull back equally. Then:
- the medium answers faster by q/m. At the footing's density, q/m of about 405 / 335 brings the least time down to 50 Myr;
- **q drops out of the number, and so does the mass:** a0^2 = 4 pi G P, with P = n kT the heat pressure of the medium;
- so kappa^2 = 4 pi P/(rho c^2). **kappa is one half exactly when the medium's pressure is 1/(16 pi), 2.0 per cent, of the footing's energy density.** That is 1.04e-11 Pa (canonical) or 1.53e-11 Pa (alt).

So gate T has a way round without a second free number, and what is left is one ratio. Nothing here says why it should be 1/(16 pi). It is the measured kappa written another way, not a derivation. The record has the same situation with other names (SHO: "the theory does not say what empty space weighs"; K225, a pressure cap).
Not worked out: a strong charge that all ordinary matter and light feel alike, what the Solar System says, and the edge, which stays a premise.

## 3. What is left open

- **What could hold it at the edge.** Clumps that drop out would thin the medium until it stops collapsing, as newborn stars and clouds hold gas discs near their edge. Not in the criteria, not worked out. It would help gate E only.
- **The floor.** Held evenly from all sides by the same constant force, the pieces would respond more, not less, as the pull grows. No reason for a floor is given.

## 4. Checks

- `python3 mge1.py` repeats the numbers of the gates; the control with a spring instead of a constant force fails gate M by 63 per cent and exits 1, as wanted. The simulation tests the average over the heights, not a medium with gravity. The two weakest pulls are read from the spread of heights, because the shift itself is too small to count.
- In `mge1.out`, gate T prints the shortest scale (14.3 / 11.8 Gyr) and gate E the limit for the coefficient (1 in 1000); the wider statements above replace them.
- Lean: 21 theorems, 21 altered copies proved false, standard axioms only (`bash compile.sh`). They certify the algebra and the averages, not the medium. That the medium's lean after time t is at most (q/m) g t^2/2 is a premise there; its proof is in the review, on paper, for q = m.
- The line of 1 Gyr in gate T is a choice.

**Credit.** Gravity as a polarised medium, and the sign: Blanchet 2007, https://arxiv.org/abs/astro-ph/0605637. The average 1/(1 + g/a0): PGL1 (K867). Halo-made a0: K135, K265. A quick web search found no earlier use of this energy; that is not proof that there is none.

Register rows K871, K872.
