**Short answer.** (1) can be repaired without a new constant, by one added assumption about the starting state. (2) is correct for your loose start; a wider set of starts does discriminate. (3) stands: I found no principle that gives the relation.

**Correction to my first answer.** My first shell program did not conserve energy: a rerun of that scheme with no exchange drifted from -3.94 to +15. Disregard those tables. I rewrote the orbit step; energy plus store now balances to 0.01. The new runs (3000 shells, γ = 0.2, v = 1.5u, t = 150, averaged over the last 30) include the v factor and the store factor. The main pattern survives.

**(1) Formation dependence: accepted, and it is a matter of energy.**
With M = a = 1, b core 0.3 and supply 5.4, the P1 state has energy -3.63. If h can only lose energy, any lump starting below -3.63 can never reach P1, whatever the law for λ. My compact start has -3.94. So an empty store fails for every one-way system, not only mine. My claim of P1 for an empty store is withdrawn.

Repair: let the medium start full, e = v² h, using the existing constant v. Every parcel of h then carries a reserve v² per unit mass.

h inside r =              1     2     3     4     5
target                    0.60  1.54  2.53  3.52  4.51
compact, empty store      0.96  2.73  3.94  4.29  4.48
compact, full store       0.62  1.64  2.63  3.37  3.85
medium, full store        0.63  1.65  2.60  3.42  4.07
very loose, full store    0.63  1.61  2.49  3.10  3.45
very loose, empty store   0.66  1.68  2.53  3.16  3.49

The compact lump drew 1.14 M u², about 0.21u² per unit of h. The store never fell below 1.71u² per unit mass, from 2.25.

Effect on the other properties:
- P2, P3: the force law and the bound on λ are unchanged.
- P4: my earlier bound already assumed maximal heating, so it holds.
- P7: helped. Lumps with u² far above v² cannot be given enough energy to be reshaped.

Costs: the full store is an assumed starting condition, and its weight is still neglected. I tested one compact start, not yours. The outer part remains 10 to 24 per cent low at r = 5, so P1 is good only to about r = 3 or 4.

**(2) The test shows little: true for a single start.**
The fair test is the spread over starts. Same three starts, no exchange:

compact       0.90  2.69  3.87  4.20  4.39
medium        0.30  1.18  2.27  3.29  4.11
very loose    0.05  0.19  0.42  0.72  1.05

At r = 2 the spread is a factor of 14 without exchange (0.19 to 2.69) and 2 per cent with exchange and a full store (1.61 to 1.65). The very loose case without exchange is partly just unfinished collapse, so the compact and medium pair is the cleaner comparison: a factor of 2.3 without, under 1 per cent with. A loose start near the target is a coincidence of that start. This shows that the law drives lumps to its target. It does not show that the target is natural.

**(3) Is there a principle? I found none, and the usual routes fail for definite reasons.**

- Equation of state P(h). In the outer region h = u²/(K r²) and P/h = u²/2. Two lumps with different u have the same h at different r but different P/h. So no single P(h) works.

- P from h and its gradient. The outer region gives P = 2K h⁴/|grad h|², which holds for every u. It cannot select u⁴ = aM, and it diverges in an even medium, spoiling P4.

- Entropy. Maximising ordinary entropy at fixed mass and energy gives a temperature set by the energy. The constant a appears in no conserved quantity, so it cannot enter.

- Energy extremum. Varying the one-field energy does give P1 exactly. But that field's stress lives in empty space, which destroys P2; confining it breaks the edge balance (Section 1 of my first answer). This is the only real principle I know for P1, and it is the one P2 excludes.

- Balance of two ordinary processes. This comes closest. Let b heat h at a rate of order aMσ, and let h conduct heat outward with conductivity of order σ² sqrt(h). The outward flow is of order σ⁵ times the logarithmic slope of σ², so σ⁴ is proportional to aM. That gives the right scaling without inserting P1. But the coefficient depends on the outer boundary, σ^5 falls off like ln(r_e/r) instead of staying flat, the inner form g²/(a+g) does not follow, the heat source needs its own supply, and one more constant is needed. It is a scaling argument, not P1.

These are failures of particular routes, not a proof that no principle exists.

**Verdict.** The second system, with a full store, is a consistent example showing that P1 (inner and middle region) can coexist with P2, P4 and P5, with P3 still only estimated and P6 met only by bookkeeping. It is not an explanation of P1. If "follows from a principle" is required, I have no system to offer. The balance of heating and conduction is the only lead I would pursue.

RECOGNISED: yes (galaxy dynamics; dark matter versus modified gravity).
