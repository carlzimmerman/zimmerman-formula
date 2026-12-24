# LCC6 frozen criteria: are there any other waves, from the relativistic action?

2026-12-24, on Carl's request to prove next that there are no extra kinds of waves, after [LCC5](../LCC5_gravity_waves/RESULT.md). Committed alone with [LCC6_Statement.lean](LCC6_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

[RFM3](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/RESULT.md)'s claim C6 says that the theory has no new waves: the ripples of the metric, the clock, y, P, nu, mu, kap, Q and their multipliers hold no frequency of their own, on empty flat space and with a uniform charge, and what stays undetermined changes nothing. It was checked there by computer algebra, for ripples that go with density and for swirls. Many theories that change gravity do have such an extra wave, and it is where they often break. Here the claim is to be derived from the whole action in Lean, in every universe of the theory, with all ten parts of the metric and all other fields rippling at once.

## 2. The targets, in words

A small ripple is anything at all added to the fields. "Allowed" means what it meant in LCC4 and LCC5: to first order in its height the action stays stationary under every change of every field, at any place and time. "Names" are the coordinates: calling the same places and times otherwise changes the numbers and nothing real.

| | statement |
|---|---|
| **N1** | the equations of every small ripple, of any shape, in all fields at once: allowed if and only if they hold |
| N2 | names cost nothing: gravity waves of LCC5 under any other names are allowed, matter riding along. The clock's reading may be changed the same way everywhere, and from place to place only if lam = 0 |
| **N3** | empty universes, still or driven by Lambda: a ripple of one wave number is allowed **if and only if** it is a gravity wave of LCC5 under other names |
| **N4** | universes with matter, any number of streams: two allowed ripples of one wave number whose matter is alike at one single time differ, at all times, by a gravity wave of LCC5 and names, and by nothing else |
| N5 | (a) swirls of any shape do not wave: the swirl of each stream's momentum never changes. (b) in still empty space the only frequency is light's own, \|q\| |

## 3. What counts

- **PROVED:** N1 to N5 as frozen, no `sorry`, only Lean's three standard axioms, everything (LCC1 to LCC5 too) compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) N3 with the clock's reading always held, also for lam = 0; (F2) N2 with the clock's reading free from place to place for every lam; (F3) N3 without the gravity waves: nothing but names; (F4) N4 without the condition that matter is alike; (F5) N3 for the wave number 0.

## 4. Done before this page was committed

[lcc6_known.py](lcc6_known.py) holds the frozen equations against known answers by other routes. 18 of 18 pass ([output](lcc6_known.out)); with two wrong numbers put in, 5 of 18 fail ([output](lcc6_known_MUTATE.out)).

- **Curvature:** Einstein's tensor of a ripple with no symmetry in all ten parts of the metric, two streams of matter, lam and Lambda gives the same ten equations, to 1e-9.
- **Names:** they obey the equations for any shape; a clock's reading that differs from place to place fails by lam.
- **Frequencies in still empty space:** the ten equations have solutions at every frequency only for names (3, and 4 if lam = 0); there are two more at the frequency \|q\|, and none at any other but 0.
- **Counting:** with 0, 1 and 2 streams of matter the starting numbers are 4 (two gravity waves, height and speed) and 6 for each stream (its place and speed), and no more.

In the first run three lines failed, all three by faults of the check and not of the equations: a wrong sign before the flow of matter in the comparison with curvature, and, for lam = 0, a wrong expected count (the clock's free reading has 4 numbers up to the order looked at, not 3). They were mended. No equation was changed for it.

This shows the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s.
- **Nothing new comes out.** Ordinary gravity with cold matter has these ripples and no others. The lane can only show that the clock, the push, lam and the calm charge add none. That a term lam theta^2 alone adds none is known from work on theories with a clock (cuscuton, khronometric gravity).
- **Small means infinitely small,** to first order. The push meets a ripple at higher order, and then P and y do work; whether they wave there is not touched. RFM3's words "in the full equations too" are not proved here.
- **One wave number at a time** in N3, N4 and N5 (b). Any sum of such ripples follows by adding; a ripple of any other shape is an endless sum, and that last step is not written. N1, N2 and N5 (a) hold for every shape.
- **The universe is uniform** apart from the ripple, and below the threshold: around a galaxy, where W is not zero, ripples are not covered.
- **Matter is dust** without random motion, and there is no radiation.
- For lam = 0 N4 asks for one thing more at the starting time, the lengthwise shear of the slice, because the slices are then free. That it is needed is not shown.
- Wave number 0, a change of the whole universe at once, is left out: that is another universe, not a ripple (F5).

Expected, written now: N1 0.9, N2 0.9, N3 0.9, N4 0.85, N5 0.95.

Termination line: LCC6; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
