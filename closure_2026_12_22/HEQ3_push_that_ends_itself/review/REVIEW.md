# HEQ3, second reader's review

2026-12-22. Blind step: BLIND.md, sha256 440428a7d41588973d94b42c8df12323f54e41c94e6b8d7d46d03d0579449235, written before RESULT.md, the programs, the Lean files, FCP1, FCP1B or OPR11 were opened. Page read as of 23:24, heq3_two.out of 23:25. Information only; adopts nothing.

**Verdict: CONFIRMED WITH CORRECTIONS.** All four words and the lane word stand. One idea on the page is wrong in sign (lowest J is not lowest energy), and it carries a headline sentence.

| | page | blind |
|---|---|---|
| Q1 | HEALTHY | HEALTHY |
| Q2 | STUCK AT ZERO | STUCK AT ZERO (exact step only) |
| Q3 | JUMPS | JUMPS |
| Q4 | ON WHEN IT MUST BE OFF | ON WHEN IT MUST BE OFF |
| lane | HEALTHY, BUT IT NEEDS A RULE FROM OUTSIDE | the same |

## Numbers side by side

| | page | blind |
|---|---|---|
| end pull, cost 7.834e-4 / 1e-2 | 0.0407 / 0.1558 | 0.04065 / 0.15585 |
| rim, cost 7.834e-4 | 11.75 | 11.76 |
| lowest numbers l = 0, 1, 2, cost 7.834e-4 | 0.0275, 0.064, 0.118 | 0.0275, 0.0641, 0.118 (sharp step, edge formula) |
| the same, cost 1e-2, l = 1, 2 | 0.191, 0.354 | 0.190, 0.353 |
| equal halos: lower J changes over at | between 1.07 and 1.09 | 1.08 to 1.09 (sharp step; finest mesh 1.085); FCP1B 1.081 |
| equal halos: joined state seen to | 1.09, gone at 1.11 | 1.09 (sharp, finest mesh); 1.10 (smooth, e 0.02 and 0.01); FCP1B 1.09 |
| ratio 10: lower J changes over at | between 1.07 and 1.09 | 1.06 to 1.07 (sharp step) |
| ratio 10: joined state seen to | 1.07, gone at 1.09 | 1.07 |
| J joined below J apart at touching, of the pair's J | 0.7 per cent | 0.7 per cent |
| wide smoothing | one state | one state at e 0.04, two at 0.02 and 0.01 |
| separate state ends | below 1.07, not at 1.04 (finest) | 1.09, 1.05 for e 0.02, 0.01; exactly 1 for the sharp step |
| displacement today, 3 directions | 10.05 Mpc/h | 10.05 Mpc/h |
| pull over a0, z = 10, canonical / alt | 0.131 / 0.108 | 0.131 / 0.108 |
| pull over let-go pull, z = 10 | 3.3 / 2.8 | 3.35 / 2.77 |
| pull over a0, z = 1100 | 13.1 / 10.8 (no radiation) | 15.9 / 13.1 (radiation in the growth) |
| passes a0 above redshift | 83 / 101 | 82 / 99 |
| kick, z = 10 mean | 74 / 89 km/s | 73.6 / 89.0 |

Exact case beside it (plane, linear law, conformal map): a joined zone exists up to 1.3655 (R1 + R2) and separate zones down to 1. So the jump belongs to the sharp problem and is no fault of a net.

Slips in BLIND.md: ratio 10, equal J is nearer 1.065 than 1.05. Its Q4 ratios divide by the pull E0; the flux E0/(1+E0) is right, as on the page. At cost 1e-2 that gives 0.97 / 0.80 at z = 10. "About 1 per cent of one zone's" should be 1.4.

## Lean

A copy compiles in a scratch folder: standard axioms only; four altered statements refused; two proved false.
- `p_strict`, `end_unique`: say what the page says. At most one radius; that there is one is not proved.
- `plateau_must_bend`: holds as said, for a cost with two derivatives, 0 at 0, above 0 at some x > 0, bounded above. "Starts flat" is not needed.
- `bent_waves_grow`: algebra of the wave formula taken as given, for an even medium. The formula itself is by hand.
- `zero_rests`: true as said, for the EXACT step, charge between 0 and a finite r, xi below b/r everywhere, finite integral. P is any function >= 0, not tied to grad xi.
- `twin_stiff_zero_moves`: a statement about one number xi at one place. It has no slope and no push in it. The page's gloss is wrong (correction 4).

## Corrections (must)

**1. Lowest J is the HIGHEST energy.** The page says itself that the energy is minus J. FCP1B, point 2 of its list on the sign of J, finds the same. A zone's J is negative (its table: -69 for two), so its energy is positive, and zero push has none.
- Stands: "**The natural rule does not work early.** "It pushes wherever that is the lowest energy" is a clear rule. But then the push is on from the beginning until about redshift 2 to 3, when it must be off so that galaxies can gather."
- Should be: "**The nearest rule does not work early.** "Take the state of lowest J" is a clear rule, but it is put in by hand: lowest J is the highest energy, and by energy zero push would win. With that rule nothing ends the push early: the typical pull of the unevenness lies above the let-go pull until about redshift 2 to 3. The push would have to be off then so that galaxies can gather."
- Stands: "Lowest energy does the second and spoils the first."
- Should be: "Lowest J does the second and spoils the first."
- Stands: "The energy that moves the bodies is minus the least value of J, so it is positive exactly when J sits at a minimum."
- Should be: "The energy that moves the bodies is minus the resting value of J, so small waves have positive energy when J sits at a minimum. It also means that of two states the one with lower J has the higher energy."
- "It pays a fixed energy for every volume in which it pushes" may stay only with: "(it is paid in J; in the energy it counts with a minus sign)."

**2. The zones do not stay apart until 1.07 to 1.09.** That is where the lower J changes over. The page says further down that sharp zones stay apart until they touch.
- Stands: "As two halos come together their zones stay apart until 1.07 to 1.09 of the sum of their radii, and then join at once."
- Should be: "Between touching and about 1.09 of the sum of the radii (1.07 for a mass ratio of 10) both states exist. Coming together, zones with a sharp edge stay apart until they touch and then join at once; moving apart, they let go at about 1.09. The joined state has the lower J up to about 1.08. Joining raises the push energy by about 0.7 per cent, and the equation does not say where that comes from."

**3. The reach of OPR10.** OPR10's theorem holds for every law and EVERY cost with one definite slope at each xi, slope zero included; there it even gives no loose charge at all.
- Stands: "OPR10 proved the opposite for every clock whose cost has a slope. A step has none at zero, so that proof does not reach it."
- Should be: "OPR10 proved the opposite for every clock whose cost has one definite slope at each value of xi, zero slope included. A step has no definite slope at xi = 0, so that proof does not reach it. It does reach every smoothed step."

**4. The twin.**
- Stands: "with form B's stiffness in place of the step, any charge at all starts a push"
- Should be: "with form B's stiffness in place of the step, any charge at all moves xi off zero (one place, slope left out). An even charge then still gives no push."

**5. No let-go pull can make it quiet at 1100.** The let-go flux E0/(1+E0) is below a0 for every cost, so "13 / 11 a0" cannot be set.
- Stands: "To stay quiet at 1100 the push would have to let go at 13 / 11 a0, which is stronger than nearly every pull in a galaxy's disc."
- Should be: "No cost keeps it quiet at 1100: the let-go flux is always below a0, and the typical pull is 13 / 11 a0."

## Corrections (should)

**6. Stuck at zero hangs on the exact step, and the barrier is tiny early.** With the smooth form zero push is lost by itself once 4 pi G rho > 0.65 beta a0^2/e.
- Stands: "It cannot start itself. With no push anywhere, no small change ever starts one, however dense the matter."
- Should be: the same, plus "This is for the exact step; any smoothed step lets go of zero at high enough density."
- Stands: "The kick that would start the push, as a speed: 107 / 129 km/s at the edge of a halo, 27 / 32 deep inside, 74 / 89 at the cosmic density of redshift 10."
- Should be: "The least kick that could start the push, as a speed: ... 74 / 89 at the cosmic density of redshift 10, and only 0.07 / 0.09 at redshift 1100." (It is in heq3_early.out and is left out of the page. The bound is needed, not shown to be enough.)

**7. How far HEALTHY goes.**
- Stands: "No small wave on it has negative energy."
- Should be: "No small wave of round, shifted or squeezed shape has negative energy. Gravity, and charge that crosses the edge, are not in this test."
- May be added: with a sharp step the edge adds (A |E'|/E)(change of xi)^2, which is positive for every l because the push falls outward; so all shapes are covered by hand. The l = 0 number depends on how the ordinary matter is softened (0.3 here); with a bare point mass it goes to 0 at the centre, not at the edge.

**8. Net and smoothing were changed together.**
- Stands: "The switch moves by less than 3 per cent from the middle net to the finest one."
- Should be: "The switch lies between 1.09 and 1.12 on the middle net and between 1.07 and 1.09 on the finest: about 2 per cent, at most 5. Net step and edge width were halved together, so the two are not told apart."
- Stands: "On the coarsest net only one state is found at every distance; with half the width there is one double point; with a quarter there are two."
- Should be: the same, plus "(equal halos; for mass ratio 10 none and one)."

**9. OPR11.** Its proof is for finitely many places, as its page says, and its good word is provisional.
- Stands: "Its energy has one lowest state, so it switches itself on and does not get stuck."
- Should be: "Its J has no second valley (proved for finitely many places, not the continuum), so it switches itself on and does not get stuck."
- "That is the same missing rule as here, in a better place": an opinion. Should be "That is the same missing rule as here."

**10. The frozen check "point charge in the limit beta to 0 against the closed form" is in no output and not in DEPARTURES.md.** Run it, or add: "The point-charge check was not run on its own; the end push was compared with the closed form instead."

**11.** `@REVIEW@` still stands under the title.

## Said of other pages

- BLQ1: right. It gives B2 as a fixed energy per volume, on until redshift 2 to 3, health and meeting zones not shown.
- OPR10: wrong in reach (correction 3).
- OPR11: numbers right ((1 + z)^0.8, by hand; same let-go flux; blind program running at the time of reading). Limit left out (correction 9).
- FCP1's blind program: 1.081 for equal halos is right. That is where the lower J changes over; its joined zone is found to about 1.09. The page should also say that it found the sign of J (correction 1).

## Not checked

Whether galaxies really cannot gather with the push on: taken from BLQ1 and OPR5. Gate G0b's wording.
