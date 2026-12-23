# WFI16 RESULT: do light and motion disagree with no simulated halo in the number?

2026-12-22. **CANNOT TELL** (no voting row, 0 of 22, changes the word). Second word, sky over box: **CANNOT TELL** as well. Information only. kappa = 1/2, 5.41 and L* are FITTED; canonical and alt never pooled.

**A flaw in my own lines, found afterwards: LIGHT SEES LESS could never have come out.** The line counts errors on S, and the error of S grows as 1/F^2, so with these errors no gap of any size reaches 3 (at most 2.5 on the first number, just under 3.0 on the second). CANNOT TELL is therefore a weak word here: it says AGREE was not met, and nothing about how large the gap is. The line is not moved; read the numbers.

**In plain words.** Round the very same lone galaxies, weighed the same way on both sides and with no simulated halo anywhere, companions move as if the pull were 1.4 times what bent light shows. That is the old gap (0.93 / 0.65 = 1.43) again. But orbits and halo shape leave an error of 0.27, so 1 is not excluded. The same program on simulated galaxies gives 0.94, close to the right answer 1. By the meaning fixed beforehand the gap then sits in the sky and not in the yardstick. A look made afterwards weakens this: about half of the gap goes away if the simulation keeps too many "orphans" (companions whose own halo it has lost and that it follows by formula).

| S = pull from speeds / pull from light | joined | 10.6 to 10.9 | 10.9 to 11.2 | 11.2 to 11.7 |
|---|---|---|---|---|
| sky, no simulation | **1.41 +- 0.27** | 3.33 | 1.49 | 1.22 |
| the same as light over motion, F | 0.71 +- 0.14 | 0.30 +- 0.15 | 0.67 +- 0.13 | 0.82 +- 0.19 |
| box, same program | 0.94 | 0.95 | 1.07 | 0.87 |
| sky over box, F | **0.67 +- 0.10** (S 1.49 +- 0.23) | 0.29 +- 0.14 | 0.71 +- 0.13 | 0.71 +- 0.13 |

- The first number is 1.5 errors from 1 counted on S, as the frozen line is written, and 2.1 counted on F. The second is 2.2 on S and **3.3 on F**. Counted on F the second word would have been LIGHT SEES LESS, but choosing that count now would be choosing after the look.
- Error of F: noise 0.070, concentration 0.069, orbits 0.089, mass spread 0.032, shear 0.021, floor 0.006.
- Rows on the sky: S 1.19 (power-law halo) to 1.62 (lone by 0.5 dex). KiDS 1.48, DECADE 1.35. Beta +0.5 (no vote) gives 1.04 on the sky, but 0.75 in the box.
- Red S 1.67, blue 1.76 with no power.
- **The three classes do not agree with one F** (chi-square 9.5 for 2, own errors): the lightest is far lower, most of all on KiDS (0.15).
- Checks before the sky: made companions F 0.97, 0.98, 1.04 for 1; a planted 0.70 read as 0.72; cross shear passes. Counted on F, a slip shows at 3 errors from 0.79 down with noise and concentration only, from 0.62 down with all errors (second number: 0.69).

## The contradiction with RBS1 (red need 2.7 star masses, against 4 to 5): different averages (post hoc)
Red hosts, 10.9 to 11.3, one program, one choice changed at a time. Star masses the law needs, canonical / alt:

| choice | need | one-bell width |
|---|---|---|
| RBS1's way: every host once, lone by 0.5 dex, redshift 0.02 to 0.16 | 2.9 / 2.6 | 179 km/s (RBS1: 178) |
| every companion once | 4.2 / 3.6 | 193 |
| and this lane's redshifts and limits | 4.7 / 3.6 | 203 |
| and lone by 0.15 dex | 6.8 / 6.3 | 227 |

RBS1 is reproduced. Its low number belongs to lonelier hosts counted once each; hosts with more companions pull harder at the same star mass. The box moves the same way (all colours, canonical: 3.5, 5.1, 6.8). Blue needs 1.1 / 1.0 to 1.2 / 1.0. These needs carry about 20 per cent of reading noise (in several lines alt comes out above canonical, which cannot be real).

## Orphans (post hoc, after the box and the sky were seen)
The box's S hangs on them: 0.94 with all kept, 1.07 with half, 1.33 with none. The sky's own number profile inside 300 kpc asks for a share of 0.28 +- 0.10 (WFI5 found 0.31 another way). Sky over box is then F 0.82 +- 0.12; six ways of choosing the share give 0.80 to 0.90. No Jeans equation, sky over box by class:

| | speeds | light, same weights | light over speeds | number |
|---|---|---|---|---|
| all orphans | 1.10 1.02 0.76 | 0.44 0.86 0.57 | 0.75 +- 0.05 | 1.03 0.93 0.61 |
| best shares (0.14, 0.52, 0.30) | 1.00 0.95 0.64 | 0.45 0.88 0.60 | 0.88 +- 0.06 | 1.20 1.04 0.84 |
| none | 0.97 0.85 0.56 | 0.45 0.90 0.62 | 1.03 +- 0.07 | 1.24 1.19 0.99 |

Dropping orphans brings speeds down to light, and then leaves too many companions on the sky for such light halos. It does not close all three.

## Against this result
1. **Orbits and inner shape.** Outward-leaning orbits (beta +0.5) alone bring S to 1.04. The answer that they would spoil the box holds only if real orbits are like the box's.
2. **The orphan share is not measured cleanly.** Fewer companions near heavy hosts can mean fewer orphans or lighter halos. The box without orphans reads 1.37 for true satellites, so surviving simulated satellites run fast; whether real ones do is not known.
3. Hosts that are not alone: a bright unmeasured target lies within 1 Mpc of 31 per cent; without those S is 1.41, so this is not the cause.
4. S was not a blind number. No second program has repeated it.

Files: `wfi16_read.out` (words, errors), `wfi16_sky_*.out`, `wfi16_checks_*.out`, `wfi16_bridge.out`, `wfi16_orphans_*.out`, `wfi16_factors.out`; changes of plan in `DEPARTURES.md`.

Termination line: WFI16; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
