# FTC1 frozen criteria: the theory in one place, on all 17 gates, with the measuring teams' own errors counted

2026-12-23. **Carl's decision of today:** the theory is put in one place and read on all 17 gates with the systematic errors of the measuring teams counted; a fragile pass is allowed if it is called fragile.
Committed alone, before any number of this lane. **Information only: adopts nothing, moves no gate word.** The official card stays canonical 9 PASS / 4 FAILS / 4 NOT DECIDED, alt 9 / 5 / 3. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are read apart, never pooled. Cold dark energy, never a particle.

## 1. What is read

- **Form B as adopted**, six rules: `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`.
- **Beside it, no vote:** ordinary halos of standard cosmology on the measured gates, with the same errors and the same lines; for lensing also the law with no cold part.
- Lanes OTC1 and OTC2 (one card for every theory) are frozen and not run; this page does not replace them.
- Lane GWP1 (an equation for the halos in galaxies and clusters) is still running. Its word is printed in G0b's line. **It gives no pass here:** an equation of motion with a loss put in by hand is not yet an action.

## 2. Which errors count

An extra error counts only with evidence for its size, of one of three kinds:

- **(i)** the measuring team prints it: a systematic error, or a range outside which it does not trust its own data. Where a range of sizes is printed, its middle is used.
- **(ii)** published measurements of the same quantity by different teams disagree. The size is the one that makes them agree (Paule and Mandel: s with sum (x_i - mean)^2 / (s_i^2 + s^2) = n - 1; zero if they already agree).
- **(iii)** a finished lane of ours measured the error on the same data or method, with a known answer. A bias is taken off, its error added.

Never "the size the gate needs". The same errors for every theory. **The needed size is printed beside the evidenced size.** All sources stand in `evidence.json`, each with file, line and words; `ftc1_evidence.py` reads them again.

## 3. Words, per gate and footing

| word | meaning |
|---|---|
| **PASSES AS WRITTEN** | the official word is PASS |
| **PASSES WITH THE ERRORS COUNTED [FRAGILE]** | not a pass officially; the gate's own line is met once section 2's errors are added |
| **STRAINED** | between 2 and 3 errors (chi-square: p between 0.0027 and the line). Not a pass |
| **FAILS EVEN SO** | 3 errors or more, or p below 0.0027 |
| **NO MEASUREMENT CAN MOVE IT** | the gate asks for theory; the official word is printed |

- **[WEAK]** is added to a pass if, with these errors, the gate could not have told form B from its named rival (last column of section 4) by 2 errors.
- **f_need:** the smallest factor on all of section 2's sizes at which the pass still stands. Above 0.5 it is called **thin**.
- The count of passes is printed as "as written + with errors counted (of which weak)".

## 4. Gate by gate

**G1, G3, G4, G5, G6, G7, G8, G9, G14:** official PASS, carried. A known bias against one of them would count too; the record names none, and the second reader is asked to look.

**G0b, G2:** NO MEASUREMENT CAN MOVE IT. G0b wants the cold part's amount from the action. G2 wants a forecast of a boost for wide pairs of stars; form B forecasts none. Beside G2: how far the band it asks for lies from the wide pairs as measured (G15's mean), and what Carl's rule of 9 December (G2-R) does with it.

| gate | measured | extra errors | line | rival for [WEAK] |
|---|---|---|---|---|
| **G10c**, both halves must meet it | **Half 1, the class.** Three readings of its offset from the law, dex: the 105 with resolved objects put in, -0.347 / -0.386; 112 other galaxies in our recipe, -0.627 / -0.666; the same 112 in their team's convention, -0.170 / -0.209. **Half 2, AGC 114905:** -0.719 / -0.758 +- 0.119 | (ii) between the three; for AGC 114905 (ii) between its five measured tilts (25 +- 4, 31 +- 2, 32 +- 3, 35.7 +- 5.7, 37.7 +- 4.2 degrees; the offset was made for 31), and (i) the 5 in 76 Mpc its team prints for its distance | mean + 2 errors reaches -0.10, in both halves | Newton with no cold part |
| **G11a** | light bent by lone galaxies, 4 mass bins, KiDS | (i) the team tests models only inside 0.3 Mpc (h 0.7): **only those 16 points vote.** (i) star masses: 0.20 dex for all lenses, 0.14 dex more between red and blue. Fitted with these as priors, from the published masses | p at least 0.01 with the priors' cost, and each radius group within 2 errors, as in the gate | the law with no cold part |
| **G12** | speeds at the Sun, 20 and 50 kpc: Monari, Khoperskov, Dillamore, Brooks (Gaia DR4); Eilers, Ou (older data, read off their tables, linear between rows); DESI at 50 kpc | (i) printed systematics: Monari 3 km/s for streaming, Eilers 2 to 5 per cent (3.5 used), Ou 1 to 5 (3 used), the others print none; (ii) between all teams at one radius | distance of the mean from form B's sealed band: at most 2 errors at all three | Newton with no cold part |
| **G13a** | shear round the outskirts of heavy clusters over form B: +0.101 +- 0.034 (h 0.672), +0.127 +- 0.042 (h 0.686) dex | (ii) shear scale 0.059 dex (two surveys on the same clusters); (iii) gas: the catalogue's gas 0.017 dex too high, +- 0.032, and 0.020 for the pointed telescopes, times 1.15 | at most 2 errors at both h; and JCF1's 17 cluster rows together (corrected) p at least 0.05 | 25 per cent more or less cold part |
| **G15** | wide pairs, Gaia DR4, speed over Newton's: ours as registered 1.1375 +- 0.0629 / 1.1575 +- 0.0572; Devine 1.0129 +- 0.0093; Bayraktar 1.054 +- 0.075; Eckert, pull 0.99 +- 0.055; Prodromov 1.05 +- 0.05 | (ii) between the five, in two ways: as five independent measurements, and as one set of stars read five ways (error = root of mean square error and spread, no gain from the number) | form B's 1.000 within 2 errors in both ways | the unscreened law, 1.1614 / 1.1917 |
| **G16** | orbits of pulsars, two lists | (i) their scatter is larger than their errors for every smooth model (the authors print 2.2 to 3.9 per degree of freedom): errors times the root of it, as RKZ2 did | distance from the nearest of form B's readings, middle of the four star-count rows: at most 2 in both lists | ordinary halos |

**Rows printed beside, no vote:** G12 with Gaia DR4 alone, leaving out each team, and with Brooks's mass redone with the star counts it cites (our lane SWP1, 175 to 189 km/s); G11a with all 48 points and 30 per cent for the far ones (the size the team prints), and with the star masses our lane ETM1 weighed; G15 leaving out each analysis.
G11a's other words: STRAINED for p between 0.0027 and 0.01 or a group between 2 and 3 errors; FAILS EVEN SO beyond.
If G11a passes inside 0.3 Mpc but not in the 48-point row, its word carries **[ONLY WHERE THE TEAM TRUSTS IT]**.

## 5. Known answers

- With all extra errors at zero the official numbers come back: G11a 199.11 / 195.83 (stored masses, 48 points) and 64.4 / 52.5 (published masses, 16 points); G12: Monari 4.7, Dillamore 2.9 at 20 kpc on canonical, Brooks 4.7 at 50 kpc on alt; G15: 2.19 / 2.75 errors from Newton; G10c: -0.245 / -0.284 and -0.481 / -0.520 at the upper ends.
- The lensing model is a sum of red and blue lenses, so a mixed shift equals the two single ones added: to 0.5 per cent.
- Planted, 200 skies from the published errors: form B's own light passes G11a in at least 90 per cent; twice its light fails in at least 90 per cent. If the second does not hold, G11a is called [WEAK].
- **Sabotage:** form B's bending of light cut to a third must not pass. Exit 1 if it does.

## 6. Not blind, and what I expect

I have read every number in section 4 in the record; only G11a's fit and the exact means are new. By hand: G12 passes on both, about 1.7 errors at 20 kpc on canonical; G13a passes at about 1.5 and 1.7; G15 and G16 pass, G16 weak; G11a passes inside 0.3 Mpc (0.8) and not with all points (0.7); G10c fails on AGC 114905 (0.95). So 14 of 17 with five fragile, and G0b, G2, G10c left, on both footings (0.6).

## 7. Second reader

One agent, given this page and the sources but none of my numbers, makes sections 4 and 5 again with its own code (for G11a it may call the gate's program for the model). Where the words differ, the less favourable one stands until the source settles it. It is also asked which error should have been counted **against** form B and was not.

## 8. Limits

Errors of the measuring teams can hide a real miss as well as a false one: a pass here says that the data do not exclude form B, not that they favour it. The count is no probability. Several gates were worded for form B.

Termination line: FTC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
