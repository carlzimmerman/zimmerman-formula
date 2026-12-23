# BRK1 result: companions of lone galaxies are braked like in ordinary halos, about one to two times as hard. Nothing braking them fits worse in every row

2026-12-22. Criteria fe38b47f59 (alone), programs and known answers f1c5fc1a16, sky 1cd10f7154, second program written blind from the criteria. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled; none enters the words. "Cold" means cold dark energy, never a particle.

## Answer

A companion that moves through mass pulls a wake behind it, slows down and sinks. So the number of heavy companions left round a galaxy weighs its surroundings by recoil, not by pull. f = 1 is the braking of an ordinary halo with the same pull; f = 0 is a law on ordinary matter alone, or a cold part held stiffly in place.

| question | my frozen program | the same, its coarse grid repaired (D5) | blind second program | word |
|---|---|---|---|---|
| 1. is there braking? | BRAKING SEEN [FRAGILE], no braking worse by 50 (rows 18 to 73) | the same, 42 (12 to 57) | the same, 29 (9 to 59) | **BRAKING SEEN [FRAGILE], FINAL** |
| 2. how strong? | CANNOT TELL, f = 1.7 [3 errors 0.95 to 2.17] | LIKE AN ORDINARY HALO, f = 1.4 [1.07 to 2.01], rows 1.2 to 2.0 | LIKE AN ORDINARY HALO, f = 1.12 [0.68 to 1.56], rows 0.87 to 1.48 | **LIKE AN ORDINARY HALO** once my grid is repaired; by the letter of my first run OPEN |
| 3. can weak braking save the halos light asks for? | IT CANNOT, worse by 662 | the same, 707 | the same, 593 | **IT CANNOT, FINAL** (the size is not real, see 3) |

Simba in place of UniverseMachine: f = 1.0 to 1.2, no braking worse by 250 to 320.

**In plain words.** Heavy companions close to their galaxy are the ones missing on the sky. That is the mark of sinking, and its strength is that of an ordinary halo or somewhat more.

## What to make of it

1. **It speaks against a pull without mass.** If galaxies gather as usual and the extra pull comes from a law on ordinary matter, or from a cold part held in place, heavy companions should have piled up. They did not. The word is fragile because no braking is worse by only 9 to 24 when the model's braking constant is set lower, tides are stronger or, in mine, the sky area is larger.
2. **Form B.** Its soft clock brakes star clusters 1.4 to 5.5 times harder than an ordinary halo (FRB1). If that carries over to galaxies, its lower end is allowed and 4 or more is not (worse by 30 to 45 here, by more than 200 in the blind program). A stiff clock would be f = 0. **No success of form B over ordinary halos:** plain f = 1 fits as well as the best in the blind program and is worse by 11 in mine.
3. **How halos are made lighter matters (found by the blind program, checked in mine).** The criteria reweight hosts inside one star mass. Companions then fall as about halo mass to the power 1.7 round light hosts. Giving the same galaxies lighter halos and finding the lone ones again gives 0.65 to 0.8. Done that way (`brk1_again.py`; post hoc, no word): f = 1.4 [1.06 to 1.84] here, 1.17 [0.90 to 1.52] there; no braking worse by 64 (rows 32 to 132) and 87 (49 or more): **no longer fragile**; light's halos worse by 108 and 90, not 600 to 700.
4. **WFI10 used the reweighting too.** Its "no single halo mass fits light, speeds and numbers" probably overstates how few companions light's halos would have (about 2.6 and 3.2 times too few). With hosts found again and ordinary braking, light's halos as exact numbers are still worse by 54 to 173, so the clash remains, smaller. With larger common errors (15 per cent) and light's own errors counted, my program even accepts halos near light's with braking of 0.85. WFI10 should be done again in this way.

## A lead that did not hold

In the first way, the best world without braking chose halos lighter by 0.20 / 0.26 / 0.41 dex, close to what bent light asks for (0.33 / 0.23 / 0.47), though light had not been put in. With hosts found again and room below, it wants 0.54 / 0.48 / 0.71 and is still worse by 56. The likeness came in good part from the method. With light entered as data with its errors, ordinary braking stays ahead: by 30 in the first way (rows 5 to 43), 51 in the second (19 to 119).

## Where it can be wrong

- **One simulation carries the count at f = 1**, and its orphans are doubtful. Their share was left free (0.5 to 1.0 is chosen).
- **The model of braking is simple:** round halos, mean growth, published arrival orbits, no satellites of satellites. It needed 0.63 of textbook braking to repeat the simulation's own companions, the blind program's 0.53; each set its constant there.
- **Growth is ordinary cosmology's.** Form B shares it. A pure law without a cold part has no worked-out growth, so for it word 1 is conditional.
- **The heaviest hosts alone do not settle it:** they ask for f = 3 here and allow no braking in the blind program. The verdict rests on the lighter hosts.
- Star masses of close companions may be read wrongly by DESI. From 100 kpc outwards the answer is the same.

## Checks

The split adds up to WFI5's own counts to 1e-13. The first model failed its known answer (it needed 0.31 to 0.46 of its braking): its companions started on orbits that were too small; published arrival orbits repaired it before the criteria. The first way of fitting, in logarithms, failed its planted answers and was replaced, also before. After the sky was opened the fit's grid proved too coarse (D5); 28 planted answers off the grid come back with the new fit. The blind program found again planted strengths of 0, 0.35, 1 and 2.5 before it read the sky.

**Expected before:** 1. BRAKING SEEN 0.85, fragile 0.1. 2. LIKE AN ORDINARY HALO 0.5, CANNOT TELL 0.35. 3. IT CAN 0.35, IT CANNOT 0.35, CANNOT TELL 0.3.

Files: `brk1_orbit.c`, `brk1_orbits.py` (companions falling in), `brk1_box.py`, `brk1_model.py`, `brk1_yard.*` (known answer 1), `brk1_fit.py`, `brk1_mocks.*` (known answer 2), `brk1_real.*` (sky, frozen fit), `brk1_fine*` (D5), `brk1_after.*`, `brk1_again.*` (post hoc), `blind_second_program/`, `DEPARTURES.md`.

Published inputs: Boylan-Kolchin, Ma & Quataert 2008; Fakhouri, Ma & Boylan-Kolchin 2010 (numbers seen in a summary only); Jiang et al. 2015; Jiang & van den Bosch 2016.

## Addendum, 23 December 2026 (from WFI20, nothing recomputed here)

The second way of making halos lighter (point 3 of "What to make of it") has a flaw of its own: the raised hosts are less and less alone, up to 18 in 100 of the heaviest class are then satellites of something heavier, and they bring companions along. Kept strictly alone, companions fall as halo mass to the power 1.2, 1.1, 0.95, between the first way (1.7) and the second (0.65 to 0.8). The words are the same in both ways, so they stand; "no longer fragile" in point 3 should not be quoted. WFI10 has been done again there.

Termination line: BRK1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
