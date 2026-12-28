# OWH9 departures and additions

Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 are FITTED; alpha and the rules of touch are set by hand; footings never pooled. [Frozen criteria](FROZEN_CRITERIA.md).

## D1. The settings, chosen by the known answers alone (25 December, before any fall; three of them changed by D5)

No fall has been run with this program. Settings, once for every run:

| what | value |
|---|---|
| calm bits | 8,000 in every run, 4,000 of them to each of two equal halos: twice OWH8's. Bits of ordinary matter as in OWH8 |
| a cube is cut in eight where it holds | more than 3 calm bits; once cut it stays cut until it holds 1 |
| smallest cube | 0.25 kpc |
| points of measure | 2 x 2 x 2 in a cube with a bit in it, every other one of those eight in an empty cube |
| blurring | 0.59 of the cube's side, 0.4 in empty cubes, never less than twice the radius at which one bit pulls with a0 |
| cubes cut anew | every 8th outer step |
| steps | OWH8's |

The check after the vote uses half of every step, cuts at more than 2 bits, and a blurring of 0.65. (A cut at more than 1 was tried on the lump: the grain of the single bits then rules, and the push goes wrong by its own size.)

**What was tried on the way,** all on the lump of known answer 2 and on lone galaxies: a Plummer blurring (forces 10 to 30 per cent low, dropped for one that dies off faster); 4,000, 5,000, 6,000 and 8,000 calm bits; cuts at 1 to 16 bits; blurrings of 0.32 to 0.8; 8, 4 and 1 points in empty cubes; a blurring that follows the crowding of the bits instead of the cube (no better, taken out). The first settings (4,000 bits, cut at 8, blurring 0.42) ran one lone galaxy of 1e10 to the end, worst 0.027 dex, and three part of the way; those runs are set aside and count for nothing.

## D2. With D1's settings known answer 2 misses its letter in one number of 48 (D5 changes this)

The criteria ask for pull and push within 5 per cent of the round sums at every shell with 100 bits or more inside. The settings were chosen on one set of seeds and tried on seeds never used before. That was done twice:

| settings | seeds | shells of 100 bits or more, pull and push | over 5 per cent |
|---|---|---|---|
| blurring 0.55 | 31 to 42 | 48 numbers | 1: push +6.3 per cent |
| blurring 0.59 (kept) | 201 to 224 | 48 numbers | 1: push +6.3 per cent |

It is the same number both times: the push at 7 kpc from the middle of the lump that ends at 40 kpc, where 117 bits lie inside. A single draw of the bits moves it by 8 per cent, and the mean of 24 draws is known to 1.6. On the seeds used for choosing it was +4 per cent. A larger blurring lowers it and lifts the misses of the pull, which stand at 4 to 5 per cent. **This kind of program ends at about 5 per cent where 100 bits lie inside. More bits only move that place inward.**

Tuning stops here. Trying seeds until one set passes would not be a test.

**So the letter holds: known answer 2 fails, and this program has no vote.** The falls are run all the same, because no other program follows the law where the charge may lie anywhere, and because OWH8's push is wrong by its whole size there. What comes out is called **a READING, NOT A VOTE**, in the output, on the page and wherever it is quoted, whichever way it falls. Lines, counts and words are those of section 3, unchanged. Section 5's "this lane's is the one to quote" falls away; what may be said is that OWH8's program breaks the law in the falls where knots form, and what this reading shows in the same falls.

## D3. The other known answers so far ([owh9_known.out](owh9_known.out))

- **1, slope: PASS.** Worst 7.5e-4 of 1e-3.
- **3, a knot must open: PASS at both masses.** In this program the knot blows open and no ball anywhere has an own pull above 0.4 a0 at a quarter and at half a billion years. In OWH8's the same knot stands still for the whole time, with an own pull of 2 a0 beside a galaxy of 1e10 Msun and of 24 a0 beside one of 1e11.
- **5, touches: come back,** 0.990 to 0.998 of the textbook's number, momentum kept.
- **4 and 6,** lone galaxies and sabotage, run first in the queue, before any fall is read. If a lone galaxy misses 0.05 dex, no fall is read.

## D4. The same sums, faster (25 December, before any fall was read)

The queue was started, stopped after about two minutes with nothing finished, and its four beginnings thrown away. The sums on the graphics chip now run through memory in a better order and in groups of 32. The program before and after gives the same digits, byte for byte, for the lump test and for the first 0.05 billion years of a fall, places included.

## D5. New settings, because the energy ran away; with them known answer 2 passes (25 December, before any fall)

**Why.** D1's settings were started on the four lone galaxies. Their energy climbed steadily, by about 0.005 of the binding in a billion years at 1e10 Msun and 0.02 at 1e11. Over 6.5 billion years the heavy ones would have passed the 5 per cent at which a reading is lost, and so would every heavy fall. The books say where it comes from: the cutting anew. Each new set of cubes adds a little, nearly always upward. The runs were stopped (none past 3.5 billion years), set aside, and count for nothing. No fall had begun.

**What cures it.** Cutting more or less often does not (every step, every 2nd, 8th, 32nd tried). Two things do: a larger smallest blurring, so that one bit alone never pulls with more than 0.13 a0 (before: 0.2), and all eight points in empty cubes too. The climb falls to about 0.003 in a billion years at 1e11 Msun on alt, the worst case.

| changed | D1 | now |
|---|---|---|
| smallest blurring, in radii at which one bit pulls with a0 | 2 | **2.5** |
| points in an empty cube | 4 | **8** |
| blurring, in sides of the cube | 0.59 | **0.57** |

All else as in D1. The check after the vote takes the same two changes.

**Known answer 2 again.** The larger smallest blurring also takes away most of what made D2's number miss, the grain of single bits. Chosen on seeds 101 to 124 (with blurrings of 0.55 and 0.59; 0.57 lies between); tried once on seeds 301 to 324, never used before: **all 48 numbers within 5 per cent, the worst 4.0.** The number that missed twice (+6.3) is now +1.0.

**So D2 falls away: known answers 1, 2 and 3 pass, and the program votes.** It is the third settings tried on fresh seeds, and the page will say so. The change was made for the energy, not for that number, and before any fall. Anyone who thinks a third try is one too many may read every word of this lane as a reading only.

- 1, slope: PASS, worst 9.3e-4 of 1e-3 (one bit of 1e10; the next is 1.4e-4).
- 3, a knot must open: PASS at both masses, as in D3.
- Also looked at, no line set: the price of a bit's going over, from the chip against the whole energy summed anew. It agrees to about 1 (km/s)^2 where prices are hundreds to thousands, at 1e10 Msun.

## D6. Did the older falls hold knots too? (25 December, 09:21 EST, before any of these runs)

[OWH3](../OWH3_a_real_collision/RESULT.md), [OWH5](../OWH5_only_motion_pays/RESULT.md) and [OWH7](../OWH7_a_small_halo_falls_in/RESULT.md) used the push that does not see far lumps. Their pages say so, and that nobody has looked. This looks. [owh9_older.py](owh9_older.py) builds each program from the commit its votes were run with, adds one line that writes out where all bits are, and runs the voting falls again: OWH7's rule P, its row Pg and its rule M, OWH3's vote, OWH5's vote, 80 falls. Where the printed text comes out the same byte for byte, it is the very run that voted.

**How it is read,** with OWH8's D11, unchanged: a fall whose calm charge sits to 0.05 or more in forbidden balls, on the mean of the last billion years, HAS KNOTS and gives no reading. Then each page's own count is taken again without such falls, and written beside its word:
- the good word of OWH7 (1e11 Msun holds, 4 of 4 on both footings) stands if 3 of 4 clean falls remain on the law;
- a bad word stands if 2 or more clean falls are off the law at that mass;
- Andromeda's clock (OWH7's D5) needs its falls clean at the printed times from 1.75 to 2.25 billion years after the first pass.

**What this cannot show.** A clean fall had no knot. It does not show that the push was right everywhere in it: thinner lumps far out felt too little push as well. Only a program that sees every lump can show that, and OWH9 runs OWH8's rule, not these.

Seen before writing this: the four lone galaxies of the queue (three finished, worst miss 0.016 dex), and the first OWH9 fall, alt, 1e10 Msun, equal, head on, up to 3 billion years. No knot count of any OWH3, OWH5 or OWH7 fall.

Expected: OWH7's P at 1e11 clean in all 8 falls 0.65; OWH3's heavy head-on falls with knots 0.4; OWH5 clean 0.7.

## D7. A wrong number in the output of known answer 3 (25 December, 09:45 EST)

[owh9_known.out](owh9_known.out) gave how wide the knot is as "half of its bits", taken from the last 800 calm bits. Beside a galaxy of 1e11 Msun most of the knot's bits fly apart faster than w_b and break. They are calm no more, and bits of the galaxy were counted in their place. So the three widths for this program at 1e11 Msun (171.3, 151.2 and 145.4 kpc) were wrong. Read again from the stored places, for the knot's own 800 bits:

| this program, 1e11 Msun | start | 0.25 billion years | 0.5 |
|---|---|---|---|
| still calm | 274 (after the first step) | 198 | 198 |
| half of the 800 within | 3.6 kpc | 1,222 kpc | 2,442 kpc |

The other widths stay as they are. **The PASS does not change:** it is read from the own pull of balls of calm charge (0.40 a0 at most) and from the share in forbidden balls (0), which had no such fault. The knot opens faster than printed, and three quarters of it break on the way. The output now has the right lines.

## D8. Runs can now be saved and gone on with (25 December, 11:15 EST)

The computer went down at 10:24 for a reason that had nothing to do with this lane, and every run under way was lost: the sabotage at 1e11 Msun (5.25 of 6.5 billion years), three head-on runs, four of the older falls (D6), two of OWH10's lone galaxies. Runs that had ended are kept. [saves.py](saves.py) adds one block to the program: at the head of a step it writes down everything that is carried from step to step, every ten minutes, and a run that finds such a file goes on from it. Nothing else is changed; owh9.m stays as it was.

Tested by [saves_test.py](saves_test.py) on the first 0.1 billion years of a head-on fall, for OWH9's and OWH10's program: old program, saving program, and saving program killed three times and resumed. The printed text is the same byte for byte in all three, and so are the places, speeds, masses and marks of every bit. The centre that is written at the head of each stored frame differs in its last digit (1e-13 kpc); nothing is computed from it.

All stopped runs were started again from nothing. What they had printed is set aside, and the new text must agree with it line by line: a second check over a longer time.

## D9. The controls first (25 December, 20:50 EST)

The off-centre falls were to run in turns, one of this lane's own and its control. Now all 24 controls run first, then this lane's own at 1e11 Msun, then those at 1e10. The controls serve [OWH10](../../closure_2026_12_25/OWH10_empty_space_lies_lower_in_a_halo/FROZEN_CRITERIA.md) too, which cannot be graded without them. Which runs are made, their settings, the lines and the words stay as they are. **Not blind:** seven of this lane's eight head-on falls had been read: five on the law, two off it (equal halos of 1e11 Msun, alt -0.102 and canonical -0.175 dex).

## D10. The finer runs after the vote (27 December, 17:07 EST, first printed as 17:12, a wrong clock time; before any of them; the vote is graded)

The page asks for two falls of each ending once more, with half of every step and smaller cubes, and does not say which two. As in [OWH10](../../closure_2026_12_25/OWH10_empty_space_lies_lower_in_a_halo/DEPARTURES.md)'s D6: **on each footing and for each ending the two with a reading whose worst miss lies nearest to the line,** so those most likely to turn. That is seven falls, because on alt only one fall is off. [owh9_fine.py](owh9_fine.py) picks them from [owh9.out](owh9.out) and runs them two at a time, with the settings that `FINE` in the program has held since D5.

**How they are read.** A fall that ends on the other side of the line turns, and the word of its footing is then FRAGILE. **That holds too if its energy strays by 5 per cent or more.** OWH10's finer runs showed that energy strays more in them and not less, because the cubes are cut anew twice as often; a line on energy should not save a word. A fall that stays on its side but has no reading leaves the footing "without a word" on this point.

**Not blind:** the whole vote and all of OWH10 have been read. **Until they are in, both words of this lane are to be quoted as FRAGILE.** On alt the word needs six readings at 1e11 Msun and has six, and its one miss is 0.102 with the line at 0.10. Expected: alt FRAGILE 0.6, canonical FRAGILE 0.5.

**D11, 27 December, evening, after the vote and no part of it.** [owh9_where.py](owh9_where.py) counts from the stored places how much calm charge lies beyond the edge of the resting halo, for this lane, OWH10 and the controls. No line was set beforehand, and no word depends on it.

**D12, 28 December, after the finer runs and no part of any vote.** One finer run missed by 0.52 dex, because its two galaxies had parted. [owh9_apart.py](owh9_apart.py) counts from the stored places, for this lane, OWH10 and the controls, whether the two galaxies end as one (their stars' median places closer than 5 kpc) and whose charge is whose. The page's line does not ask for it: it reads the pull about one galaxy, for the ordinary matter about it. The words stay what the letter gives; the result page says in its title what they leave out.

Termination line: OWH9 departures; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
