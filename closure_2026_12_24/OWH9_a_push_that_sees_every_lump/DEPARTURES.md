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

Termination line: OWH9 departures; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
