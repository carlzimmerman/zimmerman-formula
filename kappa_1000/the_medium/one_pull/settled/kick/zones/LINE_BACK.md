# How much cold matter comes back to a galaxy inside a cluster? Rule and lines, written before the runs (27 December 2026)

**Question.** [No switch is quick enough](SWITCH.md) hangs on one thing. With all the cold matter back at once, a switch that answers at once would pass everything. My main rows took what comes back to a galaxy that is *alone* ([refill.out](refill.out)). In a cluster it has never been run.

"Cold matter" here is the cold dark energy that clumps, followed as pieces of a field. No particle is meant.

## What moves it

1. **At the start** (redshift 0.5) a galaxy with the law on has almost no cold matter inside 30 kpc, but a lot waiting further out: 10 times its ordinary mass inside 300 kpc for 1e11 Msun ([start.out](start.out), made before this page; it holds no answer). Alone, that is what falls back.
2. **In a dark place** cold matter feels the whole pull A, of galaxy and cluster together, like everything else.
3. **In a lit place** the clock counts the cold pull. The energy behind it is c A.g_c, and from that energy the pull on cold matter is

   A - [the part of c A without curl]

   For one round lump this is A (1 - c), so nothing at all when lit, as in the runs before. **In a cluster it is not nothing.** A lit ball in an even pull lets two thirds of it through (by hand: the part without curl of an even field in a ball is a third). So the old zone, which stays at its place, holds cold matter back while the galaxy falls on.
4. The kick at the zone's edge acts on it as before, while the edge is lit.
5. Cold matter pulls on itself. When it first turns back it gets the same sideways speed as in the kick's program.

## The runs

Everything as in [LINE_SWITCH.md](LINE_SWITCH.md): places at rest, straight fall from rest at 5 Mpc, 2 to 1 Mpc read. New: about 60,000 pieces of cold matter round each galaxy, out to four zone radii, moved at every step and handed back to the solver. Two programs: `cold_one.py` (on `rest_one.py`; cold matter's own pull taken as round) and `cold_two.py` (on `rest_two.py`; other steps, other random numbers, its own pull not round).

**Kind to the clock:** the galaxy brings its whole surroundings along as if it had lived alone until the fall. Nothing has been stripped before.

## Known answers first

| | line |
|---|---|
| (a) alone, law off for good at the start: cold mass inside 30 and 100 kpc, mean of 1 to 4 billion years, against `refill.py` | within 0.15 and 0.5 of the ordinary mass |
| (b) alone, law stays on: cold mass inside 30 and 100 kpc against the kick's program | the same |
| (c) a galaxy that never had the law falls into the same cluster: its inner 30 kpc must not be taken apart by my program | at least 0.8 of it kept against the same galaxy alone |
| (d) lit ball in an even pull: two thirds gets through | 3 per cent |

## Lines (canonical and alt, never pooled)

Z1, Z2, Z3 as in [LINE_SWITCH.md](LINE_SWITCH.md), unchanged, with a switch that answers at once.

- **IT DOES NOT COME BACK:** Z3 still FAILS in both programs. Then [SWITCH.md](SWITCH.md) loses its first weak row and its word stands on firmer ground.
- **IT COMES BACK:** Z1 SAFE, Z2 and Z3 PASS in both programs. Then a clock with a quick switch is not ruled out by these galaxies, and SWITCH.md's word falls.
- **STRAINED:** anything between, where the programs agree.
- **CANNOT TELL:** the programs give different words, or their pulls differ by more than 0.05 dex at the half-light radius or 0.10 at 10, 20 or 30 kpc.
- **FRAGILE** if a row changes the word:
  - 20 million years for the switch;
  - cold matter in a lit place feels nothing at all, cluster included (the simple reading of point 3);
  - no kick on it; no sideways speed;
  - clusters of 1e14 and 10^14.5 Msun;
  - a fall from rest at 3.5 Mpc; a start with 600 km/s inwards;
  - pieces, places and steps twice as fine;
  - **a long stay:** the galaxy has spent 4 billion years on a round orbit 1.5 Mpc from the centre with the law off everywhere, and holds the mean of years 2 to 4;
  - one in two discs really inside.
- **Told beside, no vote:** the share of what a galaxy without the law would hold inside 10, 30 and 100 kpc.

## Not blind

I know the discs, all rows of SWITCH.md and that alone 0 to 0.6 comes back inside 30 kpc.

**Expected:** IT DOES NOT COME BACK 0.85, STRAINED 0.08, COMES BACK 0.02, CANNOT TELL 0.05.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
