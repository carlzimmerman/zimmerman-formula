# GTR2: two channels, in and out. Does the Milky Way's patch, fed by cold streams and emptied by a wind in a cone, end as the Milky Way with the rest of its matter outside? (frozen page)

1 January 2027. Committed alone, before the program and before any source is read for it. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind: I know MGO1's, SMZ1's and EJB1's numbers, and GTR1's first run (NOT EVALUABLE; on P1 at eps 0.2 it passed its word only with a galaxy of 38e9 Msun and no hot gas).

## Why

GTR1's one channel cannot let gas in and out at once. A wind either stays trapped or clears the whole halo, and in-falling gas either all shocks or (as first built) all drops in. Real galaxies of this mass are fed partly by cold streams that never shock, and blow their winds out in cones that leave most of the halo alone. This lane puts both into GTR1's program and asks for the Milky Way as it is, not only for "not more than is seen".

## The program (GTR1's core, with its addendum 1, plus two channels)

- **Two gas columns** share the pull: a cone holding a fraction f_cone of every gas shell, and the rest (1 - f_cone). The winds go only into the cone's column. Both feel the same gravity from all the matter inside (cold charge, both columns, the galaxy). Main f_cone = the share of the sky covered by a Milky Way-like galaxy's two wind cones, from a published opening angle (if none is read: half-angle 45 degrees, f_cone = 1 - cos 45 deg = 0.29).
- **Cold streams.** When a gas zone that has never been above 1e5 K first falls inside the virial radius, a fraction f_s(M_vir, z) of it goes straight to the galaxy, and the rest falls on and shocks. f_s is a published cold-accretion fraction of halos by mass and redshift from simulations (if none is read: 1 below 1e11.5 Msun, 0 above 1e12.5 at z < 1.5, and falling linearly in log mass between; at z above 2 the upper edge is raised by 1 dex).
- Everything else as GTR1 after addendum 1: the patch at X = 11.9 (0.93e12 Msun), Correa's history, Tozzi and Norman's cooling, Madau and Dickinson's shape for 90e9 Msun formed, eta = 1, winds of eps x 1e51 erg x 0.010 per Msun formed, drop-out only of gas once heated, the two pulls P1 (Newton, cold charge as mass) and P2 (the law on the ordinary matter only inside the virial radius), never pooled.

## The word (alt, X = 11.9), for each pull

eps on the grid 0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0. **The Milky Way as it is** means, today, all of:
- ordinary matter inside the virial radius at most C = 119.3e9 Msun (SMZ1's census: not more than is seen);
- hot gas (above 1e5 K) inside the virial radius at least 20e9 Msun (the lowest corona of MGO1, Nicastro 2016 A);
- stars kept between 40e9 and 70e9 Msun (54e9 measured);
- cold gas in the galaxy at most 30e9 Msun (12e9 measured).

Words:
- **THE MILKY WAY COMES OUT, AND THE REST IS OUTSIDE** if some eps at most 0.3 gives all four;
- **ONLY WITH STRONG WINDS** if that needs eps above 0.3, at most 1.0;
- **NOT THE MILKY WAY** otherwise. If so, the nearest run is named with which of the four it misses.

**FRAGILE rows** (each that turns a word adds FRAGILE): 1. f_cone halved; 2. f_cone doubled (at most 1); 3. f_s halved; 4. f_s = 1 - (1 - f_s)/2 (streams stronger); 5. eta = 0.3; 6. eta = 3; 7. Wechsler 2002's history; 8. twice the shells; 9. cooling twice as strong.

**Shown, no vote**: f_cone = 1 with f_s = 0 (GTR1's one channel); canonical (X = 16, P2 with canonical a0); X = 16, 17.6 and 23.2 on both pulls; for every run, the hot gas inside against MB15's 43e9, the gas outside and whether it moves out or falls back, and when it last crossed the virial radius.

## Checks (all must pass, or the word is NOT EVALUABLE)

- **K1, K2** as GTR1 (collapse time within 2 per cent; a balanced sphere within 2 per cent over 5 Gyr).
- **K3**: ordinary matter conserved to 1e-9 in every run, over both columns.
- **K4**: with no winds and no cooling, hot gas inside lies within a factor 2 of the virial temperature (both pulls).
- **K5**: with f_cone = 1 and f_s = 0 the program gives back GTR1's core to 1e-6 in the galaxy's mass (same run, same numbers) at eps = 0.1 on P1.
- **S1 (sabotage)**: eps = 0 must not give the Milky Way (no wind should leave enough outside and keep a corona with the right stars).
- **S2 (sabotage)**: no run may be counted in which any number is not finite; a run with one is reported and counts as failing all four.
- Leak grep before commit.

## Expectations, written before any source is read or line of code written

- P1: THE MILKY WAY COMES OUT 0.35, ONLY WITH STRONG WINDS 0.2, NOT THE MILKY WAY 0.45 (one dimension, hand-set channels, and the corona at least 20e9 is hard for codes that overcool). P2: 0.25, 0.2, 0.55.
- FRAGILE, if it comes out: 0.7.

## Limits, known now

- Still one dimension per column: no mixing between the columns, no discs, no satellites stripping gas.
- The stars' history is put in and capped by the reservoir; the channels' shares come from other people's simulations with particles, taken as gas physics.
- No win over ordinary halos: P1 is the same physics as an ordinary halo.
- Adopting anything is Carl's.

GTR2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
