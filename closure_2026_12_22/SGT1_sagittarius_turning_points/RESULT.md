# SGT1 result: the Sagittarius stream turns where form B's flat curve says, on both footings. An ordinary halo does as well

22 December 2026. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md) and amendments [A1](AMENDMENT_A1.md), [A2](AMENDMENT_A2.md), [A3](AMENDMENT_A3.md), [A4](AMENDMENT_A4.md), all written before any real star was looked at. What went differently: [DEPARTURES.md](DEPARTURES.md).
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

The stream's near turn, far turn and the angle between them on the sky (PS1 RR Lyrae): **47.9 +- 0.2 kpc, 100.4 +- 0.9 kpc, 101.0 +- 2.7 deg**. The program is good to 1.5 kpc, 5.5 kpc and 3 deg, and that sets the errors.

| field | turns and angle of its best stream | chi^2 for 3 numbers | word |
|---|---|---|---|
| form B canonical | 48.2, 99.5 kpc, 98.7 deg | 0.41 | **PASSES** |
| form B alt | 47.8, 98.9 kpc, 99.4 deg | 0.80 | **PASSES** |
| ordinary halo, two free numbers | 47.8, 93.1 kpc, 100.9 deg | 1.57 | PASSES |
| DESI's halo as printed | 51.9, 93.7 kpc, 112.4 deg | 15.2 | FAILS (not graded) |

No variant changes form B's word: without the Magellanic Cloud 6.3 / 7.1, Cloud fixed at 1.5e11 Msun 0.4 / 2.5, at 0.9e11 2.7 / 2.5, two other published readings of the sky, distances 5 per cent smaller, a heavier dwarf, the dwarf's distance free, flat discs 0.7 / 1.6.
**I had expected form B to lean or fail.** It does not.

**Reading rule, set in advance:** the rival passes too, so the stream does not choose between form B and an ordinary halo. It does not demand a falling curve.

**The curve the stream itself asks for** (a free curve, no star counts, Cloud free): 194 +- 9 km/s at 20 kpc, 190 +- 9 at 30, 183 +- 10 at 50, 174 +- 14 at 100. Form B: 188 / 183 / 178 / 174 (canonical), 195 / 190 / 186 / 182 (alt).
Without the Cloud it would fall faster (slope -0.144 against form B's -0.04, one to two errors), which is why older papers found a light Galaxy. The Cloud is there, so the version with it is the fair one.

**Independent repeat** (own program, own three numbers 47.4, 101.1, 107.0): canonical 0.6, alt 0.4, ordinary halo 0.2; without the Cloud 5.1 / 4.3 / 0.1. All PASS. It raises these points ([BLIND](BLIND/)):
- **The angle is less sure than my error says.** It moves between 94 and 107 deg with the place of the bins, because the far turn sits at the edge of the survey. The repeat's 107 is more than 6 deg from both published values, so by the letter of section 3 the repeat alone would read NO VERDICT; mine (101) is 2 deg from one of them. With the published angles both footings still pass when the Cloud is in; without the Cloud canonical LEANS AGAINST on both and alt on one.
- **The sky is measured from the Sun, the computed streams from the Galactic centre.** For one and the same stream the first way gives 6 to 8 deg less. Fitted again the sky's way: canonical 1.4, alt 1.6, ordinary halo 5.9. All pass.
- **The best dwarfs are too heavy today** (about ten times the real one). Holding today's mass near the real one: canonical 3.6, alt 4.6, ordinary halo 5.0. All pass, but then the far turn lies in the thin end of the arm.

**Full simulations** of the best streams (every star pulling every other, 6000 stars): canonical 0.6 to 1.4 in four draws. Alt 0.8, 1.4, 1.9, 2.1 and 8.0 in five draws of two streams. The 8.0 (p 0.046) is one draw whose angle came out at 112 deg; the average of the four draws of that stream is 47.3, 98.4 kpc and 107.4 deg, chi^2 about 2.7. One more alt draw shows no near turn because its dwarf ends 4 kpc ahead of the real one.

**How sure.** That form B can make the stream's turns: fairly sure. That this is evidence FOR form B: no. The test is blunt: the program's 5.5 kpc and 3 deg leave room for many curves, and the dwarf and the Cloud bring ten free numbers, six of them held by measurements.

**What no field gets right:** DESI's speeds along the leading arm (371 stars) are 24 to 28 km/s off in all fields alike, the known trouble with that arm. 

Files: `sgt1.py`, `sgt1_more.py`, `sgt1_full.py`, `sgt1_desi.py`, two C programs, with outputs; computed streams in `runs/`.
