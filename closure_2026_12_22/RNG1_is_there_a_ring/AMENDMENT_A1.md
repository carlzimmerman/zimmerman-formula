# RNG1 amendment A1: the two checks were drawn wrongly

Written 2026-12-22, after `rng1.py known` and before `rng1.py fit`. The measured columns have been read off the figures (rng1_data.json), and I have looked at them; no f has been computed.

1. **KA1 failed as drawn** (0.82 for the wide ring, 0.68 for the ring of the test, line 0.90). The line was wrong, not the program: a ring 2 to 4 kpc wide pulls sideways too, so its pull toward the plane at 1.1 kpc is smaller than its column.
   New KA1: the same pull worked out a second way, by adding up thin rings (elliptic integrals), at 9, 11.5 and 13 kpc, must agree within 2 per cent. Result: equal to 0.01 Msun/pc^2 at all six places tried. PASS. So the ring adds at most 13.7 (canonical) and 11.0 (alt) Msun/pc^2, not the 21 / 17 of my hand estimate; the test is less sharp than section 2 says.
2. **KA2 failed on canonical** (74.7 against 70.8). I had quoted the record's 70.8 for the wrong reading: the sealed table gives 74.83 / 76.26 for RM-v, the adopted round reading, and 70.89 / 72.19 for RM-phi. Mine are 74.7 / 76.1 and 70.8 / 72.1. PASS within 0.2 per cent.
   Both readings are run; RM-phi is added as a printed variant and decides no word.
3. The two sources print no numbers for their columns. They were read off the authors' figures; how, and the choices made for joining Cheng's two star groups, are in rng1_data.json, written before any prediction was computed.

Nothing else changes.
