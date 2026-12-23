# GSP2 departures and notes

2026-12-23, before any spectral age was fetched.

1. **ADDENDUM_A1.md:** one chosen star-mass error had been charged to both words; it is out of the first.
2. **Control 7, added, printed, no pass mark:** an age effect of 0.27 per unit of Dn4000, and gas share making up what is missing to -0.063. Control 6 plants age alone, and that is too weak to make the trend seen, so the gate closes and it shows little.
3. **The program was tried on stand-in ages** (made from colour, for half of the discs) and made-up speeds, 10 samples each. The words came out as planted: gas share drives, 19 of 20 DOES NOT CARRY IT and one CANNOT TELL; age drives, 20 of 20 PASSENGER; both, 20 of 20 A PART. These are trials of the program, not the controls. The controls use the real ages.
4. **Seen on the trial:** with age effects of the size one would guess, the second word reads STAR MASSES COULD DO IT in all 20. That word then means "not excluded".

## After the runs

5. **A fault of the first program:** its false trends leave out that age tells which star masses are off. Found by the blind program, checked in `gsp2_false_trend.py`. The first run is kept as it was; its slopes for age are about 0.05 too high. The rules' words ("star masses wrong by 0.12 dex") did not say how.
6. **Which words control 2 bars** was left open by section 8. The first program's code and the blind program's plan both let it bar every first word, both before a real speed was read. That reading is kept.
7. The blind program ran its controls three times, each before a real speed was read, for the reasons in its plan. Its third round counts.
8. `second_program/table.npz` (3.8 MB, matched columns) is not in the repository; `common.py` makes it again.
