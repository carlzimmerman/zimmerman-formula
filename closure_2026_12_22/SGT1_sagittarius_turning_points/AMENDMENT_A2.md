# SGT1 amendment A2: the shortcut is replaced by a dwarf with living gravity

Written 2026-12-22. Still true: no stream has been made from the real dwarf's position, no star of the real stream has been looked at, and form B's field has not been run.

**What happened.** My own simulation repeats the paper's three-part-galaxy stream (57.5, 99.1 kpc, 112.0 deg against 57.2, 100.3, 110.6 published), so the simulation is right. Gibbons' shortcut (stars let go steadily at the two tidal points) passes KA1b in (b) and (c)
and FAILS in (a): trailing turn 11.9 kpc too far, angle 7.9 deg too small; in (d), the heavier dwarf, by 24.7 kpc and 21.5 deg. The one repair allowed by A1, a factor on the release distance (0.4 to 1.0, with random speeds of 5 to 15 km/s), does not mend it (scratch scan, printed in DEPARTURES.md).
Its stars leave with too much energy when the dwarf is heavy for its galaxy, and Sagittarius is.

**The change.** The shortcut is dropped. The dwarf is a Plummer sphere of stars whose own pull is worked out at every step from the mass the stars themselves have inside each radius (rounded over spheres, softening 0.1 kpc). It loses stars when the Galaxy takes them, with no release rule and no free number.
Its centre follows the path worked back from today's place and speed. The free number sigma disappears; mass (1e8 to 5e9), size (0.2 to 2 kpc) and start (1.5 to 5 Gyr ago) stay, so there is one free number fewer than frozen. Variant v6 (stars let go only near the closest passages) loses its meaning and is replaced by v6b: the dwarf's mass held at 1e9 Msun or more.
**Same lines, same runs:** KA1c is passed if in (a), (b) and (c) the new program and the simulation agree within 3 kpc, 5 kpc and 5 deg, and also in a second set of simulations of (a) and (c) with other random numbers. (d) is printed and enters the accuracy. Accuracy: the largest difference over all runs, at least 1.5 kpc, 3 kpc, 3 deg.
If KA1c fails: NO VERDICT, and only comparisons between fields made with the same program are printed.
The best stream of each field is run again with the full simulation at the end; if a word would change with it, the word is FRAGILE.
