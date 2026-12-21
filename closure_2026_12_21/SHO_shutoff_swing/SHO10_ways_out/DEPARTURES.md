# SHO10 departures

1. All versions were written into CANDIDATES.md in one batch before the script, not one at a time after each failure. No
   version was added later.
2. M5d: the scalar was chosen because its Delta has a closed form, so 2(1/c - 1) was known by hand when the entry was
   written (the entry says so). M7-c1 (c = 1, Delta = 0) follows from it at sight. The estimates that sink M5e and shape M5f
   were also made by hand first.
3. After the first full run the script was changed three times: a symbolic extraction bug in the kinetic coefficient,
   a finer-grid column and an interpolated point term for the released wall (M4d), and one extra sign check for M5f. No verdict
   changed.
4. Not blind: kappa = 1/2 and its Delta = 32 pi were known throughout, and are used to set widths in M4b.
