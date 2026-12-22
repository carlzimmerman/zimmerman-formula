# BRC1 DEPARTURES

- **D1, the word.** Row R1a asked for the law within 1e-3 and also for "H > 0 and rising". H is positive but not rising. By my own rule that is a missed A row, so the word by the letter is FAILS AT R1a. I set the clause because I took one crossing of H with the halo's pull for
  granted. The energy is defined by an integral and needs no such thing; the programs now handle several crossings, and every bound used (0 <= open mass <= Mb) holds anyway. Both words are given; I do not choose the kinder one.
- **D2, a hand claim taken back.** Section 1 (i) said the pull steps at an exactly balanced pair. It does not at power 1/2: the coefficient is zero. Rows R4b and R4c are read with the measured powers.
- **D3, another.** By hand the push on cold matter between two bare galaxies was 1.4 times the pull on the midplane near 0.8 d. Found: at most 0.97 on the midplane, up to 1.7 off it. R5e is missed as expected, elsewhere.
- **D4, repairs before the final runs.** The first version of the peak follower counted some peaks twice, lost others near a merger, and summed badly next to a dying peak and where a ball's edge crosses a small lump. R2a then missed its line (1.3e-4 and once 1.4e-2 against 1e-4),
  and R3 for equal masses was far off: up to 3.5 times the formula in one version, the wrong sign in two, then 0.69 of it, while unequal masses were right for T1 throughout and within 7 per cent for T2. The lines were not moved; the program was.
  I looked for these faults because R2a and R3 missed. No such alarm exists for the rows without a known answer (R4a with halos, R5e), so those rest on the slope test of R2a and on the second program, which was run on the clouds of R2 and not on them.
- **D5.** The programs were committed (d7c17cb2a0) after first outputs had been seen and these repairs made, not before the first number. After that commit: one check of the crest formula against 1681 lumps was added to `brc1_discs.py`, and one Lean proof was mended.
- **D6.** The first set-up for R2c had no merger in time. It was replaced by one with close passes (six changes in the peaks). The first set-up held energy to 9e-5.
- **D7, added after the numbers, information only:** the table of discs with a weaker slope; groups of galaxies with halos in R5e; fine steps for the count in R5c; the effect of forcing H to rise.
- **D8.** H for T2 is the solution with a bracket >= 0 that is exact wherever the bracket is open. BRC5 uses a least-squares answer; its leftover may differ.
- **D9.** `ball.c` is compiled at run time into the system's temporary folder; nothing built is kept in the lane.

Tried: 2 terms, 2 footings, powers 1/4, 1/2 and 1 for the balanced pair only, 3 clouds of lumps, 4 pairs, 5 galaxies in halos, 3 discs.
