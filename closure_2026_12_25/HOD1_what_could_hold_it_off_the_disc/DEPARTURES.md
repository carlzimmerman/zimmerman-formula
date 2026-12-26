# HOD1 departures

- **D1.** Part A2's helper (option `need` of `hod1.c`) first gave the round state half its cold pull: a name used twice inside one macro. Seen because the sideways hold came out at 0.74 of the ordinary pull where next to nothing was expected. Mended before anything was written up; the round state's speed at the Sun is now a known answer of `hod1_need.py`. The runs do not use this helper.
- **D2.** To save time the runs with floors were started together with the known answers, not after them. None was read before the known answers were graded.
- **D3.** Part A3 is worked out for share 0.3 at strength 1 and uses HTG1's sums for 1e11 Msun (clumps, blow-outs, infall: 1.1e40 erg/s; all supernovae 2.1e42).
- **D4.** Part A4 in Lean covers three families of laws: the whole pull with a factor that depends on its strength; the charge's own pull with a factor that depends on the ordinary pull; and charge that feels only a part of the ordinary pull.
- **D5.** `hod1_grade.py` was extended while the runs went on to print the four growths and the rows of the values that pass; words and lines are the page's.
- **D6.** By the page a value goes on to the other three growths only if it passes the first. No canonical value did, so canonical was run on the first growth only.
- **D7.** The brief of the second program gives the depth y with the wrong sign in its formula ("edge minus place"), against its own words "positive inside". Its author saw it and took the size. This program does the same.
- **D8.** Known answer 3 (uniform gas) was built into both programs, but no result of it was on file when the runs were read; the grading counted 8 of 8 without it. Seen while this page was written. Run then with [`hod1_gas.py`](hod1_gas.py) on the same binaries: 14 of 14 within the line.
