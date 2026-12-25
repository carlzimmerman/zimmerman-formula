# HBM2 departures

**D1, 2026-12-25, before any spectrum was read.** NED's search page answered 503 (capacity) on the first request and after; its file server answered normally. The file addresses are therefore built directly: same site, same ALFALFA files, no search page. The folder number is taken from RAW10's 138 known addresses (folders run in order of AGC number) and neighbouring folders are tried when a file is not there.

**D2, 2026-12-25, before any fit.** One of the 45 (AGC 731641) has no spectrum on NED: C is 44. Control 1 crashed where a fake line fell in a gap of a spectrum; stretches with a gap are now passed over. The amount used to raise F's widths is the middle shift of 2 log (V sin i) between line and published width on the same 44, +0.118. A's alt numbers are HBM1's own runs; control 3 is made on canonical. After control 2 the 44 shifts were known, no D.

**D3, 2026-12-25, after the numbers.** Three checks written because the joint number lay below the average of A and C and the shared turbulence and rise had sharp walls: `hbm2_mix.py` (seeds, finer interpolation), `hbm2_dense.py` (line tables on 17 x 27 true nodes), `hbm2_bright.py` (without the galaxies above signal to noise 40; the 40 was chosen after seeing the list). They carry no word.
