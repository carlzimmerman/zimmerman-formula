# PRG1 departures

**D0 (program faults, before any output file was written).** Two faults in `prg1.py` were found by the first `checks`
runs and fixed: ODF1's accelerations were multiplied twice by the unit factor in the K_z function, and a variable name
(`ODF`) was used for both ODF1's folder and the solved fields. No table, prediction or known answer had been written.

**D1 (pre-result, after the fetch, before any program number).** ATNF prints an error for DIST_A. The frozen rule
(section 3) gives DIST_A a fractional error of 0.2 whatever ATNF prints; kept. 20 pulsars use DIST_A.

**D2 (after the first full run; code fix, no data).** Section 5 asks for the ratio K_z(R0, 2.0)/K_z(R0, 1.1), but the
program's R grid (4 to 16, step 0.5) had no R0, and the first run printed the ratio at R = 8.0. R0 = 8.122 kpc was added
to the K_z grid and the whole program re-run; the pulsar part is the same code and input. The sealed files are the
second run's, and a third run, with no cache, gave byte-identical files.

**D3 (POST_HOC; cannot turn the word).** Sabotage S5 (the radial term of Sigma(<z) doubled) **did not bite**: on ODF1's
McMillan row at (R0, 1.1) the radial term is only 0.3 % of Sigma (the rotation curve is nearly flat there), so S5 moves
Sigma from 92.97 to 93.25, not by the frozen 1 %. So by the letter of section 12 the word is NOT SEALED. After this was
seen, `prg1_posthoc_sigma.py` tested the same integral, unchanged, on a Newtonian Plummer sphere whose column density
is known: within 8.1e-4 at R = 2, 3 and 8.1 kpc, but 2.0e-3 at R = 0.5 kpc (h = 0.05 kpc across a 1 kpc core), so it
misses its own line of 1e-3 there; the K_z tables start at R = 4. With the radial term doubled it misses by 47 % to
2,000 %: S5 bites there. This shows the radial term is computed; it does not change the word.

**D4 (information).** Section 5 asks which quantity separates ODF1 from the rivals "by the largest fraction of ODF1's
own row spread". `prg1.py` printed the largest same-row gap as a fraction of ODF1's value. `prg1_separation.py`,
written after the tables were made (it reads only them), prints for nine quantities the same-row gap and the cross-row
separation (ODF1's five rows against every rival row); RESULT uses that.

**D5 (information).** The planted-truth test of PL2 used the set that the frozen rule gives: the pulsars that pass PL1
against RM-v in 10 years, which are 2 on each footing (fewer than PL2's 3). It therefore tests the chi-square code, not
PL2's power sum on a set PL2 would accept.

**D6 (information).** The forecast anchor (section 7) is 70 orbital errors of the seen sets; the fitted slope in Pb is
-0.16, so the forecast orbital error is about 7e-11 to 9e-11 m/s^2 for almost every pulsar. It is a generic error, not
a forecast for each pulsar: optimistic for faint, distant pulsars, pessimistic for the bright ones of the timing arrays.
