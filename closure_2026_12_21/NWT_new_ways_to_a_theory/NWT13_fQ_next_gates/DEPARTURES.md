# NWT13 departures from CANDIDATES.md

1. **Hand expectation wrong, word unchanged.** I expected the tr equation to forbid any expansion rate where dF/dr is not zero. The full
   system allows a rate v if it is the same at every radius and the coincident time also rescales (T_tt/T_t = -v). The fail comes from
   Q = -(6 v^2 + 2 g^2/c^4) and continuity into the cosmic value instead. This was seen in a scratch probe of gate 2a, run after
   CANDIDATES.md was committed. Its equations are recomputed in `nwt13.py`. The pass line (0.1 dex at y = 0.1) was not moved.
2. **First run of gate 1a stopped.** I had assumed that b' drops out of Q. It does not, so the radial equation is differential, not
   algebraic. The step was rewritten; the conclusion (isotropic, equal potentials, the law) is the same and now needs F' not zero.
3. **One check was mis-coded** (the two equal angular entries of the connection were treated as independent) and printed FAIL once
   (8/9). They are now identified before solving: 9/9. No number changed.
4. Gates 3, 4 and 5 were not run: the lane stops at the first real fail after one rescue.
5. The size of the metric's possible time change was added to the output after the word was known. It is information.
