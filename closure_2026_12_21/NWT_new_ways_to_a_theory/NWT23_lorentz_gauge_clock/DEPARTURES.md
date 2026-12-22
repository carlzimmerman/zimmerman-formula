# NWT23 departures from CANDIDATES.md

- D1. Three runs of `nwt23.py`; the first two are kept. Run 1 (`nwt23_FIRST_RUN_faulty.out`, `nwt23_FIRST_RUN_faulty.py.txt`): the check of the
  clock's equation mixed "A fixed" with "a = A phi fixed", and the shells orbited a point mass with too long a step; radial orbits were thrown out
  and the word printed was SUPPLIES THE COLD PART. That word was a numerical fault. Run 2 (`nwt23_SECOND_RUN_faulty_control.out`): a cusped
  galaxy; the new energy control failed (1.6 against a line of 0.03) and the word was not used. Run 3 (`nwt23.out`): a smooth galaxy
  (Plummer, 3 kpc), step 0.5 Myr, 500 shells; energy kept to 5e-6. The word did not depend on the choice between runs 2 and 3.
- D2. Rows not promised in CANDIDATES.md, added after run 1 and printed beside: baryons that appear only at z = 6 or 2, with a smooth sea or with
  the leftover's own clump, and streams deleted after the first pass. They do not enter the word, whose rule reads the row fixed in advance
  (galaxy present from z = 30, lowest of four angular momenta). Run 1 already showed the late, smooth-sea row below the line; it is
  reported in RESULT.md as a condition on the word.
- D3. The clump size used beside (excess 0.12 at 4e11 Msun, z = 30) is a standard one-sigma value from memory, not computed here.
- D4. The allowed drift of G (about 1e-13 per yr) and the wave-speed window are literature values from memory. Step 3's rescue misses by 7e4 and
  is an estimate good to factors of order one, not a solved field equation.
- D5. The sources were read through a page reader (1807.01100, 2507.00968) and as extracted text (2306.00963). The spin-0 perturbation result
  (vanishing sound speed), the static no-go at beta not zero and the wave-speed formula are READ from 2507.00968, not re-derived.
- D6. "Preferred frame" was not computed as post-Newtonian numbers: at g_- = 0 the theory is general relativity plus dust, which has none beyond
  the dust's own density. A quantum strong-coupling scale was not computed.
- D7. A flaw of the frozen step 6: the disc limits 0.33 / 0.19 are extra mass on top of the law, so they judge reading L (the law added by hand)
  and not reading T (the theory alone, which has no law). Reading T's fail rests on the record's row read beside it (cold halos with
  Newtonian gravity on SPARC, 0.1535 against 0.0660, RVL1), not on the shell numbers.
