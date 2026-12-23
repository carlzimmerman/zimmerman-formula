# WFI7 departures and mishaps

1. **The machine restarted at 19:58 on 22 December and the temporary folder was wiped,** after the KiDS reading was finished and before it was committed. Lens list, shear sums and simulated signals were made again with the committed programs, unedited, and the reading run again. Both outputs are compared in RESULT.md. No line, row or program changed in between.
2. **The new sky's blocks no longer come in random order.** Addendum A1 said so; from 19:35 the lane SUP2 fetches first the patches with most lensing information per row (positions and redshifts of its pairs, never a shape; its addendum A3). That cannot favour an answer, but the part read here leans to sky where DESI has more lone galaxies.
3. **The first small build of the new sky** (120 blocks, noise on f_light 0.113) was lost in the restart. No tangential signal had been printed from it.
4. **SUP2 changed how it stores its blocks** (whole numbers). `wfi7_new.py` was changed to read them, to use only blocks near DESI's lone galaxies, and to need less memory. Same numbers for the same blocks.
5. **The loop check first printed FAIL** (`wfi7_shear_kids.out`): only the outermost ring differs, where FSK1's loop leaves out the corners of its square. The check was rewritten to judge the ten inner rings and to print the last one (`wfi7_shear_kids_loop.out`). Done before the reading; the sums did not change.
6. **Written after the KiDS reading, so post hoc:** `wfi7_outside.py` (does this shear program give published lensing back?) and `wfi7_all.py` (the same comparison without the lone rule). Neither has a word.

7. **After the restart the KiDS reading was run again on rebuilt files:** every line and digit the same.
8. **Check (d) failed on the new sky** (extra sources round heavy red galaxies). Addendum A2, committed before the reading, says what they are, how they are taken out and what the failure costs. `wfi7_new.py excess`, `extra` and `repair` belong to it. Check (d) counts sources, so it still prints FAIL after the repair; that is how it should be.
9. **The new sky is read on 324 blocks,** listed at 20:45, the first build with noise 0.05 or less. Blocks that came later are left out.

10. **A2 quotes a number for the pointing of satellites (-0.004 +- 0.003) from memory.** The abstract of Sifon et al. 2015 says only that none is found. RESULT.md uses the words, not the number. Nothing computed depends on it.
11. **Written after both readings, so post hoc:** `wfi7_rival.py` (the same freedom for both sides; DECADE's near bins against its far ones).

Termination line: WFI7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
