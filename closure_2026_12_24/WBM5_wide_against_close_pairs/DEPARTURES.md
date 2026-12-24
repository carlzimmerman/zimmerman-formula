# WBM5 departures

**Before the real speeds were read**

1. **Fewer skies than written in section 7's help cases.** The rules say 128 for every case but the main one. All voting and shown rows had their full number (main 256, each other 128). Only the cases for "how wrong would a guess have to be" had fewer: hidden stars in all pairs 64, each single orbit
   shape 32, and that section reads the first 64 skies of the others. No word rests on them.
2. In the test T1 Newton and the law differ by 0.024 in the skies, not by about 0.01 as the rules guessed. The rule (within 2 errors of the nearer) was kept.
3. The reading program was tried on two made-up skies in place of the real pairs (one Newton, one boosted). They read FAVOURS NEWTON and LEANS TO THE BOOST. Nothing was changed after that.
4. This computer's matrix library raises false alarms ("divide by zero"); they are switched off and every joint result is tested to be finite. The checks were run again afterwards and gave the same file.

**After the word was read**

5. `wbm5_after.py` and `wbm5_colour.py` were written because this reading and WBM3's disagree. They have no vote and change no word. They tried 10 other ways to match and 6 steps in pull; all are in their outputs. `wbm5_after.py` uses the first 96 main skies, `wbm5_colour.py` 128.
6. For the one-partner try, the neighbour search in `wbm5_match.py` now asks for partners 1 to k by list instead of by number. With 3 partners this is the same search.
