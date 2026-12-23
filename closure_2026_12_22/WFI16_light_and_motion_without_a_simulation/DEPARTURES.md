# WFI16 departures and slips

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED.

**Before the sky was read:** amendments A1 (first program failed known answer (a); mass spread repaired; concentration, weights and the second number's error redefined) and A2 (one more voting row).

**Post hoc, all after S of the sky and of the box were seen, none votes:** `wfi16_after.py` (`ways`: no Jeans equation; `break`: unmeasured neighbours, one or more companions), `wfi16_bridge.py` (RBS1's reading step by step), `wfi16_orphans.py` (`share`, `deep`), `wfi16_factors.py`. The orphan look was taken because the parts of the box asked for in known answer (c) moved S; it was not planned as a correction. It had three choices of profile and two of sharing; all six are printed.

**Slips and repairs**
- **The frozen line for LIGHT SEES LESS could not be reached** with the total errors (`wfi16_read.out`, reach of the lines). Known answer (b) counted its 3 errors on F and with noise and concentration only, so it did not show this. The check was made after the result, and the line is not moved.
- Known answer (c) was run on the box before the fixed class weights were stored, so `wfi16_checks_box.out` prints joined values with own-error weights (0.948). `wfi16_read.py` joins them with the fixed weights (0.94).
- Known answer (c)'s first two parts (true satellites only) crashed: a ring held no chance pairs and its error was zero. A small floor on that error was added in `wfi16_lib.py`. The sky's main row, run again after it, is the same to every printed digit; the other rows were not run again.
- The step of the factor grid was made finer (0.1 to 0.035) before the sky, since it made F jitter by 3 per cent.
- `wfi16_sky.py main` first stopped after printing S (a list divided by a float); the rerun gives the same digits.
- The needs under the law (`wfi16_sky_law`, `wfi16_bridge`) were first read as a mean over a coarse grid; they are now read at the peak. The version in c9ecb87dfa is the older one. Changes are up to 1.0 star masses in the heavy class and up to 0.5 in the other two. The errors printed beside them are the curvature at the peak and are too small: the scatter between like readings is about 20 per cent.
- `wfi16_orphans.py` first printed the measured shares (0.79, 0.80) as typed text. The box's now comes from its setting; the sky's are the far-out shares of `rbc1_fibres.out`. No number changed.
- 18 per cent of the box's lone hosts have no stored light and are left out on both sides.
- `wfi16_after_ways.out` gives numbers of companions without the correction for unmeasured targets (0.92, 0.84, 0.56), `wfi16_factors.out` with it (1.03, 0.93, 0.61). Quote the second.

Termination line: WFI16 departures; information only; adopts nothing; changes no gate word.
