# WBM11 departures from the frozen rules, and things done after the readings

1. **A row done wrongly, then right.** "Slower than 1.4 times circular" left out only the real fast pairs, not the made-up ones, which pushes k^2 down (0.83 +- 0.27). With the same limit on both: 1.00 +- 0.35, or 1.50 +- 0.56 with a limit of 1.1 (`wbm11_slow_row.py`). The word of the row stays NOT THE ERRORS at 1.4.
2. **Part C, error of the share.** The rules add half the range of the rows to the error. I applied that to the main row only; each other row is judged with its own error. Without the addition the main row would read LEANS NEWTON (2.1 / 2.6 errors from the law), with it CANNOT TELL (1.8 / 2.4).
3. **Part B is judged with k^2 = 1.17**, as part A did not say ERRORS TOO SMALL.
4. **Two numbers were known before the rules:** the levels of the close pairs and first tries of their prediction (said in the rules).
5. **After the readings, no vote:** `wbm11_who.py` (which pairs carry the rise), `wbm11_floor.py` (a fixed error in the parallaxes), `wbm11_left.py` (does the rise stay in the old pairs), `wbm11_driver.py` (what it follows).
6. **A flaw of the test I saw only afterwards.** Hidden stars with short orbits add scatter to Gaia's single measurements. That scatter goes through the same fit as the noise, so its false motion also lies along the ellipse. My hidden stars push equally in all directions. So a k^2 above 1.17 would not have cleared hidden stars. The words are not touched, as part A says CANNOT TELL.
7. `wbm11_redo.py` is the check that found the fault in WBM10 (corrected there), run before these rules.
8. **`wbm11_bias.py`** (the directions test on made-up pairs with hidden stars) was run after the reading, because the second program asked for it. For it `wbm11_slip.py` now also hands back the direction of each made-up motion; nothing else in it changed.
9. **The second program was not blind in everything:** it knew my guess and the levels from the rules, and wrote its second way after seeing the result of its first.
