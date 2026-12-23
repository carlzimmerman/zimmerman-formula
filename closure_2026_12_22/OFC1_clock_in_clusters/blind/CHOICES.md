# Choices of the blind second program, written before any real D or beta was computed

Written from FROZEN_CRITERIA.md alone. Where the page is open, the choice kinder to the clock is preferred.

1. **D over R.** D(R) is evaluated on a fine grid of R; the value that counts is the smallest of max(D, 0). If D changes sign in the range, D counts as 0. The raw range is printed, so that a core that is too light at every R would be seen.
2. **Errors of the measured mass.** The listed errors belong to a smooth fitted curve, so they are neither independent from bin to bin nor one common factor. Draws are Gaussian in ln M with the listed fractional error and a correlation exp(-(d ln r)^2/2). Core and edge are then nearly independent (kind for D), and slopes stay finite. Gas the same way; stars one log-normal factor per cluster, 30 per cent.
3. **A cluster's own error** contains the common 0.2 in quadrature (kind). The count without it is printed too.
4. **Error of the mean D:** the larger of (own errors without the common part)/N and (scatter of the 12)/sqrt(N), with the common 0.2 added in quadrature.
5. **Cold mass that comes out not positive** in a draw is set to 1 per cent of the source mass. The number of such draws is printed.
6. **Gas and stars beyond their last radius** follow their last logarithmic slope. Pull beyond 3 Mpc (row 1.5 R200 only) goes as 1/r.
7. **R500 and R200** from the json, also for the unit of the gas radius.
8. **Core mass 20 per cent lower:** the measured total mass is multiplied by 0.8 inside the core radius, rising to 1 at three times that radius. The ordinary matter is not lowered, so the cold mass falls by more than 20 per cent (kind).
9. **Stars twice as heavy** applies to all 12, also to the five that already carry the largest of the seven.
10. **P2 smoothing.** ln of the source mass, of the gas and of the stars is each fitted with a fourth-order polynomial in ln r from 30 to 1,500 kpc; the cold density is the difference of the three densities. The outermost radius with the wanted density is used. An order-3 and an order-5 fit are extra rows.
11. **P2 cluster mass** is M500 of the json; M200 is an extra row. Beta is an unweighted straight-line fit in logarithms (the kinder one; a weighted fit is an extra row).
12. **P2 null error:** 1,000 samples in which all clusters have the same value and each gets the error of one of its own draws. The error from the real scatter round the line is printed beside it; the word uses the page's error.
13. **CLASH.** The second radius is the largest given, not R. Pull between the points follows straight lines in logarithms; ordinary matter from the listed gbar. The mean is judged with the common 0.2 added as well (kind; lensing has its own common errors), and printed without it. Points have independent errors.
14. **P2 with CLASH** carries no word: the file has no total mass, only a mass inside a fixed radius. The number of clusters that give a slope is counted.
15. **Sabotage** (check d): cold mass replaced by the standing solution with mu 3.2 and the edge at 0.8 R200, separate output, exit 1.
16. **Not done:** how fast the core would grow if the clock fell (reported item without a word).
17. **Extra row, added after the planted checks and before the real run:** the edge R at least R500. In check (b) the kindest R for a planted NFW cluster was 0.3 Mpc, where core and edge are close together and D is small by construction (0.31). The word keeps the page's rule.

Note after the runs: in the sabotage (15) the edge came out at 0.97 Mpc for every cluster, not 0.8 R200, because a standing halo with mu 3.2 cannot reach further than about pi/mu.

Information only; adopts nothing; changes no gate word.

## When this was written

Items 1 to 16 were written in the same step as the first version of the program, before it had been run at all. Before that step the headers, the radii and the first 50 rows of the CLASH table had been looked at (that table prints the measured pulls), but no D and no beta had been computed.

Item 17 was added after the planted checks and in the step that started the real run, before that run began. Its reason is a planted number (0.31), not a real one.

At 18:58, after the real run and the sabotage had been read, two things were added at the end: the note on the edge of 0.97 Mpc in the sabotage, and the line "Information only". Neither is a choice, and neither changed the program or a number. Items 1 to 17 were not altered then. So no choice was first written after a real D or beta had been seen. The file has no saved history, so this rests on the record of the session and not on anything a reader can check in the repository.

This section was added later, on request.
