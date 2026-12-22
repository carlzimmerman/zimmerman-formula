# GOC1 amendment A1, committed before any cluster is read from the map

Everything here was found on empty sky and mocks (`goc1_checks.out`, `goc1_power.out`). No line of the word rule changes.

1. **Good pixels.** The map's blank areas are not zero: they are smooth at about 1e-8, where real pixels scatter by 5e-6. About 30 % of random places fell in them and, with 1/rms^2 weights, took over the stack; the known-answer test failed because of it. A pixel now counts as good if the scatter in the 9 x 9 pixels around it is above 1.5e-6. At least 90 % good pixels per annulus, as before. The older lanes that used "not zero" (GO1, ESZ1, GH3 to GH5) may hold blank places; not checked here.
2. **Mocks.** Each mock now has its own noise (places shuffled, signs flipped at random) and there are 96 per case instead of 24. The first version shared one noise set, so all mocks shifted together. All four cases now pass KA2 (largest deviation 0.03).
3. **My power estimate was wrong.** The error on s_in is 0.12, not 0.04 (the gas near the centre adds little pressure), on s_out 0.12, on s_out - s_in 0.20.

| truth (inside, outside) | FOUND OUTSIDE | UNDECIDED | MISSING THERE TOO |
|---|---|---|---|
| 0.37, 0.37 (H, never had it) | 0 % | 36 % | 64 % |
| 0.37, 0.92 (A, full share outside) | 48 % | 52 % | 0 % |
| 0.37, 1.2 (A, lost gas piled up) | 90 % | 10 % | 0 % |
| 0.37, 0.3 (B, the law's own pull) | 0 % | 19 % | 81 % |

4. **Printed, not graded:** s_out against the X-ray gas inside R500 of the same clusters, whose error is far smaller. It assumes the X-ray gas is right, so it cannot answer C.
