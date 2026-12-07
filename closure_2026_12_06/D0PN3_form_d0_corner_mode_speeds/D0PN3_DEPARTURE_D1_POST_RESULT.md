# D0PN3 departure D1 (POST RESULT, committed alone before its run)

Seen (bb150aefe2): at P1 / P2 the slow mode has s^2 = 0.4261, close to lam_s / K2. Hypothesis read off the
closed forms after the result: alpha_2's tuning sets K2* ~ lam_s (1 + K_B lam_s / 4) at large lam_s, so the slow
mode has s^2 ~ 1 / (1 + K_B lam_s / 4) < 1 for every K_B > 0; with lam_s >= ~16 / 7e-5 from alpha_1, a
Cherenkov deficit below 1e-15 would need K_B lam_s < ~4e-15, i.e. K_B < ~2e-20.

Check (description, not a new word): for K_B in {1e-6, 1e-8, 1e-10}, lam_s = 1.01 x the alpha_1 minimum,
K2 = K2* exactly (D0PN2's B = 0), c2 = 1: print the slow-mode s^2 from the solver beside 1/(1 + K_B lam_s/4).
If they agree to 1 % at all three, print "SLOW MODE SUBLUMINAL ACROSS THE CORNER: 1 - s^2 ~ K_B lam_s / 4".
Script d0pn3_d1.py.
