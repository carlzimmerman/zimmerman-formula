# BMX1 departure D1 (POST RESULT, committed alone before its script runs)

Seen before writing this: H1 (TT GHOST at every point for (alpha, beta) = (-1, 1), det = -1 exactly; TT HEALTHY
for (1, 1), (2, 1), (1, 2) with the smallest TT kinetic eigenvalue ~ x^0.5) and H2 (every point and direction:
NO EXTRA POLE (EXTRA MODE DOES NOT COUPLE TO A CONSERVED SOURCE)). A probe (not committed) found J.A exactly
independent of c1 and the 20 x 20 Hessian rank 13 with c1 != 0 against 12 with c1 = 0 (oblique k, w = 1/3, 7/2).
So the mutation (c1 = 0) cannot change H2, and by the frozen rule the H2 words are NOT USED for the mode.

D1 (information, graded words below, fixed now):
(a) Rank of the 20 x 20 Hessian with c1 and with c1 = 0, at every point and direction, w = 1/3 and 7/2.
(b) The lifted direction: v = the twin-fixed shift h_mn -> h_mn + k_m xi_n + k_n xi_m with xi = (0, 0, 0, 1)
    (along g*). Check H(c1 = 0) v = 0, H(c1) v != 0, and print v.H.v.
(c) Reduced determinant: H restricted to 13 coordinates complementary to the 7 exact null vectors (4 common
    diffeomorphisms, 3 twin-fixed shifts xi_0, xi_1, xi_2); factor in w; read the c1-dependent factor.
Words: WOKEN MODE IS THE BROKEN SHIFT ALONG g* if (a) is 13 vs 12 everywhere and (b) holds;
WOKEN MODE HAS NO PROPAGATING FREQUENCY, ONLY w^n = 0 if the c1-dependent factor is c1 times a power w^n;
HIGHER-DERIVATIVE (OSTROGRADSKY) if n = 4 (its own action ~ w^4, i.e. (d^2 xi / dt^2)^2).
Not decided here: whether the mode's energy is bounded at higher order. Matter cannot excite it at linear order
(H2), so a quadratic-order ghost reading of the paste kind is not available from a conserved source.
