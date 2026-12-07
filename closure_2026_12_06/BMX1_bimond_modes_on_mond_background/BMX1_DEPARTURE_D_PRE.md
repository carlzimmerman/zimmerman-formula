# BMX1 departure D-pre (before any H1 or H2 number exists)

The first run stopped at control C4 ("GRADER FAILED at C4"); C1, C2, C3 passed (s1 = 1; G_N/G = 1, gamma = 1,
alpha1 = alpha2 = 0; Milgrom Eq. 46 exact; c0 = -0.49975 at x = 1e-6 vs -1/2). No H1 or H2 line was computed.

Cause: the frozen source rule (J00, J01, J02, J11, J12, J22 random constants, the rest from conservation) makes
J itself depend on w with mixed parity, so X(w) = J.A is not a function of W = w^2 alone. On the oblique
direction X carried sqrt(W) terms, the "remainder is a polynomial in W" test failed, and a W-pole reading is not
defined. The residues at w = +k were all of one sign (-), so the healthy sign is not in question.

Change (the only one): J^{0i} = w b_i with b_i the same random constants that were J0i; J00, J11, J12, J22
unchanged; J03, J13, J23, J33 still from k_m J^{mn} = 0. Then J^{0i} and J^{i0} are odd in w and every other
component even, so X is even in w (time reversal) and the W-pole reading of the criteria applies unchanged.
Physical reading: a source whose momentum density vanishes at zero frequency (rho v with v ~ w/k).
Every word, point, direction, seed and the mutation are unchanged.
