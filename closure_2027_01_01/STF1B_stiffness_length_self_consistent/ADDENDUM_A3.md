# STF1B addendum A3: the stiffness length on star-and-gas layouts that keep the rotation speed at the Sun

2027-01-01 (committed 2 January). Committed alone, before its program is written into the lane and before any of its
numbers is computed. **Written after seeing** the whole frozen pass, the whole of A1 on canonical (no count of MPD2 is
inside the circular-speed window, 0 of 25, before or after the stiffness: the counts give v_c(R0) of 139 to 216 km/s
on canonical under the action), and RSV1's RESULT (no published-range layout keeps v_c(R0) and reaches Phi400 under the
action without an addition; at fixed v_c, Phi400 follows the ratio of vertical to radial pull near the plane; the data
want radial pull from a part that is not flattened). The frozen, A1 and A2 words stand; A3 is scored on its own page
and its words carry the tag **A3**. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L*
FITTED; footings never pooled.

## Why

T in the frozen page is met by counts whose stars and gas cannot carry the rotation speed at the Sun (the R_Lian rows give
140 to 175 km/s). A candidate that fixes Phi400 only on such counts has not fixed the near-Sun field. The fair test holds
v_c(R0) and the local surface density inside published windows, as RSV1's addenda did, and asks whether the stiffness then
brings Phi400 and K_z onto the lines.

## What is computed

**Layouts (RSV1's own, read-only from `rsv1_addendum2.py`, `layout(Rd1, Rd2, thick, s, b)`):** the thick layers of RSV1
(B2: thin 0.35, thick 1.08, HI 0.15, H2 0.08 kpc), thick-disc scale length Rd2 = 2.0 kpc, thin-disc scale length
Rd1 = 2.5, 2.15, 2.0 kpc, stellar disc factor s = 0.85, 1.0, 1.15, bulge-and-bar factor b = 1.0, 1.5, 2.0: 27 layouts.

**Candidate M with the frozen number:** l = 1.0 kpc x sqrt(M_b / 6.646e10 Msun), M_b each layout's own stars and gas on the
grid; the frozen self-consistent 2D loop (stf1b.sc_2d), both footings. Printed per layout: Sigma1.1 (RSV1's sigma11),
Phi400, KZ0.35, v_c at R0, 12 and 16 kpc, with and without the stiffness.

**Windows (all RSV1's or this lane's, fixed before):** v_c(R0) 222 to 240 km/s; Sigma1.1 40.3 to 53.9 Msun/pc^2 (McKee et
al. 2015, 2 sigma); P-line 289.8 to 313.8; K-line 38.4 to 48.8. Outer speeds at 12 and 16 kpc not more than 10 km/s below
Eilers' 221 and 212 (RSV1's outer check) are printed, with the tag KEEPS R0 ONLY where they fail.

## Words (A3), per footing

- **A LAYOUT WORKS WITH THE STIFFNESS** if at least one layout is inside all four windows (v_c(R0), Sigma1.1, P-line,
  K-line); the number of such layouts and whether any of them also keeps the outer speeds is printed.
- **NO LAYOUT WORKS WITH THE STIFFNESS** otherwise; the nearest layout is named.
- Then the candidate's word (A3): **WORKS** if a layout works and the frozen SPARC, small-galaxy and satellite (own)
  lines held at l_MW = 1.0 on that footing; **WORKS EXCEPT <parts>** if a layout works and one of them failed; **DOES NOT
  WORK** if no layout works. **NOT EVALUABLE** if the known answer below fails or if K2c of A2 failed on that footing.
- Known answer A3-K1: at l = 0 the program reproduces RSV1 addendum 2's Phi400 and v_c(R0) on its (b 2.0, Rd1 2.15, s 1.0)
  layout (canonical 343.5 / 232.8, alt 359.4 / 238.1) within 0.2 %.
