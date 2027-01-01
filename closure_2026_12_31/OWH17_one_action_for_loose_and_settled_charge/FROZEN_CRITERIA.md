# OWH17 frozen criteria: one action for loose and settled calm charge, with the even clock. Does it exist, and is it healthy?

1 January 2027, on Carl's go-ahead. Written before any program of this lane. **Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.** D0, eps, b and the shape of its step are set by hand. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10). Cold dark energy, never a particle. No data are read.

## 1. Why

The rules that work in motion ([LTF1](../../closure_2026_12_29/LTF1_the_final_check/RULES.md) section 2) use this energy of the push, from [GRH2](../../closure_2026_12_26/GRH2_loose_charge_feels_every_push/FROZEN_CRITERIA.md):

    F = (a0^2/4 pi G) Int { U(|D_0|) + Sum_k [ U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|) ] },   D_i = grad(phi_i)/a0, Laplace phi_i = 4 pi G rho_i

rho_0 is loose calm charge, rho_k calm charge settled in halo k. No action has it. [OWH12](../../closure_2026_12_25/OWH12_one_action_for_many_halos/FROZEN_CRITERIA.md) has settled charge only, with an older clock; [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md) gave its clock.

## 2. The action

c = 1. n_m is the clock's direction, N its rate, a_m = D_m ln N, D along a slice, h its metric, K_ij its bending.

    S = Int sqrt(-g) [ (R3 + k_ij k^ij - k^2 - 2 Lambda)/(16 pi G),   k_ij = K_ij - h_ij D_m Lam^m / N
          + Sum_(i = 0..n) [ D^m chi_i (D_m y_i + y_i a_m) + nu_i y_i + zeta_i^m D_m nu_i ]  -  W(D chi_0, ..., D chi_n; mu)
          + kap mu + Q^m (D_m kap + kap a_m) + xi^m D_m mu + om Q^m n_m ]
      + bits Int [ (p_m + m (f y_i + kap) n_m) dx^m - m j f dphi - (e/2)(g^mn p_m p_n + m^2 (1+u)^2) ds ]  +  S_matter[g]

    W = (a0^2/4 pi G) { U(|D_0|) + Sum_k [ U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|) ] },   D_i = 4 pi G D chi_i / a0

- i is the kind of the bit: 0 loose, k = 1..n settled in halo k. A bit feels y_i of its own kind. f = 1 calm, 0 broken. U' = E(D), S, b = 0.0752, eps = 0.003 as in LTF1.
- This is the record's action with the push's part changed. New against OWH12: the kind 0, and **one** W for all kinds in the place of a sum of separate ones. New against the record: P_i = D chi_i, kinds, b.
- **mu and the threshold:** mu is the mean of all cold charge, loose, settled and broken together. There is one threshold, D0 = 0.0741 E_H(mu), for every U and every S. b does not change. kap is one, for every cold bit. nu_i is the mean of calm charge of kind i alone.
- lam is absent. Lam^m has no even part. Nothing new is set by hand.

## 3. Found by hand before this page. Not blind

With Y_i = N y_i:

1. The Y_i stand linearly and say D^2 chi_i = -(rho_i - nu_i), without N. Put back, every Y_i drops out. What is left is linear in N **for any W, local or not, convex or not**. So N stays a multiplier and the push has no motion of its own. The pair (chi_i, Y_i) can be solved because the Y-Y part is nil and the chi-Y part is the Laplacian; W's second slopes do not enter.
2. D^2 Y_i = div(N dW/dD chi_i). For i = 0 that holds every halo's push. So loose bits feel them all.
3. A kind without charge has D_k = 0 and its bracket is nil: exactly invisible. n is no number of the theory.
4. OWH15's V6 (one answer) asks nothing of the second slopes' directions or of how W is made: its A_i, B_i and q are free. It covers this W as it stands.
5. **A fault, seen by hand:** W = Sum_k U(|D_0 + D_k|) - (n-1) U(|D_0|) is not convex where n >= 2 halos have charge at one place and D_0 is above the threshold. Then a ripple with q_k = -q_0 in every halo lowers W by (n-1)/2 times U's second slope times q_0^2. Loose charge and the halos' charge then draw apart, at every length alike. With one halo at a place, or D_0 below the threshold, W has no such direction outside the walls.
6. **A floor** for given amounts of charge: U(|D_0 + D_k|) - U(|D_0|) >= E(D_0) n_0.D_k (n_0 the direction of D_0), and E = D/eps - T with 0 <= T <= min(D,1)/eps. Densities are not negative, so Int D_0.D_s >= 0, and F >= -(C/eps) M_s (G M_0 a0)^(1/2) - (wall, never more than 4 round volumes a halo), M_0 and M_s all loose and all settled charge. The number of kinds is not in it.
7. In the wall (D_k between D0/2 and D0) a settled bit is drawn in although D_0 + D_k is on the law; a loose bit there is not. So where loose charge takes part of the law's amount, the settled part ends where D_k = D0.

So the best word below can only come out if point 5 is wrong.

## 4. Claims and lines

- **A1, the law of forces, by algebra.** Slow limit: energy F; a bit of kind i feels the slope of y_i, a broken bit none; round: g_N = g^2/(a0 + g) - eps g with D_0 + D_k in the calm pull's place, for loose bits everywhere and settled bits outside their wall; a kind without charge changes no equation.
- **A2, on a grid of its own, three dimensions.** Push from the potentials against the slope of the whole F for 12 bits: loose ones with D_0 above and below the threshold, bits of two halos, some in a wall: 2 per cent (OWH12's A5), on the finest grid that runs.
- **A3, changing kind is local.** m (y_j - y_i) against the change of the whole F for loose to settled, k to j, settled to broken, loose to broken: 5 per cent (OWH12's A6).
- **B, the general count, by hand,** on a page of its own, each step to be checked by a reader; and in exact fractions, for a **random** W with no meaning at all: after the potentials are put in, the clock's rate stands linearly.
- **C1, patches at rest.** 48 a footing: loose + one halo + ordinary matter, and loose + two halos + ordinary matter; loose above and below the threshold, a halo in its wall and out of it, all directions: two gravity waves, no extra motion, matter as in the slow limit to 1e-3.
- **C2, exact counts,** random W of three pulls, at rest and streaming (one kind, all kinds; momentum balanced and not): none beyond two gravity waves and three per dust. OWH12's clock must show half a motion on the unbalanced stream.
- **C3, lumps that move.** Flat boxes, momentum condition met, loose charge and two halos together, loose charge above and below the threshold, walls: the bracket of the energy condition with itself is there; all conditions together have exactly one zero, the clock's pace; the next singular value is at least a thousandth of its size without push; the rate N is positive.
- **D, waves and the early universe.** Gravity waves at light's speed: off by no more than ordinary gravity's own patch error, which goes to zero with the density. While all calm charge is loose and even: counts and frequencies those of the push switched off, to 1e-12; H^2 without a factor.
- **E, one answer.** V6's conditions worked out for this W: in a box of 100 Mpc they hold with loose charge and ten halos at one place for pushes up to 1,500 a0. Printed for a box as large as the horizon. On C3's boxes: strengths from 1e-6 to 1 of gravity's own; where it ends, beside OWH12's W.
- **F1, the floor** of point 6: the inequalities on a million random sets of up to 50 kinds; the constant; F of lumpy states on A2's grid above the floor.
- **F2, no falling direction** of W itself outside the walls with at most one halo at a place, or with D_0 below the threshold: a million random states.
- **F3, strict: no falling direction anywhere outside the walls.** By point 5 I expect this to fail. If so its size, its condition and where the theory's own states lie are told.
- **F4, no vote:** whether a halo lowers F by splitting into several kinds.
- **G, the books.** A change of kind or state keeps energy and momentum if the sum of pi_m = p_m + m (f y_i + kap) n_m is kept: by hand; on C3's boxes the helper then has an answer, and none if the energy is not kept; its size below 1e-4 of the pull's depth for 1 per cent of a halo of 1e10 to 3e11 Msun.
- **H, sizes.** Weight of W against the charge's own below 1e-4, 1e10 Msun to a cluster of 5e14 Msun, loose share 0 to 1 (OWH12's A7).

**Known answers, else no word:** OWH12's first patch (matter at -0.4733459 and +0.5895051) and the second way's patch with two kinds (-2.5022428, -0.4014931, +0.7682649), both with no loose charge; STA1's extra motion, 6.311e12 k^2, with a free flux and the old clock.

**Sabotages, each must be seen:** (i) the loose charge's potential without the clock's rate: an extra motion in C2; (ii) free flux with the old clock: an extra motion; (iii) loose bits pushed by one halo only: A2 missed.

## 5. Words

- **ONE ACTION CARRIES LOOSE AND SETTLED CHARGE, FOR WHAT IS TESTED:** every claim with a vote passes, F3 too.
- **IT DOES, AT A COST:** A to D pass, one of E to H fails; named, with its condition.
- **IT DOES NOT:** A, B, C or D fails.
- **CANNOT TELL:** a known answer is missed or a sabotage is not seen.

**What a good word does not mean.** It adopts nothing and mends none of the open tests. It does not say who belongs to which halo, how much charge there is, or what a touch does: these stay by hand. Whether kinds agree with gate G7 is Carl's ruling and not assumed. No win over ordinary halos. Not covered: black holes, proof that the full equations always have an answer, quantum corrections. One program, no blind second way.

## 6. Expected, written now

A1 0.97, A2 0.85, A3 0.9, B 0.95, C1 0.93, C2 0.93, C3 0.88, D 0.95, E 0.85, F1 0.9, F2 0.92, F3 0.03, G 0.9, H 0.85. ONE ACTION CARRIES 0.02, AT A COST 0.83, DOES NOT 0.07, CANNOT TELL 0.08.

Seen before: the pages named above, OWH12's, OWH13's, OWH14's and OWH15's programs and outputs, the second way's three reports, CAN1's page. No program of this lane was run.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
