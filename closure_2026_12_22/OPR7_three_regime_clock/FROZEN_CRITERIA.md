# OPR7 frozen criteria: one written action with three regimes of the clock's stiffness, graded on every limit at the same numbers

2026-12-22. Committed alone, before any scan. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are graded apart, never pooled. Cold dark energy, never a particle. mu in physical units per Mpc. No download.

## 1. Question

Is there one action whose clock is (i) soft where it is held (CLF3's term), (ii) about 4 to 10 per Mpc stiff outside today, (iii) far stiffer early, by a switch in the clock's own time (CTS1), healthy in each regime and through the switch, that passes every limit on record that does not involve motion past other galaxies, at the same numbers? How pairs and companions fall is lane OPR8's and is not computed here.

## 2. The action to be graded (weak field; tau is the clock's own time)

L = -|grad phi|^2/(8 pi G) - rho_b phi + (a0^2/4 pi G) [u^2/2 - J(u) + eta(u, S)],
Xi = phi + chi_t + |grad chi|^2/2, u = |grad Xi|/a0, S = mu(tau) |Xi|/a0, tau = t - chi/c^2,
J' = u^2/(1+u) (form B's law), eta = CLF3's term (`../CLF3_soft_where_held/FROZEN_CRITERIA.md` section 2),
ln mu(tau) = ln mu_L + (1/2) ln(mu_E/mu_L) [1 - tanh((ln a(tau) - ln a_s)/w)].
Numbers chosen by hand, none derived: theta, mu_L, mu_E, the switch's epoch z_s, its width w. Five, on top of what form B has.

## 3. Grid, fixed now

theta 0.5, 0.8, 0.95. mu_L 1, 2, 3, 4, 5, 6.3, 8, 10. z_s 1.0, 1.5, 2.0. w 0.05, 0.1. mu_E 8.9e6 (any larger value reads the same). 144 members per footing. The idea's own range is mu_L 4 to 10; 1 to 3 are there to show where a gate turns.

## 4. Gates

- **G1 health.** (a) 0 < H_uu < 1 and 0 < H_u/u < 1 with H = J - eta, eta_SS >= 0 (so that the inertia (1-A)k^2 + M^2 has no zero), for S from 1e-6 to 1e16, which covers redshift 1e9 to 0, and u from 1e-8 to 1e3. (b) AKD1's inertia A_z = a^3 (F_QQ a^2 + 2 k^2 F_Y N0^2)/(4 N0 adot^2) written for this action and evaluated from redshift 1e9 to 0, through the switch, k from H/c to 1/pc: must be positive everywhere; AKD1's own key goes through the same program and must come out a ghost at redshift 3400. (c) The new terms made by mu'(tau) must stay below 1 per cent of the terms they add to, inside the horizon.
- **G2 early universe.** Stiff energy at most 0.067 of radiation at T = 0.1 MeV: mu at least 8.890e6 / 8.889e6 (KD1 RESULT.md, "The fixed setting"); w(z 3400) <= 0.01: at least 198.25 / 198.24 (MK1 RESULT.md:50). The value of mu(tau) at those epochs counts.
- **G3 growth and CMB lensing.** CTS1's program on the standing kernel, lines from CTS1: dchi2 <= 4, amplitude within 3 sigma, T^2(1 h/Mpc, z 0) >= 0.835. Two arms, both must pass: CTS1's split law, and the law this action really has where the weak branch rules (section 5).
- **G4 forest.** FRS1: a clock with constant comoving k_c = 100 per Mpc is not excluded, 30 is (VERDICT_STAGE2.md:41-42). PASS if a mu(a) >= 200 per Mpc comoving at every redshift from 2.2 up (the factor 2 covers theta); FAIL if a mu(a) <= 30 at redshift 2.2; else NOT EVALUABLE.
- **G5 rotation curves.** CLF3's three counts at 5 per cent, its programs: (a) last point beyond the edge, (b) any point the law cannot hold, (c) pull more than 0.1 dex low at 3 points. All three printed. PASS needs (a) and (c). (b) is CLF3's strictest count and gave its word; a pass here without (b) carries the tag [FAILS THE STRICT COUNT].
- **G6 lensing of lone galaxies.** ONE1's frozen gate as MK1 ran it (MK1 `mk1_kids.py`: differences within 2 sigma for all, late, early; chi2 <= 9.49; early minus late within 2 sigma), with this action's own largest halo for each lens. Own halo on the whole mu_L grid; with the neighbours' halos at theta 0.8, mu_L 2 and 6.3. PASS is the source's line. The largest number of errors is printed, and the region is also given if only 5 errors or more counts as a failure (OPR5's line).
- **G7 groups.** (a) QX5's gate as in MK1 row 4 (bracket of the mean from no stars to stars equal to gas must meet +-0.05), with this term solved at each group's own measured depth. Votes. (b) CLF3's shrinking: the law's radius for 1e9, 1e10 and 1e11 Msun inside a host of depth 3 sigma^2, sigma 148 (Ursa Major, in SPARC) and 300 km/s, and counts (a) and (c) for SPARC's Ursa Major galaxies (distance method 4) with that depth added. Reported, no vote: no source lane has a line, and it holds only if the clock is held at the host's depth.
- **G8 the switch.** (a) Bookkeeping: derive where energy and charge go and check the identity numerically to 1 per cent. (b) A round static halo of charge q (5.41 M_b, and the largest the late clock holds) around 1e10 and 1e11 Msun, followed by the full time-dependent equations through mu(tau). SURVIVES if at 10 Gyr after the start no shells have crossed and the pull is within 0.1 dex of the law's over the inner 80 per cent of its charge, time-averaged over the last Gyr. (c) A cold cloud of the same charge falling in after the switch. PASS if (a) holds and either (b) or (c) gives a halo on the law. FAIL if both are followed to the end and neither does. NOT EVALUABLE if the shells cross first: the equations say nothing beyond a crossing. Whether the needed charge exceeds the cosmic share of 5.41 is printed, with SPARC's count (a) for halos of 5.41 M_b.

## 5. Known before this freeze

- All limits and all numbers of CLF3, CTS1, AKD1, KYN1, KD1, MK1, CLF2, OPR5, FRS1's verdict.
- From paper, before any program: below its second branch the term is eta = S^2/2 - theta (u - ln(1+u)), so S and u decouple there. Hence AKD1's coefficient cannot grow with the background's offset: the inertia is mu^2 + (1 - theta) k^2, positive. I expect G1 to pass and G2 to pass by choice of mu_E.
- The same line changes the growth law: the cold part's pull on itself is (mu^2 - theta k^2)/(mu^2 + (1-theta) k^2), CTS1's mu^2/(mu^2 + k^2) only at theta = 0. It turns repulsive above k = mu/sqrt(theta).
- CLF3's halo has 13 times its baryons' charge at 1e10 Msun and 6.3 per Mpc and nothing beyond 53 kpc, while MK1 needs mu_K below 1.00 / 0.77 for lensing. I expect G6 to be the gate that decides, against the idea.
- 5.41 M_b of charge reaches only about 23 kpc round 1e10 Msun.
- Expected: G1 pass 0.95, G3 and G4 pass 0.9, G5 pass at mu_L 4 to 6.3 0.9, G6 fails for mu_L 4 to 10 0.8, G7a fails 0.5, G8 NOT EVALUABLE 0.5.

## 6. Words, per footing

Region of a gate = members that pass it. **FAILS AT Gn**: Gn is the first gate at which the running intersection G1..Gn is empty; every other gate's own region is printed, and which gates empty the region alone. **NOT EVALUABLE AT Gn**: a region is left by all gates that could be evaluated, and Gn could not. **SURVIVES EVERY GATE TRIED**: a region is left by all eight; it is a candidate, never the theory. The word is also given with (b) of G5 counted, and with G6 at 5 errors.
Quoted, not voted: OPR5's floor from pairs, at least 2.28 / 2.58 (`../OPR5_one_stiffness/ADDENDUM_A1.md`).

## 7. Controls

1. CLF3's edges, counts (a), (b), (c) at theta 0.8, mu 6.3 and 10. 2. CTS1's stored dchi2 and T^2 at E-host 1.00. 3. MK1's KiDS numbers at mu_K 0 and 3, own halo only against its stored own-halo runs. 4. MK1's group bracket at mu 0. 5. Time program: a static halo stays put at constant mu; energy kept to 1 per cent; the frequency of small ripples against sqrt(4 pi G rho theta/(1-theta)). 6. The action's equations by sympy, against differences of the action at random points. 7. Sabotage, separate output `opr7_join_SABOTAGE.out`: the switch removed (mu = mu_L at all times) must change the word's gate; AKD1's key must fail G1.

## 8. Not tried, whatever the outcome

Motion of galaxies in pairs and round hosts (OPR8), clusters (MK1: no value passes with the constant stiffness), the CMB's own spectra, rotation curves at redshift above z_s (the law would be off there), health beyond leading order, crossing shells.

Termination line: OPR7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
