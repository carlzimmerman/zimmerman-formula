# LGF1 FROZEN CRITERIA: do galaxies that fall slowly with their halos leave the Local Group as we see it?

2026-12-22. Committed alone, before any script and any number of this lane. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. Cold dark energy, never a particle.

## 1. Question

CLF4 (`../CLF4_moving_galaxy/`): if form B's clock is soft, a galaxy falls together with its halo, its disc stays flat, and it falls more slowly than light says. Companions of lone galaxies strain that; the weakest sample did not confirm it. Here the same slow fall is put to two other measurements: the speed at which the Milky Way and Andromeda approach, and the distance from the Local Group at which galaxies stand still between falling in and flying apart.

## 2. Seen before this file (not blind)

- CFG522, CFG548: the pair needs 4.7e12 Msun (radial orbit) or 5.8e12 (sideways speed 82.4 km/s) in ordinary two-body timing with Lambda. The still distance is 830 +- 219 kpc as frozen there, 960 +- 105 after satellites were taken out (post hoc there); that asks for about 1.7e12. The two disagree in standard cosmology too.
- By hand today: rule 6's halos give the pair about 1.9e12. With a clock that was always soft (mu_K = 0) the pull is at most that of twice the ordinary mass, 3.6e11, whatever the halo. With a clock that went soft at redshift 0.5 the pair loses some tens of km/s.
- Papers read today: Hartl & Strigari (arXiv:2107.11490): true mass over timing mass (Lambda and sideways speed kept) has median 0.79 and 5 to 95 per cent 0.39 to 1.16 in simulations. Salomon+21 (arXiv:2012.09204): 82.4 +- 31.2 km/s sideways. No Gaia DR4 value for Andromeda was found.
- CTS1: the only history of mu_K that the record left open is stiff until redshift 0.5, then 0.912 to 1.00 per Mpc (canonical) or 0.759 to 0.765 (alt). A clock that was always soft already fails structure growth.

## 3. Equations

- **Pair.** Body i has ordinary mass b_i, held charge Q_i, M_i = b_i + Q_i. Light's pull between them is G M_1 M_2/d^2; the outside clock pushes on the charge with G Q_1 Q_2 h/d^2, h = (1 + mu_K d) exp(-mu_K d) (CLF4: momentum law and far tail; the clock's c is 1 to 0.3 per cent out there). So d'' = L^2/d^3 - G (M_1 + M_2)/d^2 [1 - S(t) h Q_1 Q_2/(M_1 M_2)] + Omega_L H0^2 d. S = 0 before the clock goes soft, 1 after.
- **Edge.** A galaxy at R from the pair's centre with held charge m_g times its ordinary mass: g = G M/R^2 [1 - S(t) h(R) (Q/M) m_g/(1 + m_g)], M, Q the pair's sums. Shells start on the Hubble flow; R_0 is where the speed is zero today (CFG548's program).
- Constants: h 0.674, Omega_m 0.3153, age 13.80 Gyr.

## 4. Masses

Ordinary: Milky Way 6.0e10, Andromeda 1.2e11 Msun (main); heavy row 7.3e10 + 3e9 and 1.5e11 + 8e9. Held charge: s times rule 6's halo inside R_3 (the law's mass there less b). **s is free from 1 up to the value where the pair's total is 5.845e12** (CFG522's shared supply); below 1 the law inside the galaxies would be lost. All charge counts as held. m_g: rule 6's value for 1e8 Msun (main); 1 (kind row).

## 5. Measurements and errors

- **Pair:** d 770 +- 40 kpc, radial -109.3 +- 4.4 km/s, sideways 82.4 +- 31.2 km/s. lambda = the factor by which all attraction would have to be multiplied for the pair to be as observed today, first closest approach at time 0. A = 1/lambda. z_pair = (log10 A - log10 0.79)/sigma; sigma = 0.19 dex below and 0.10 above (from the paper's 5 and 95 per cent), with d, both speeds and 0.1 dex of ordinary mass (one third of it above 1e11 being gas and star-mass error) added in quadrature by finite differences.
- **Edge:** R_0 = 960 +- 128 kpc: CFG548's 105 with satellites out, and 8 per cent for a lumpy surrounding (my allowance). z_edge = (R_0 predicted - 960)/128.
- **Joint:** S_J = sqrt(min over s of z_pair^2 + z_edge^2). Lines: RULED OUT 5 or more, STRAINED 3 or more, else ALLOWED.

## 6. Grid, rows, words

mu_K = 0, 0.25, 0.5, 0.76, 0.95, 1.5, 2, 2.5, 3.5, 6.3, 10 per Mpc and no push. Histories: **always soft**; **soft since redshift 0.5 (LATE)**; reported: since 0.25, 1, 2.
Rows (the weakest counts): main; m_g = 1; heavy ordinary masses; sideways speed 17; radial speed -93 (Milky Way's motion toward the LMC taken out); simulated median 0.64 (masses to R_200); clock's effect on the stars delayed by 0.5 Gyr (halo lag, CLF4).
- **No push must be ALLOWED in the main row, else the lane is NOT EVALUABLE.**
- Word for each history: **NO ROOM** (RULED OUT at every mu_K up to 3.5, the ceiling for halos from CLF2); **FLOOR x** (RULED OUT at 0 and up to x, not above); **CANNOT TELL** (not RULED OUT at 0).
- **CTS1's window:** the LATE line at 0.95 (canonical), 0.76 (alt).
- Reported: speed today and R_0 at s = 1 for each case; pair alone and edge alone; whether a slow fall fits better than no push. A better fit would not be evidence for form B: a mass between the two measurements does the same in standard cosmology.

## 7. Checks

(a) No push: CFG548's timing masses 4.731e12 and 5.815e12 and R_0 of 1440 kpc for 5.845e12, within 1 per cent. (b) Lambda and push off: Kepler. (c) Momentum: both bodies integrated singly give the same relative motion, and the total momentum stays. (d) mu_K large = no push. (e) Half the step. (f) MUTATE: push with the opposite sign must change the word at mu_K = 0, always soft; or it is blind. (g) A blind reader gets sections 3 and the numbers of 4, not this lane's results, and returns the speed today and R_0 at set points: agreement asked 2 km/s and 1 per cent. (h) Lean: force law, the bound of twice the ordinary mass, false twin fails.

## 8. Expected, written now

No push ALLOWED 0.9. Always soft: FLOOR 0.6, CANNOT TELL 0.4. LATE: CANNOT TELL 0.75. CTS1's window not RULED OUT 0.8.

**What it cannot show.** One group, spherical shells, masses settled at all times. RULED OUT for "always soft" adds little: structure growth has closed that history. **Nothing here is evidence for form B.**

Termination line: LGF1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
