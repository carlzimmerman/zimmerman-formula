# NLW1 RESULT: the Ricci-tensor nonlocal cell (Deffayet-Woodard, arXiv:2512.10513, JCAP 04 (2026) 081) at stage 1

kappa = 1/2 FITTED (and 5.41). Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6
and P9 stay ADOPTED. Not theory closed. **Adopts nothing.** A word covers only the representative named.

- Criteria: `FROZEN_CRITERIA.md`, committed and pushed alone before any number (local 9b7e40d3ae, origin f35b35842b).
- Departure D1 (method, before any number; local afa26bff16, origin 808c5e4d03): for Zc > 0 every law branch has
  mu_eff = 0 at x* = sqrt(Zc)/2, so x mu_eff is not monotone; a NOT WELL-POSED law branch reads LAW LOST for that epoch.
- Scripts: `nlw1.py` -> `nlw1.out` / `nlw1.json` (18 s); `nlw1.py --mutate` -> `nlw1_MUTATE.*`; post-result information
  `nlw1_k1info.py` -> `nlw1_k1info.*` (moves no word). One thread, nice 15. Lean: `NLW1.lean` exit 0;
  `NLW1_MUTATE.lean` exit 1 (planted "law kept today", 290 <= 100, refused).
- Read: 2512.10513 full text; 1405.0393 sections I, IV, V; 1106.4984 keyword level (PROVISIONAL); Kim et al. 1608.07858,
  Tan-Woodard 1804.01669, Barvinsky 1311.3111 citation level (PROVISIONAL).

## FINAL WORD: FAILS AT (ii) (both footings; (iii) also FAILS)

| gate | canonical | alt | deciding number |
|---|---|---|---|
| (i) static + lensing | **PASSES** | **PASSES** | the law sits inside the class: f_law(Z) = 2 sqrt Z - 4 ln(1 + sqrt Z/2) gives mu_eff = 1 - 2 f'(4x^2) = x/(1+x) exactly (sympy) and the paper's Eq. 29 expansion; Plummer 4.2e-15 / 6.6e-15. Phi = Psi (gamma = 1), MGMI1 eta = 0 row: **HOLDS** |
| (i)(a) the paper's own f | OTHER INTERPOLATION | same | mu_DW = 1 - e^{-2x/3}(1 - x/3); max 0.105 dex off the law (y = 2.19); mu_DW = 1.018 at x = 6 (2 % sub-Newtonian) |
| (ii-a) today | **LAW LOST TODAY** | **LAW LOST TODAY** | Zc(0) = 1.978 / 1.354 > 0, so mu_eff = 0 at x* = 0.70 / 0.58 and x mu_eff folds (D1). Largest root at y = 0.1: +0.290 / +0.219 dex; at y = 0.01: +0.825 / +0.743 dex (3 roots) |
| (ii-b) z = 0.5 | **a0 DRIFTS** | **a0 DRIFTS** | Zc(0.5) = 63.1 / 43.2; y = 0.1: E2 -0.471 dex (canonical, Newtonian-like), +0.948 / -0.453 on the folded roots (alt); z = 1 and 2: -0.51 to -0.57 dex |
| (iii) Cassini (the law's static limit) | **FAILS (CASSINI)** | **FAILS (CASSINI)** | Q2 = 3.114e-26 / 3.480e-26 vs 9.0e-27 (CQ2X1's mu_1, q 0.2642 / 0.2221 reproduced to the digit) |
| (iii) info: the paper's f, Zc = 0 | above the line | above the line | Q2 1.901e-26 / 2.547e-26: the exponential f fails Cassini too |
| (iii) info: any branch at Zc(0) | NOT WELL-POSED | NOT WELL-POSED | solver not run (mu_eff = 0 on a shell) |

## What decides it, plainly

1. **The model is two terms added.** From the paper's Eqs. 9 and 33, (M + f) and 45 rho/rho0 obey the same transport
   equation with the same initial data (f(Z(0)) = 0), so M = 45 rho/rho0 - f(Z) everywhere and
   L_MOND = -rho + (a0^2/16 pi G) f(Z). The "interpolation" is the mimetic dust term plus the DEW-2011 MOND term; the dust
   term never switches off inside bound systems.
2. **The static limit is AQUAL with gamma = 1, and the law is admissible.** The MOND term depends only on the time-time
   potential at this order, so the space part stays Phi = Psi and lensing is boosted like dynamics. One free function
   f; the record's law is f_law. Its Cassini number is CQ2X1's, so it fails there exactly as the unscreened law always
   has. The paper's own f fails Cassini as well (1.9e-26 / 2.5e-26).
3. **The cosmological history sits in the same scalar (the FQ1 trap again).** The retarded box^-1 is linear, and the
   cosmic source -(3/c^2)(H^2 + Hdot) is everywhere, so X = X_c(t) + X_s(x). Inside a galaxy at rest the scalar is
   Z_tot = 4x^2 - Zc(z). The drift cross term is 2e-5 of the static Z at 50 kpc. The retarded kernel weights the past
   light cone by r dr, so local virialisation does not erase X_c. The paper's appendix shows Z_FRW < 0. It then grades
   bound systems on the static Z alone (its regimes: "0 < Z <~ 1"), and never forms Z_tot.
4. **Then the law cannot hold except at one instant.** The law needs f'(0) = 1/2 (deep MOND). For any f smooth at
   -Zc != 0, mu_eff -> 1 - 2 f'(-Zc) + O(x^2) as x -> 0, so mu proportional to x (flat curves, BTFR) is impossible.
   With f'(0) = 1/2, mu_eff also vanishes at x* = sqrt(Zc)/2, and the field equation stops being elliptic.
   - Zc vanishes only at z = 0.0777 (adopted Om_m 0.315) / 0.1031 (the paper's Eq. 50 densities) / 0.0880
     (Om_m = 0.3088, the value that reproduces Kim et al.).
   - The 0.1 dex window at y = 0.1 is z 0.036-0.119 (canonical) / 0.028-0.127 (alt). Today lies outside it on every
     cosmology tried: Zc(0) = 1.98 to 3.38 (canonical) / 1.35 to 2.32 (alt).
   - At z >~ 0.5, galaxies are Newtonian-like with no MOND, which is the paper's own "cosmological regime" reaching
     into every bound system.
5. **Same coincidence, same sign of trouble.** Zc ~ (6 c H0/a0)^2 x (small cosmological integral), and 6 c H0/a0 = 42 / 35.
   As in FQ1, a0 ~ c H0 makes the cosmological piece of the one scalar the same size as the galactic piece.

## (iv) Information (a reading, not a word)

The MOND term is algebraic in the instantaneous Z, because the static part converges within a light-crossing time.
The memory enters only through Zc(z), which is the same for every system at one epoch. So nothing in the MOND term
separates spirals, ellipticals and X-COP clusters, and rule 6 is not derived. The only history-dependent ingredient is
the mimetic dust term. If it clusters, it is a halo-like component that can supply cluster mass, as the paper suggests
for cluster cores. It then also sits in galaxies, on top of the MOND term (double counting). The paper does not
treat this, and no clean number exists at stage 1.

## Also (PROVISIONAL, not graded)

- **GW speed.** The paper's argument is that Z carries two Ricci factors, which vanish for vacuum waves. On FRW, the
  transverse-traceless delta R_00 is zero at linear order. The tensor action picks up only a term
  f'(Z_bg) Xdot_c d_t box^-1 (dh)^2, which I estimate by hand at order H0/omega ~ 1e-19 at LIGO frequencies, below
  7e-16. Not derived.
- **DOF / ghosts.** box^-1 is retarded with null initial data, so it carries no new initial data. The mimetic sector is
  cited as ghost-free (Barvinsky; Tan-Woodard). The field equations come from the retarded-variation prescription, not
  from an ordinary action principle. Not checked here.
- **Maggiore RT** has no acceleration scale, so it cannot carry the law. Not graded.

## Controls and MUTATE

- **K0 PASS.** FRW R_ab u^a u^b and box F(t) match the paper's Eqs. 44-45 (sympy, zero residuals).
- **K2 PASS.** f = 0 gives Newton. f = Z/2 cancels the linear term.
- **K3 PASS.** Zc = 0 returns the law to 2.2e-16.
- **K4 PASS.** Newton gives |q| 1.1e-13, and CQ2X1's mu_1 q is reproduced.
- **K1 FAILED (mis-specified control).**
  - The paper's Eq. 50 densities (0.3, 1e-4, 0.7) put the zero at z = 0.1031, not 0.0880.
  - Om_m = 0.3088 reproduces 0.0880, so Kim et al. used other densities.
  - The prefactor (6 c H0/a0) sqrt(Om_r) = 0.330 matches the paper's 1/3, and Eq. 47 (ODE in a) matches Eq. 51
    (z-integral) to 1e-8.
  - No word depends on the zero's exact place; see item 4 above.
- **MUTATE.**
  - **M1 (Zc = 0) bites:** (ii) flips to PASSES on both footings.
  - **M2 (sign flipped) bites:** (i) flips to FAILS.
  - **M3 (mu_2 for the law in (iii)) misses its frozen line.** Q2 changes by 49.7 % / 41.6 %, against a > 50 % line;
    the word stays FAILS. The MUTATE run therefore exits 0, not 1. M3 tested the solver input, not a word.
- **Solver warning.** The solver prints "divide by zero in matmul" in its boundary matrix for mu_1 as well, the same
  as in CQ2X1. q is reproduced, so the warning is inherited and harmless.

## Hand expectation vs result

| Gate | Expected | Result |
|---|---|---|
| (i) | PASSES, lensing HOLDS, paper's f OTHER INTERPOLATION | as expected |
| (ii) | Zc(0) ~ 2-3, LAW LOST about -0.3 dex | as expected. Zc(0) = 1.98 / 1.35. The sign is + on the root continuous from Newton: the fold had not been foreseen when the criteria were frozen and was found by hand before any number (D1) |
| (iii) | law FAILS | as expected |
| (iii), paper's f | far below the line | **wrong:** it is above the line (1.9e-26 / 2.5e-26) |

## Not covered

- Galaxies whose X does not carry X_c. That would need a different inverse operator (for example box^-1 projected onto
  the local rest frame, or the a0 -> alpha[g] variants of 1405.0393, which those authors themselves expect to vanish
  in bound systems).
- An f that is non-analytic at a moving -Zc(z) (fine-tuned at every epoch).
- The mimetic dust term inside galaxies.
- PPN beyond gamma, strong fields.

**Reading (not a word).** The DEW / Deffayet-Woodard cell, the last open cell of FPP1/FPP2, closes on its current
representative for the same reason f(Q) did. One Lorentz scalar carries both the cosmic expansion and the galactic
gradient, and a0 ~ c H0 makes them the same size today. The record's search for a covariant completion that carries
the law now has two FPP1/FPP2 cells left: O6a (UNDECIDED) and Berwald-Finsler MOND (listed by FPP2 as not covered).
