# FMC3 result: form C's law-clock does not keep its phantom charge away from the law. W1 reads NOT BYPASSED: the compensation cuts the law inside 3 Mpc (under D1-D6); frozen word NO VERDICT

**POST HOC, information only.** Form C adopts nothing. This lane changes no gate word of form B.

**Reported first, against the construction:**
- **The pull reverses.** At form C's mu_K = 0.1 per Mpc, an isolated galaxy's pull reverses sign at 0.78-3.73 Mpc
  (M_b 1e8-1e12, both footings).
- **Negative energy density appears.** The K sector has Q < 1 from 0.45-2.16 Mpc; the clock's total charge density
  is negative from 0.61-2.91 Mpc.
- **The law fails inside 1 Mpc** for M_b <= 1e11 Msun: it leaves [0.9, 1.1] at 0.30-0.97 Mpc, and at 1.37-1.42 Mpc for
  1e12.
- This holds on both footings and at every mu_K run, including 0.01 per Mpc.

**Words.**
- **Frozen word: NO VERDICT,** on both footings and at every mu_K. KA2 fails with the frozen far-field measure (D1),
  and KA4's rtol line is not met (D4, D6).
- **Under D1-D6: W1 [canonical, mu_K 0.1]: NOT BYPASSED: THE COMPENSATION CUTS THE LAW INSIDE 3 Mpc.** Alt reads the
  same, and so does every other mu_K on both footings.
- The word is the same at C* and at both ends of every selection band. Every cell is placed, so no OPEN clause
  applies.

**Record.**
- **Criteria:** d89d483b76, committed alone first.
- **Departures:** D1-D6, each committed alone before use.
- **Code:** 900cd0817e and the fix script, committed before their runs.
- **Outputs:** 91da106cfe.
- **Review:** an independent Opus review (D5) found the derivation and solver correct. It found two real bugs, in
  twin T2's units and in KA5's constant; both were re-run under D5.
- **Files:** `fmc3_derive.py` -> `.out`; `fmc3_lib.py`; `fmc3.py` -> `fmc3.out` / `fmc3.json` (log `run_fmc3.txt`);
  `fmc3_fix.py` -> `fmc3_fix.out` / `.json` (log `run_fmc3_fix.txt`).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. The cold field sigma is a field, never
a particle. Adopts nothing.

## 1. The equation's sign and the charge split (`fmc3_derive.out`, sympy, ALL PASS)

**The setup.** The Legendre action of RTS1 section 2, reduced on an isotropic static metric with the clock standing:
- Q = e^{-Phi}, A = grad Phi;
- sqrt(-g) R computed by sympy;
- dust at rest.

**What comes out:**
- Psi = Phi.
- K P = (1 - mu) grad Phi, with mu(x) = x / (1 + x), so the phantom is the law's own.
- The field equation: **div(mu grad Phi) + mu_K^2 Phi = 4 pi G rho_b**, with residual 0. The record's printed sign and
  coefficient are right.

**What the sign means.** The + sign makes the Newtonian operator Helmholtz, (lap + mu_K^2), not Yukawa. The K sector's
charge, rho_K = mu_K^2 (Q - 1) / K = -mu_K^2 Phi / K, gravitates as positive mass where Phi < 0. So it anti-screens,
and the response oscillates (cos(mu_K r) / r) instead of decaying. The K sector is the n = 1 polytrope, p proportional
to rho^2, whose Jeans wavenumber is mu_K.

**The charge split.** rho_Q = rho_P + rho_K:
- the phantom, rho_P = div P / Q;
- the K part, -mu_K^2 Phi / K + O(Phi^2).

**The sign of the energy.** The n n component of T^Q is (mu_K^2 / 2K)(Q^2 - 1). It is negative exactly where Q < 1,
that is, where Phi > 0 relative to the cosmic clock rate.

**Gauss.** The enclosed clock charge is Q_enc = r^2 g_r / G - M_b. So the charge is compensated exactly where the pull
equals the baryons' Newtonian pull.

**Against DOF1 (independent; `closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md:235-241`).**
- **The sign: agreement.** DOF1 also finds + mu_K^2 Phi, Helmholtz, with the response oscillating.
- **The isolated total charge: agreement, with one addition.** DOF1 finds the K term's charge has the regularised value
  -M_b and does not converge absolutely.
  - In the Newtonian limit this lane's exact solution, -G M_b cos(kr) / r, gives r^2 g / G = M_b (cos kr + kr sin kr).
    That oscillates about zero with a growing envelope, so Q_enc oscillates about -M_b. The Abel-regularised total
    charge is -M_b, which is DOF1's number.
  - The addition: in the deep regime the oscillation is carried mostly by the polarization part, not the K part.
    Section 3 shows the phantom term is hundreds to thousands of M_b while the K term is a few M_b. The swing grows
    roughly as r^(6/7), as the hand estimate in the criteria predicted.
  - So "zero total charge" is not well defined for an isolated source. Only a cell (section 4) makes it so.

## 2. Known answers and twins

| check | result |
|---|---|
| KA1, mu_K = 0 | g / g_law = 1 to 2.2e-16. Q_enc(30 Mpc) / Q_enc(3 Mpc) = 10.0. With no compensation at any finite radius, I0 = 0 would put it at infinity. PASS |
| KA2, Newtonian (a0 x 1e-20, D2) | Helmholtz at mu_K 0.1 and 1.0 reproduces -G M_b cos(kr) / r to 6.5e-6, with offset error 1.5e-8 or less. Yukawa reproduces exp(-kr) / r to 3e-11. PASS under D1 / D2. The frozen measure fails (D1) |
| KA3, deep regime at 30 r_M | slope -1.0166, g r / v_L^2 = 1.0168, against a 2e-2 line. PASS |
| KA4, convergence | Window doubled: 1.8e-4 / 3.3e-4, against 1e-3. PASS. The rtol line FAILS: 5.9e-4 canonical / 1.4e-3 alt, against 1e-5 (D4, D6). That is the words' stated precision |
| KA5, RK4 in SI (D5) | errors of 4.9e-5 or less at all six radii in 3 cases. PASS. The main run's KA5 FAILED from a 2.6e-4 mismatch in G Msun (D5) |
| KA-L, projection | point mass 0, SIS 1.4e-10. PASS |
| Scaling (information) | The equation is invariant under (M_b, mu_K, r) -> (lambda^2 M_b, mu_K / lambda, lambda r). Independent selections reproduce it: for example, the row 1e10 at mu_K 0.01 equals the row 1e8 at mu_K 0.1, shifted tenfold in r, to three decimals |
| gamma_L F'(Pi) | 6.9e-9 or less on every isolated grid, against a 1e-6 line. Setting the screen to zero is safe |
| T1, sign flip | Newtonian zeros of g inside 10 / mu_K: Helmholtz 3, Yukawa 0 (D3). At 3 Mpc for 1e10 canonical, g / g_law is -1.488 in the main run and -0.278 in the twin. BITES |
| T2, planted I0 (D5) | The cell mean moves by 16.63 against mu_K^2 q0 c^2 / K = 16.63 Msun / kpc^3. BITES |
| T3, no background subtraction | The mean moves by -M_b / V (-0.188), under a frozen line that was set too coarse (61). DOES NOT BITE AS FROZEN (D6) |
| cell average (A1) | The cell-averaged law-clock charge is 9.5e-7 or less of the mean phantom density inside 100 kpc in all 40 cells, against a 1e-6 line. Q-bar = 1 at I0 = 0 (FMC1 A1) holds |

## 3. g / g_law at 0.1, 0.3, 1, 3, 10, 30 Mpc: isolated solutions at C*

The table also gives the first exit from [0.9, 1.1] and the first zero of g, in kpc. Rows run M_b = 1e8, 1e9, 1e10,
1e11, 1e12. The full table, with Phi > 0 radii, rho_Q < 0 radii, R_comp and the enclosed charges, is in `fmc3.out`.
mu_K 1.00 is TK1's canonical KiDS ceiling and 0.765 the alt one (`closure_2026_11_10/TK1_expansion_keyed_dust/RESULT.md:37`);
both are run on both footings.

| footing, mu_K | M_b | g / g_law at 0.1 / 0.3 / 1 / 3 / 10 / 30 Mpc | exit | g = 0 |
|---|---|---|---|---|
| canonical 0.01 | 1e8 | 1.000 1.003 1.050 1.007 0.596 -2.993 | 1440 | 3737 |
| | 1e9 | 1.000 1.001 1.021 1.149 -1.123 -2.464 | 2114 | 5484 |
| | 1e10 | 1.000 1.000 1.009 1.095 -1.346 2.527 | 3100 | 8050 |
| | 1e11 | 1.000 1.000 1.003 1.045 0.926 1.699 | 4546 | 11813 |
| | 1e12 | 1.000 1.000 1.001 1.019 1.152 -1.487 | 6658 | 17334 |
| **canonical 0.1 (form C)** | 1e8 | 1.009 1.095 **-1.346** 2.527 4.236 -5.827 | **310** | **805** |
| | 1e9 | 1.003 1.045 0.926 1.699 3.561 -4.298 | **455** | 1181 |
| | 1e10 | 1.001 1.019 1.152 **-1.488** -2.687 -4.419 | **666** | 1734 |
| | 1e11 | 1.000 1.008 1.104 **-1.166** 2.118 -2.955 | **973** | 2543 |
| | 1e12 | 1.000 1.003 1.052 1.004 0.528 -2.991 | 1416 | 3727 |
| canonical 0.765 | 1e8-1e12 | e.g. 1e10: 1.035 1.133 2.008 -3.147 -5.459 7.746 | 80-347 | 207-953 |
| canonical 1.00 | 1e8-1e12 | e.g. 1e10: 1.052 1.004 0.528 -2.991 5.218 7.511 | 67-286 | 173-795 |
| alt 0.01 | 1e8 | 1.000 1.003 1.054 0.962 -1.251 2.955 | 1395 | 3621 |
| | 1e9 | 1.000 1.001 1.023 1.151 -0.694 -3.019 | 2048 | 5314 |
| | 1e10 | 1.000 1.000 1.009 1.100 -1.442 2.432 | 3003 | 7800 |
| | 1e11 | 1.000 1.000 1.004 1.048 0.861 1.232 | 4405 | 11448 |
| | 1e12 | 1.000 1.000 1.001 1.021 1.151 -1.300 | 6456 | 16796 |
| **alt 0.1 (form C)** | 1e8 | 1.009 1.100 **-1.442** 2.432 -4.035 -5.473 | **300** | **780** |
| | 1e9 | 1.004 1.048 0.861 1.232 -1.886 -5.258 | **441** | 1145 |
| | 1e10 | 1.001 1.021 1.151 **-1.300** 1.156 4.867 | **646** | 1680 |
| | 1e11 | 1.001 1.008 1.110 **-1.280** 0.862 -1.768 | **944** | 2464 |
| | 1e12 | 1.000 1.003 1.056 0.958 -1.283 2.981 | 1374 | 3612 |
| alt 0.765 | 1e8-1e12 | e.g. 1e10: 1.038 1.121 2.074 -2.806 -5.180 -8.332 | 77-338 | 201-924 |
| alt 1.00 | 1e8-1e12 | e.g. 1e10: 1.056 0.959 -1.282 2.981 1.276 -9.587 | 65-279 | 168-771 |

**Charge at form C's mu_K** (canonical, M_b 1e10; `fmc3.out`). Q_enc / M_b, as total (phantom, K), runs:

| radius | Q_enc / M_b |
|---|---|
| 0.1 Mpc | 25.45 (25.45, 0.00) |
| 0.3 Mpc | 78.74 (78.71, 0.04) |
| 1 Mpc | 298.1 (297.8, 0.33) |
| 3 Mpc | **-1158 (-1155, -3.2)** |
| 10 Mpc | -6965 |
| 30 Mpc | -34360 |

- **The K part.** It is positive near the galaxy (Phi < 0, Q > 1). So it adds to the phantom there, before it turns
  negative.
- **R_comp,** the first radius where the clock's charge returns to zero, equals the first zero of g: 0.78-3.73 Mpc at
  mu_K 0.1.
- **Beyond R_comp** the enclosed charge swings negative, and the total gravitating mass is negative there, so the pull
  is repulsive. It keeps oscillating with a growing envelope. There is no radius beyond which it stays compensated.
- The precision of every ratio is 1.4e-3 or better (D6). No word sits near a line.

## 4. Where the compensation sits

**Isolated: nowhere in particular.** The charge is not compensated at any finite radius. Q_enc first crosses zero at
the first reversal of the pull, roughly at r_K = (v_L^2 / (a0 mu_K^2))^(1/3) times a number of order 1. It then
oscillates about -M_b with a growing envelope. The negative charge sits in shells:
- negative divergence of P, where the polarization turns over, and this carries most of it;
- and Q < 1, where Phi > 0 and the K sector's energy density is negative.

At mu_K 0.1 these shells begin at 0.45-2.2 Mpc.

**In a Wigner-Seitz cell (zero flux, cell neutrality).**
- **Cell sizes.** R_cell = n^(-1/3) / 2, with n = n(M* >= M_b / sqrt(10)) from the record's Driver+2022 GSMF
  (`closure_program_2026_10_27/population/inputs.json`, convention of `compute_population.py:29-37`). That gives 1.16,
  1.68, 2.33, 3.63 and 27.0 Mpc for M_b 1e8-1e12.
- **Every cell is placed.** At mu_K <= 0.1 there is one root, and up to 34 roots at mu_K 1.00. The cell-averaged
  law-clock charge vanishes to 1e-6 (section 2).
- **At mu_K 0.01 and 0.1, M_b <= 1e11: AT THE CELL EDGE** (`fmc3_fix.out`, D6).
  - The clock's charge builds to 171-4949 M_b. At mu_K 0.1, canonical, that is 4217 / 1867 / 741 / 408 M_b for
    1e8-1e11.
  - It peaks at about 0.8 R_cell.
  - 98-100 % of the compensating charge then sits beyond 0.8 R_cell, in the void-side layer, where g -> 0 as
    sqrt(R_cell - r).
  - Q < 1 and negative energy density fill the outer part of every such cell, from about 0.7 R_cell.
  - The law is not cut there. It is enhanced: at mu_K 0.1, g / g_law is 1.40-1.86 at 1 Mpc inside cells of 1e8-1e10.
- **At mu_K 0.765 and 1.00, and for 1e12 at mu_K 0.1: SPREAD.** The charge oscillates across the cell, with 31-56 %
  of the negative charge beyond 0.8 R_cell. The pull reverses at 0.13-2.9 Mpc.
- **So neutrality is enforced by the cell, not by the field.** The isolated equation has no neutral solution. A
  neutral universe puts a large positive phantom around each galaxy and an equal negative layer at the void edge,
  carried by a field whose energy density is negative there.

## 5. H5 / E17, premise by premise

The sources:
- H5: `closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md:34`, "No negative charge", Q >= 1;
- E17 / D2: `closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:89`;
- the numbers: `closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:37-41`.

| E17's premise | in form C (this lane) |
|---|---|
| (a) the law's charge is held inside R_k (the 2nd or 3rd caustic, about 100 kpc) | holds: the law holds to 0.3-1.4 Mpc at mu_K 0.1 |
| (b) the charge inside is bounded by what infall supplies (Q_ta <= 1.727 M_b), so a negative layer of -7.5 to -21.9 M_b must cancel the excess | does not apply. Form C's law-clock charge is not supplied by infall of the cold share. With I0 = 0 the supply is zero, and the field equation itself makes both signs |
| (c) the negative layer sits just outside R_k, so beyond it the field is Newtonian of M_b (1 + 1.727): 5-28 % of the law at 100 kpc | does not apply. The field equation puts the negative charge at r_K, 0.45-3.7 Mpc at mu_K 0.1, not at R_k. At 100 kpc the law holds to 1 % (1.000-1.009) |
| (d) H5 itself: no Q < 1 (no negative K energy) | is violated by construction. Q < 1 appears at 0.45-2.2 Mpc (isolated) and in the outer part of every cell |
| (e) H9: lensing needs the law's level at 100 kpc and beyond | met at 100-300 kpc; broken from 0.3-1.4 Mpc outward (section 6) |

So form C's compensation is not the configuration H5 / E17 tested. It does not cost the law at 100 kpc. It costs the
law at the Mpc scale, through the field's own oscillation and through negative energy density, which is H5's
forbidden ingredient.

## 6. Lensing at 0.5-3 Mpc (information only; not a grade of G11a)

The ESD of form C's law-clock alone, over the law's, is computed at KRR1's bin medians (log M_b 10.111-10.951,
`krr1.out:3`), as a single mass (`fmc3.out`, lensing block).

**Isolated, mu_K 0.1 (canonical / alt):**

| radius | ESD_C / ESD_law |
|---|---|
| 0.5 Mpc | 1.008-1.033 |
| 1 Mpc | 1.11-1.31 |
| 1.5 Mpc | 1.36-2.02 |
| 2 Mpc | the lowest bin turns negative |
| 3 Mpc | negative in all four bins |

**Cells, mu_K 0.1:** 1.06-1.22 at 0.5 Mpc, 1.48-2.46 at 1 Mpc, and 4-10 at 2-3 Mpc.

**Against the record's numbers for the law itself.** The law against B21's raw profile reads:
- 0.5-1 Mpc: data above the law by +0.243 / +0.203 dex, UNCORRECTED (`krr1.out:40`, `:79`);
- 1.3-2.6 Mpc: +0.106 / +0.065;
- with EMR1's masses, +0.15 / +0.11 at 0.5-1 Mpc (`KRR1 RESULT.md:73-77`).

**What form C does to that.**
- Its isolated rise of 0.003-0.12 dex at 0.5-1 Mpc moves the inner group toward the data.
- Its 1.3-2.7 Mpc profile swings through zero to negative, opposite to a data excess.
- The cell version overshoots by 0.4-1 dex at 2-3 Mpc.
- At mu_K 0.765 and 1.00 the ESD changes sign within 0.5-1 Mpc.

**Limits.**
- The cold field may add mass beyond r_step = 100 r_M (0.40-1.15 Mpc for these bins); that is not computed.
- The isolated projection converges to 2.6e-2 or better at mu_K 0.1, up to 3e-1 at mu_K 1.00.
- KSY1 and HFG1 graded form B's harness, not the law, so they are cited for context only.

## 7. The word for W1, and what would have made it read otherwise

**W1 [canonical, mu_K 0.1] (form C): NOT BYPASSED: THE COMPENSATION CUTS THE LAW INSIDE 3 Mpc.**
- The first exits are 310 / 455 / 666 / 973 / 1416 kpc.
- The pull reverses at 805-3727 kpc.
- rho_Q < 0 from 629 kpc.
- The largest |g / g_law - 1| over 0.1-3 Mpc is 3.33.

**W1 [alt, mu_K 0.1]: the same.** The exits are 300-1374 kpc and the reversals 780-3612 kpc.

**At mu_K 0.01, 0.765 and 1.00, on both footings: the same word.**
- At mu_K 0.01 the reversal sits beyond 3 Mpc, but the law leaves [0.9, 1.1] at 1.40-1.44 Mpc for 1e8 and Q < 1 sets
  in by 2.1 Mpc.
- At the TK1 ceilings the law fails at 65-347 kpc.

**What would have read OPEN.** No interior minimum of the far-field measure, a band wide enough to change the word, or
no placed cell. None occurred.

**What would have read BYPASSED.** A mu_K small enough that r_K, which scales as M_b^(1/6) mu_K^(-2/3), lies beyond
3 Mpc for M_b = 1e8. By that scaling (hand estimate, from the 1.44 Mpc exit at mu_K 0.01), that is mu_K of roughly 0.003 per Mpc or less. Even then the compensation
is only pushed outward; it is not removed.

**FMC1's two words.**
- Not "BYPASSED BY CONSTRUCTION": the zero-mean charge is not free. The term that keeps I0 = 0 meaningful, mu_K^2
  (Q - 1)^2, is the term that cuts the law.
- Not "OPEN": the place is computed. In isolation, oscillating shells from r_K outward. In a neutral cell, a layer of
  negative energy density at the void edge.

## 8. Limits

- Static, weak field, spherical, point baryons. The Hubble flow is left out: beyond a galaxy's turnaround (about 1 Mpc
  for the Milky Way) the static solution is a statement about the equation, not the universe.
- The selection of the free constant is a rule (minimum far-field amplitude, the Green's function rule; D1 / D2), not
  a formation history.
- sigma, the barrier, and W-C1 (the law-clock on the web) are not solved.
- The cells use mean-subtracted baryons in a nonlinear equation, so superposition is approximate.
- The Helmholtz sign also means the K sector is Jeans-unstable on scales beyond 1 / mu_K wherever it carries charge.
  The static solutions here are equilibria, and their stability is not computed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
