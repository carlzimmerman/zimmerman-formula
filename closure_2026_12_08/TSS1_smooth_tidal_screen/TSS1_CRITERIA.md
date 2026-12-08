# TSS1 frozen criteria: can a smooth, field-zeroing tidal screen fit DR4's seven bins and keep Cassini, the planets and SPARC?

Written 2026-12-08 at about 04:10 UTC (clock read first: 04:04) and committed alone, before any script or number of this
lane. Opened at the request of the session coordinating TWR1 / TWS1 / TWA1, under Carl's words "keep all lanes
cranking" (2026-12-08) and his decision 2026-12-05 to prioritise the wide-binary question. Decision 12-08b fixes only
the core: the law nu = 1/2 + sqrt(1/4 + 1/y) and a0 = kappa c sqrt(G rho_DE) on two footings (canonical 9.3603e-11,
alt 1.1312e-10 m/s^2, never pooled). kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.**

## 1. Question

TWS1 (origin 1b2e562ce1) found that CQ1's hard tidal step (the law's extra field F zeroed inside each body's r_s) does
not fit DR4's seven separation bins (chi2 21.06 / 23.31): the data show +3 to +8 % at 2-10 kAU where the step is
Newtonian. **Can any smooth, field-zeroing tidal screen of the family below fit the bins while Cassini (G1), the planets'
monopole (G3) and SPARC's floor all stay inside their lines, on each footing?**

## 2. The family (frozen before any number)

At every point the law's extra field F (CW1's PQ solver: F_r, F_theta at each node) is multiplied by

    S(T / T*) = 1 / (1 + (T / T*)^n),

applied per node to the field, not the density (CQ1's construction; S -> step as n -> infinity). T is the Newtonian
tide TWR1 uses: T = 2 G M / r^3 + T_host, T_host = 9.078628914060305e-30 s^-2 (the same for the Sun and the DR4 pairs),
with M the body's (pair's) total mass and r the distance from it. Because S depends on r only, the screened l = 0
coefficient is S(r) times the unscreened one (a local factor), so a pair's boost is

    gamma_S(r_3D) = 1 + S(T(r_3D) / T*) (gamma_PQ,avg(x) - 1),   x = r_3D / r_M = (g_true / a0)^-1/2,

and the Sun's quadrupole is the solver's own C2 with F multiplied by S at every node.

**Grid (graded):** n in {0.5, 1, 1.5, 2, 3, 4, 6}; T* on TWR1's grid 10^(k/8) s^-2, k = -216 ... -184 (1e-27 to 1e-23),
plus, for each n, the two SPARC floors of section 3(d) and TWS1's frozen points (3.6517e-26 canonical, 2.9817e-26
alt). **Extension (information, its own word, not counted in the lane's word):** n in {0.25, 0.35} on the same T*.
**Controls:** n = infinity (the exact step: S = 0 where T > T*, else 1) and n = 64.

## 3. What is graded, per (n, T*) and footing

- **(a) Bins.** chi2 on DR4's seven registered bins with TWS1's exact harness: ARA6's population (1,500,000 drawn, seed
  20261216, orientation seed +22, 716,117 kept), ARA6's `sepbins` (boot 4, seed 5) and ARA6's `chi2` (no offset,
  diagonal), all exec'd from ara6.py's source; gamma_PQ,avg from TWR1's slices (CW1's solver, exec'd). p = chi-square
  survival with 7 degrees of freedom. **Line: p >= 0.05** (chi2 <= 14.067).
- **(b) Cassini.** The Sun in CW1 / CQ1's solver (eta from g_ext 2.32e-10 inverted, CQ1's G1 setting), F multiplied by
  S at every node, Q2 = q x 1.5 a0 / r_M from the solver's own C2. **Line: Hees 9.0e-27 s^-2** (TWR1's frozen line).
  Park's 5.2e-27 is graded beside it (a second word, information).
- **(c) Planets.** Monopole anomaly |gamma_S,avg(x_p) - 1| G M_sun / r_p^2 from the same screened Sun solve, at Earth
  (1.0 AU), Mars (1.524 AU), Saturn (9.58 AU). **Lines: 8.6e-15, 1.40e-15, 6.9e-15 m/s^2** (TWR1's PLAN). All three
  must pass.
- **(d) SPARC.** CQ1's smallest galaxy, UGC 4483 (M_b 4.906e7 Msun; r_M 270.3 / 245.9 pc), point-mass tide; T_line =
  T at 0.1 r_M from cq1.json (2.2443e-26 / 2.9817e-26). The hard screen's line ("r_screen <= 0.1 r_M", "<<" as one
  decade) is read for a smooth screen as: **the boost is kept to at least 90 % at every radius beyond 0.1 r_M, i.e.
  S(T_line / T*) >= 0.9, i.e. T* >= 9^(1/n) T_line (primary).** Beside it (information, its own word): the half-point
  reading, S = 1/2 no further out than 0.1 r_M, i.e. T* >= T_line (n-independent; equals the hard line). Both tend
  to the hard line as n -> infinity. The SPARC grader itself is not re-run (as in TWR1).
- **(e) Pooled gamma.** The mean over CW1's four PQ populations through the registered pipeline, replayed exactly as in
  TWR1 (same populations, same per-population seeds), with gamma_S as the injected boost. Against Arm A's band
  (1.1614-1.1814 canonical, 1.1917-1.2267 alt). Reported, not part of the word. At each footing's best point the 16
  independent populations of TWR1's extended set are read beside it (FRAGILE if they disagree on in band).

## 4. Words per footing

- **A SMOOTH SCREEN FITS:** some graded (n, T*) has bin p >= 0.05 and passes (b) Hees, (c) all three planets and (d)
  primary. The word reports whether the pooled gamma there is in Arm A's band, and the Park and half-point words.
- **NO SMOOTH SCREEN FITS:** no graded (n, T*) does.
- **NOT EVALUABLE:** any control of section 5 fails.

Reported with the word: the best point (the passing point with the least chi2; if none passes, the point with the
least chi2 among those passing (b), (c), (d), and separately the least chi2 overall with what it fails); the full map
(chi2, p, Q2 / Hees, the worst planet ratio, the SPARC primary margin, pooled gamma) for every (n, T*); for each n the
T* range allowed by Cassini (Hees) and by SPARC (primary), and whether that range is empty; chi2 split into the four
inner bins (2-10 kAU) and the three outer bins.

## 5. Controls (any failure: NOT EVALUABLE)

- **K0:** n = infinity reproduces TWS1's step chi2 at its frozen points (21.0627 / 23.3136) to 1e-3, and TWR1's pooled
  gamma there (1.17875 / 1.22625) to 1e-4. The generic S code at n = infinity equals TWR1's `gam_pair` per pair on all
  but at most 1e-6 of the pairs.
- **K1:** S = 1 reproduces the bare law's bins (48.83 / 84.54, to 0.01) and TWR1's bare pooled gamma on the same four
  populations (twr1.json's T* = 0 row, 1.146875 / 1.206875, to 1e-4); the S-patched Sun solver with S = 1 reproduces
  cq1.json's plain Cassini (6.063 / 6.601 x Park, to 1e-9).
- **K2:** S = 0 reproduces Newton on the bins (27.67, to 0.01) and TWR1's all-screened row on the same populations
  (0.9925 / 1.013125, to 1e-4).
- **KL:** the S-patched solver's l = 0 coefficient equals S x the unscreened one at every node (to 1e-12, at three
  (n, T*) points), so the per-pair formula of section 2 is the solver's own; and the q from the S-patched solve equals
  the S-weighted tail integral of the unscreened d_2 (to 1e-9).
- **KH:** at n = infinity, with T_host left out of the Sun's tide as TWR1 did for its Cassini T*, the Sun's q at TWR1's
  Hees end (T* = 5.4507e-25 / alt's) equals twr1.json's direct value (0.968 / 0.969 x Hees) to 1e-6. The graded map
  includes T_host in the Sun's tide (a 0.1 % shift in T*).
- **MUTATE:** S applied to the phantom density instead of the field (the smooth V2: gamma - 1 = integral of S d(gamma_PQ
  - 1) from the centre out, which is TWR1's V2 at n = infinity). It must change the bins: |chi2_MUTATE - chi2| >= 1 at
  some graded point on each footing. Separate outputs.
- **KR:** one thread, niceness 15, each process under 3.5 GB peak, checkpointed and preemptible (SIGTERM writes the
  checkpoint and exits).
- **Lean:** a certificate over the integer-rounded map proves each footing's word; a one-word-flipped mutant must fail
  (exit 1).

## 6. Order

Criteria (this file) alone. Then the script, run once in three processes one after another (bins; Sun; pooled gamma)
and a grader that reads their outputs. Then the Lean certificate and its mutant, RESULT.md, push, and the words to the
coordinating session. Not blind: DR4's bins, TWS1's and TWR1's results and CQ1's Cassini profile were known.

## 7. By-hand expectation (may be wrong)

CQ1's Cassini profile puts most of the Sun's quadrupole between 0.3 and 1 r_M (2,400-8,000 AU); the bins want a boost
at 2-10 kAU. Both live at the same separations around one solar mass, so the screen must suppress the Sun's quadrupole
there by about 3.5x (plain is 3.5 x Hees) while keeping roughly a third of the boost for the pairs. A rough estimate
puts n near 1 and T* near 2-4e-25 close to both lines at once; n <= 0.5 is expected to fail Cassini or SPARC's primary
line, and n >= 4 to fail the bins as the step does. Saturn's suppression is (T*/T)^n with T about 1e-16, so the planets
should not bind for n >= 0.5. My guess: marginal, more likely **NO SMOOTH SCREEN FITS** on alt than on canonical
(alt's bare law overshoots the bins more), with the best point near n = 1.

## 8. Limits stated before the result

- Static weak field only; no action (TWA1's lane). The tide is the point-mass Newtonian tide of the body itself plus
  T_host; a pair's tide is that of its total mass at r_3D, as in TWR1.
- The SPARC primary line is this lane's reading of "<<" for a smooth screen; the half-point reading is printed beside.
  The SPARC rotation curves are not re-fitted.
- The bins' errors are ARA6's (diagonal, no offset); undetected companions are untouched.
- The pooled gamma uses CW1's four populations (realisation spread 0.004-0.03, comparable to the band).
- A fit here is information for TWA1 (which profile the data allow); it changes no gate word.
