# CPF1 RESULT: a completion of the clock past the fold (2026-11-21)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Criteria `FROZEN_CRITERIA.md`,
sha256 da7636587990bef2bef46cdb5492fa10616ed8c0064c29a285d1e1516e7899fb, frozen 2026-11-21T20:18:34Z before any candidate
or script (`FROZEN_SHA256.txt`; the criteria disclose the hand estimate made before freezing). Three post hoc amendments
(`AMENDMENTS.md`: A1 KA5 / M2 wording, A2 the bound's sign assumption, A3 word precedence). Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled;
every word below is the same on both footings.

## 1. Words

| | canonical | alt |
|---|---|---|
| **Lane (as frozen)** | **NOT CONSTRUCTIBLE (charge)** | **NOT CONSTRUCTIBLE (charge)** |
| Lane (under A2, post hoc) | NOT CONSTRUCTIBLE: the law's layout inside R_k and the law's lensing level outside it cannot both hold | same |
| (a+) envelope clock, max-tau sheet | **SAME AS X14 C9 (adhesion)** | same |
| (a-) envelope clock, min-tau sheet | **FAILS AT H12** (the clock jumps at the caustics) | same |
| (b1) coarse-grained mean-frame clock, law gated by the count n >= k | **SAME AS SMF1 (S0b, Gauss)** | same |
| (b2) count-switched stiffness, mu_K(n) | **FAILS AT T*** (PARTIAL (R0, W1, H12) under the opposite precedence, A3) | same |
| (c) stop at the k-th apocentre ("refold" to the standing state) | **SAME AS SWT1's switched law (T1)**; reaches T* inside R_k, then FAILS AT H9 | same |
| H12 screenable for CSK1's crossing rule? | **YES, under (b2)**: met for mu_in > 0 (degenerate as mu_in -> 0) | same |

Said plainly: no completion of the clock past the fold can put the cold dark energy in the law's layout inside the 2nd or
3rd caustic and keep the law's level outside, if it keeps the clock's charge conserved and leaves the clock unchanged
before the fold. The obstruction is not the missing fold equation; it is the charge that reaches the fold.

## 2. The obstruction (completion-independent; `cpf1_screen.out`, section 3 and A2)

- **Statement.** Take any completion that keeps the clock's shift symmetry (so N is conserved) and is the existing clock
  wherever no element has crossed (R0). Outside R_fold every shell is uncrossed, so its motion and the charge it encloses are
  the existing clock's. The charge inside R_fold is the Lagrangian charge of the fold shell, which has turned around:
  N(< R_fold) <= Q_ta. Whatever the completion does inside, this holds.
- **Numbers.** Q_ta / M_b = 1.1208 (1 Gyr ramp) / 1.5835 (switched on at once), alt 1.1209 / 1.5836; 1.727 with the clock's
  self-gravity (SLR2a A1). The law needs C_law(R_k) = 7.4-21.4 M_b (canonical) / 8.2-23.6 (alt) inside R_2 or R_3 at the
  KiDS masses, z 0 and 0.3. So D = N / C_law <= 0.081-0.234 / 0.073-0.212 (self-gravity bracket), against the line 0.794.
  **BLOCKED in all 16 KiDS cells per footing** (and in every cell, log M_b 6.5-12: largest D 0.367 / 0.332).
- **What A2 changes.** The charge is sign-indefinite (div P). A layout can still hold the law's charge inside R_k if a
  negative layer outside it cancels the excess. Its size: -7.5 to -19.7 M_b (canonical), -8.4 to -21.9 M_b (alt). From
  outside, the region then shows at most M_b (1 + 1.727). That is 0.052 / 0.171 / 0.226 / 0.281 of the law's total mass at
  100 kpc (log M_b 9.4 / 10.45 / 10.7 / 10.9, canonical; alt 0.048-0.257), 0.018-0.097 at 300 kpc, and 0.084-0.147 at
  R_fold. H9 needs the law's level there. This is the record's SWT1 T1 / LFS1 / SMF1 S0b structure, here with numbers at R_k.
- **Exits it leaves** (each already closed or open elsewhere on the record):
  1. Create charge past the fold, i.e. break the shift symmetry. That is late conversion (SLR1 section 4, closed; PAY1).
  2. The CMB-cold, self-gravitating regime (mu_K >= 198 per Mpc), where the cosmic share can arrive. It needs a retained
     baryon fraction F_b <= 0.253-0.733 (canonical) / 0.229-0.663 (alt) at the KiDS cells (reported, not graded). Then
     the charge must still be stopped in the law's layout, which takes an energy sink (AKS1, VSH1, K1(c): closed or short).
     Candidate (b2) shows the stop cannot come from a stiffness switch.
  3. Non-spherical accretion and mergers. Not computed. They are still bounded by the fair share.

## 3. Candidates (equations in the section 1 notation of the criteria; streams i, each with phi_i, N_i, J_i, count n_i)

### (a) Envelope clock: one time slicing across the streams

- **Equation.** tau_env(x, t) = max_i tau_i (a+) or min_i tau_i (a-). To first order, d tau / dt = 1 - (v^2/2 - Phi)/c^2
  (sympy residual 0), so tau_i = t - phi_i / c^2. Max-tau is then min-phi, the Lax-Oleinik formula
  phi(x, t) = inf over paths of [phi_0(y) + Int (|xdot|^2/2 - Phi) ds]. That is the viscosity solution of
  phi_t + |grad phi|^2/2 + Phi = 0, the vanishing-viscosity limit of the stream's Burgers equation: adhesion.
- **Reduction.** One stream before the fold, so R0 holds.
- **Count k.** The max-tau sheet is always the uncrossed one (KA5: J = +1.64 > 0 at x = 0.3, t = 2), so n = 0
  everywhere. The envelope erases the caustic count; k is not defined on it.
- **Layout.** Off the kink set the envelope falls freely: A = 0, so P = 0 and there is no law. The charge collects on the
  kinks (converging jump u = +0.948 -> -0.948 at x = 0 in KA5). T*(i) fails on every open set.
- **Health.**
  - (a+): the identity puts it in X14 C9. Merging sign-indefinite charge creates energy,
    dE = -m1 m2 (v1 - v2)^2 / (2 (m1 + m2)); dE = +1 at m1 = 2, m2 = -1, v1 - v2 = 1. That verdict carries.
  - (a-): the min-tau sheet is the inverted sheet (J < 0). phi itself jumps by 1.2657 at the caustics x = +-0.685
    (A1; the max-tau phi changes by 0.0016 over the same 2e-3 step). So the clock is not a continuous time function,
    and the slicing is not defined. **FAILS AT H12.**

### (b) Coarse-grained multi-stream clock with a count switch

- **Count equation (gives CSK1's rule a field equation).** D_t n_i = sum over the zeros of J_i along the element's world
  line. That is the Morse index of the element's geodesic; n_i = 0 before the first crossing.
- **(b1) Law on the density-weighted mean frame, gated by S = Theta(n - k).**
  - Frame: u = sum N_i v_i / sum N_i, stress N sigma^2 = sum N_i (v_i - u)(v_i - u).
  - The frame's acceleration relative to free fall is A_u = D_t u + grad Phi = -div(N sigma^2) / N.
  - In Jeans equilibrium (u = 0) this is A_u = grad Phi. The phase-mixed frame stands, so T*(i) is reached without a new
    constant.
  - The frame is free-falling single stream outside R_fold, so P = 0 there, and Gauss leaves zero net polarization
    charge inside R_fold. This is SMF1's S0b (SMF1 A1: it holds for any carrier). Without an exchange term it is PAR1's
    C1 freeze. Section 2's negative layer and H9 numbers apply. **SAME AS SMF1.**
  - The stress hierarchy does not close at the density (MC27). The kinetic sector is X14 C8 (not graded again here).
- **(b2) Stiffness switched by the count:** mu_K -> mu_K(n), with mu_out (n < k) at the record's CMB / BBN values
  (198.25 / 8.89e6 per Mpc) and mu_in (n >= k) at or below the galaxy ceilings. Each stream keeps its K(Q) offset h_i,
  and one law sector acts on the summed charge (K1(a1) structure).

  | row | result | number |
  |---|---|---|
  | R0 | met | n = 0 before the first crossing, so the equations are unchanged |
  | W1 early (H1-H3, H13) | met | no fold on FRW, at BBN, at the CMB or in the dark ages, so mu = mu_out there |
  | W1 galaxy | met by choice | mu_in <= 1.00 / 0.765 (KiDS). SPARC radii lie inside R_2 and R_3 (XJ1: 0 of 175 beyond) |
  | H12 | met for mu_in > 0 | quadratic action of a K(Q) stream: kinetic mu^2/(2K) > 0, gradient h0 mu^2/(2K), c_s^2 = h0 >= 0. The switch is a mass-term step, below the principal symbol. At fixed charge c_s^2 = K N / mu^2: degenerate (strongly coupled) as mu_in -> 0 |
  | T* | **FAILS** | Law-dominated regime: N(< R_fold) <= 1.727 M_b against 7.4-23.6 (section 2). The K(Q) dust held at mu_in on the KiDS ceiling is 0.0014-0.015 (canonical) / 0.0008-0.0087 (alt) of C_law(R_k). Holding C_law needs mu* = 8.2-26.5 per Mpc. CMB-cold regime: at fixed charge the switch multiplies the pressure by (mu_out/mu_in)^2 = 3.93e4 (198 -> 1) to 7.90e13 (BBN -> 1). The Jeans length 2 pi/mu_in is >= 887 / 1118 kpc even at the SPARC ceiling, far beyond R_k. With the law on, the clock no longer binds itself (CSD1: 2.0 against 59.3 M_b turned around), so the charge disperses rather than stands |
  | H9, H5-H7 | as CSK1 | the placement is CSK1's KC(k): FAILS AT H9 on the sheet's edges |
  | W2 / W3 | not answered / untouched | as SLR2a K1(a1) |

### (c) Stop at the k-th apocentre ("refold" into the standing state)

- **Equation.** When an element's count reaches k it is at an apocentre, since the caustic is where crossed shells
  turn. Set v = 0 there and h = -Phi + const, so A = grad Phi. Between stops the elements follow the existing clock.
- **Reduction.** R0 holds (no stop before n = k). W1 holds.
- **Health.**
  - Non-variational. The radial kinetic energy removed at an apocentre is exactly 0 in radial symmetry; the non-radial
    part is not computed.
  - The standing region is bounded by free-falling clock at R_k. It is a switch on the law, S = Theta(n - k). SWT1's T1
    (Lean) puts a layer -M_b (nu - 1) on the switch surface, so from outside only the baryons plus the delivered charge
    show. **SAME AS SWT1's switched law.** That class is a closed key (SLR1 section 4).
- **Count k.** Exactly CSK1's R_k: R_2 / R_fold = 0.6814-0.6831 and R_3 / R_fold = 0.5344-0.5365 at z 0 (KA3).
- **Layout.** The law's layout holds strictly inside R_k. The negative sheet at R_k carries -7.5 to -21.9 M_b, and outside
  it the field is Newton for <= 2.73 M_b. That is 5-28 % of the law's total at 100 kpc. **H9 fails.** T*(ii) is met only
  in this Gauss-neutral sense. The record's exact-junction grades for CSK1 (its "second reading") put the reference
  layout's cold mass outside R_k. In the law-dominated regime where the R_k were computed, no charge-conserving
  completion obeying R0 can supply that mass.
- **H11.** Not computed.

## 4. H12 for CSK1's crossing rule

**Screenable: YES, under (b2).**
- The count gets a field equation: the per-element Morse index.
- The switch it drives is a lower-order mass term. The principal symbol is that of the existing clock.
- The rule passes H12 for any mu_in > 0: no ghost and no gradient instability are added. It turns degenerate as
  mu_in -> 0 at fixed charge.
- Under (c) the rule is non-variational, and its grade is SWT1's.

So H12 is no longer the crossing rule's bottleneck. Section 2 is: the rule's layout needs charge that no completion of the
fold supplies in the law-dominated regime, and the Gauss-neutral version fails H9.

## 5. Known answers and twin (`cpf1_screen.out`, `cpf1_screen_MUTATE.out`; all pass, all bite)

| check | result | line |
|---|---|---|
| KA1 row 9.3 | ODE residual 0, J(0) = 1. min J = 1 - A, so it folds iff A >= 1, i.e. iff Omega tau_f <= 1. The scan folds for A = 1.0 and 1.5 only | PASS |
| KA2 SLR2a K1-W2 (own integrator) | 1.1208 / 1.5835 (alt 1.1209 / 1.5836) against 1.1208 / 1.5835 | PASS |
| KA3 XJ1 / CSK1 caustic ratios | R_2/R_fold 0.6814-0.6831, R_3/R_fold 0.5344-0.5365 | PASS |
| KA4 COL1 Part 0 law halo | 1.12 / 4.16 / 14.9 / 45.8 M_b at 10 / 30 / 100 / 300 kpc (both a0 values) | PASS |
| KA5 Lax-Oleinik | min-phi picks the uncrossed sheet; converging jump at 0 | PASS |
| check (reported) COL1 Part 0 static dust, mu 3.71 | 0.00346 / 0.0184 / 0.127 / 0.647 against 3.5e-3 / 0.018 / 0.13 / 0.65 | agrees |
| M1 law off in C_law | the bound blocks no cell (was: blocks all) | bites |
| M2 max-phi | picks the inverted sheet; no converging jump at 0 (A1: its jump is in phi, at the caustics) | bites |
| M3 M_b = 0 | Q_ta = 0 | bites |

## 6. Limits

- Spherical. Point-mass baryons. R_k are XJ1's shell radii in the law-dominated limit (FLD1 device, reflecting centre).
- The bound uses Q_ta with the law's self-force left out. Including it can only lower Q_ta (SLR2a).
- Inside R_fold nothing is solved. The bound needs none of it.
- C_law uses a constant a0 at z 0.3.
- (b1)'s stand needs phase mixing to Jeans equilibrium. That is assumed, not shown.
- (c)'s energy is computed only for radial orbits. No candidate is run dynamically.
- H11 is not computed for (b) or (c).
- The CMB-cold exit (F_b <= 0.23-0.73 plus an energy sink) is reported, not graded.
- Three post hoc amendments. A2 changes the lane's obstruction from "blocked" to "blocked, or Gauss-neutral and failing H9".
- Compute: 0.3-10 s per run, four runs (first, main, two MUTATE), nice 19, one thread. Nothing downloaded. No existing file
  edited. JNC1 not touched.

Files: `INVENTORY.md`, `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`, `AMENDMENTS.md`, `cpf1_screen.py`,
`cpf1_screen.out/.json`, `cpf1_screen_MUTATE.out/.json`, `run_main.txt`, `run_MUTATE.txt`.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
