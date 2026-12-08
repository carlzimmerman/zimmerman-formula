# HHG1 result: no form-B-class screen at the wide-binary scale was found to keep the planets clean, and none is excluded at the gate level

2026-12-08. Criteria `HHG1_CRITERIA.md` (origin ed0ca7f0c5), committed alone first. Departure D1 (origin 449d814c71,
POST RESULT): a defect in K1's attainment check, committed alone before the fix. The rerun reproduces run 1 outside K1
(`run1.log` against `hhg1.out`). Script `hhg1.py` -> `hhg1.out` / `hhg1.json`, 9 s, single thread.
Information only: no gate word changes, and any move is the owner's. kappa = 1/2 and 5.41 FITTED. Footings are never
pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Cold dark energy is a gravitating field component, never a
particle. Nothing adopted.

## Words

| class | footing | G6 central (floor 18.10 / 19.30 pc) | G6 corner (no floor) |
|---|---|---|---|
| C-N, Neon's U(x, Pi) | canonical | **NOT EVALUABLE** | **NOT EVALUABLE** |
| C-N | alt | **NOT EVALUABLE** | **NOT EVALUABLE** |
| C-B, the form-B class (F(Pi), any one-sided convex shape) | canonical | **NOT EVALUABLE** | **NOT EVALUABLE** |
| C-B | alt | **NOT EVALUABLE** | **NOT EVALUABLE** |

Beside the lane words:
- **Step 1, A-word (both footings): CHEAPEST FLIP CLOSED.** The moving reading does clear Mars, but the same reading
  removes the wide binaries' boost.
- **Reduction R1 (C-B; static, isolated, spherical Sun-mass star; mu_K = 0): SCREENED IN PART, certified.**
  - Any form-B-class screen that keeps Earth, Mars and Saturn under their lines keeps the Sun-mass field strictly below
    the law out to R* = 28.59 / 30.92 kAU.
  - It keeps the field below Arm A's fraction of the law (f_A 0.942 / 0.916) out to R*_A = 27.49 / 28.59 kAU.
  - These rest on exact Farkas certificates (165 of 165) and Lean (exit 0).
  - G6 is not used, so the central and corner cells agree.

**Why the lane word is NOT EVALUABLE and not INFEASIBLE.** The criteria allow INFEASIBLE only with a certificate in the
gate's own state. R1 is not that state, for three reasons:
- **Field.** The binaries sit in the Milky Way's field.
- **Mass.** They span pair masses, while R1 is proven for 1 Msun.
- **Estimator.** G2 is graded through the pooled estimator, and R1 does not exclude a boost beyond R* above the law.

FEASIBLE needs an explicit U verified by a direct solve in that state. None was found or run.

## 1. The hedgehog (step 1)

**Which term.** The cause is the grad-div stiffness gamma_L F(Pi), Pi = div P (RTS1 lines 57-59; gamma_L = K L*^2/2).
- Inside L*, |P| << a0, so the law's own restoring term W'(p) - p = p^2/(a0 - p) is second order.
- Nothing but the stiffness gradient can then balance the Sun's Newtonian pull: gamma_L grad F'(Pi) = -grad Phi_N.

**Why the anomaly is constant.**
- F'(Pi) tracks the Newtonian potential, not the density: Pi = (2/L*^2)(-Phi_N) + c.
- A 1/r potential makes the enclosed charge grow as r^2, so Q_enc/r^2 is constant: P = (G M/L*^2) r-hat.
- This holds out to where the hedgehog meets the law, about L*^2/r_M: 43 / 48 kAU at L* 0.09 pc, isolated.
- a0 cancels, so the anomaly is the same on both footings.
- Derived with sympy, residual 0 (A1). The spherical Euler-Lagrange equation of the reduced functional, sigma' =
  W'(p) - p - g_N with sigma = F'(Pi), is also residual 0.

**REST** (Sun at rest in its clock, the record's static reading). Ratios are to the Mars / Saturn / Earth lines of
1.40e-15 / 6.9e-15 / 8.6e-15 m/s^2.

| L* | G M_sun/L*^2 (m/s^2) | Mars | Saturn | Earth |
|---|---|---|---|---|
| 0.09 pc | 1.72e-11 | **1.23e4** | 2.49e3 | 2.00e3 |
| 0.0887 / 0.0906 pc (ARA6 L*-hat) | 1.77e-11 / 1.70e-11 | 1.27e4 / 1.21e4 | 2.57e3 / 2.46e3 | 2.06e3 / 1.97e3 |
| 0.130 / 0.133 pc (band top) | 8.3e-12 / 7.9e-12 | 5.9e3 / 5.7e3 | 1.2e3 / 1.1e3 | 9.6e2 / 9.2e2 |
| 24 pc | 2.42e-16 | 0.173 | 0.035 | 0.028 |
| 25 pc (form B as run) | 2.23e-16 | 0.159 | 0.032 | 0.026 |

**MOVING**, read from the record (A3):
- **Linear order** (beta = 0, any mu_K; X15, KFR1 L2). A source moving through its clock carries P = 0 and Newton's Phi
  outside R_A = 0.034 AU. Mars sits at 45 R_A. **The Mars anomaly is 0 at linear order, at every L*, on both footings.**
- **P9 with mu_K in the operator** (MVS1). The moving Sun's supply-limited core is **7.3e3 / 8.4e3 times Mars's line**
  (monopole). That figure does not depend on L*, and it is not bounded under the line.
- **mu_K = 0, nonlinear** (MS3). Mars <= 0.617 of its line, but only at 21.7-24.6 pc. **No cell at 0.09 pc.**
- **The same moving reading for a DR4 wide binary** (MVS1 / CQ2 V3S-MOVE): gamma_v - 1 = **4.9e-8 / 5.7e-8**, against
  Arm A's low edge 0.1614 / 0.1917.
- DR4 barycentres orbit with the disc as the Sun does, so a reading keyed on speed through the clock treats them alike.

So the cheapest flip does not exist. Whichever reading clears Mars also takes away the boost G2 needs.

## 2. The screen search (Neon's SCR-NG1, corrected)

**The proven rows.**
- **T1 (exact, any U, any geometry, embedded, nonlinear).** From Poisson plus Gauss, the monopole anomaly at radius R is
  Q(R)/R^2, where Q is the enclosed charge of Pi. G3, counted as the record counts the hedgehog, becomes linear rows
  |Q(r_X)| <= eps_X r_X^2 at 1.0, 1.524 and 9.58 AU.
- **T2 (C-B, R1).** sigma lies in dF(Pi) with sigma >= 0, and sigma' = p^2/(1 - p) - g_N.
  - Before the first r_t >= 1 AU with sigma' >= 0, sigma is positive and strictly decreasing.
  - Since dF is a monotone graph, Pi >= 0 and Pi is nonincreasing there.
  - An exit through the negative root is excluded, because Q >= -e_E.
  - There is no crossing between Earth and Saturn (checked).
- **T3.** An LP over shell averages of Pi:
  - rows: the planet rows, Pi >= 0, monotonicity, and the crossing row Q(r_t) >= f r_t^2 p_law(r_t);
  - its maximum equals the best two-planet bound to 4e-16 (HiGHS), and the Mars-Saturn step profile attains it (K1);
  - each certified r_t has an exact-rational Farkas certificate (y^T A = 0, y^T b < 0);
  - the continuous range uses the fact that the bound and r^2 p_law both increase with r;
  - Lean checks every interval in integers, together with a root bound on p_law.

**The envelope**, E(r) = the largest monopole anomaly any form-B-class screen clean at the planets allows (R1,
units of a0), against the isolated law:

| r (kAU) | 2 | 3 | 5 | 7 | 10 | 15 | 20 | 30 |
|---|---|---|---|---|---|---|---|---|
| canonical E / p_law | 0.016 | 0.026 | 0.051 | 0.082 | 0.144 | 0.285 | 0.476 | 1.00 |
| alt E / p_law | 0.014 | 0.022 | 0.043 | 0.071 | 0.127 | 0.254 | 0.425 | 0.90 |

- **What bounds it.** Mars and Saturn cap the charge density beyond Saturn at 2.33e-5 / 1.93e-5 a0/AU. The anomaly can
  then grow at most like a uniform charge, p <= Pi_max r/3.
- **The bound is nearly reached by an explicit member** (K2, direct shooting solve). The capped screen F'(Pi) =
  gamma Pi/(1 - Pi/Pi_k) passes the planets and sits at 0.85 of E. It gives 1.3 % / 3.5 % / 8.4 % / 20 % of the law at
  2 / 5 / 10 / 20 kAU (canonical).
- **Form B's own quadratic** at a planet-clean L* (12 pc) is a pure hedgehog: Mars 0.691, and essentially 0 of the law
  across the DR4 range.

**Where the DR4 signal is.** DR4's significance sits in the inner bins. Bins 2-10 kAU carry 22.3 of the 27.67 chi2 of
r_b = 0. That is exactly where the envelope allows only 1.4-14 % of the law. Out to about 5.6 kAU the internal field
exceeds the Milky Way's (g_e 1.9 x 9.36e-11), so the isolated reduction is closest to the real state there. Beyond
about 10 kAU, the law's boost in the external field is smaller than the isolated one, so R1 constrains those bins less.

**Neon's full class C-N.** In the Milky Way, x is about x_e = 0.66 at the planets (|delta P|/P_e <= 1e-4). So G(x_e, .)
acts at the planets as a form-B F, and T1-T2 hold there. In the binaries, however, x moves by O(0.5) once they are
boosted. The G_x term then enters the stress balance, bounded only by (Pi sigma - G)/min(x, 1 - x). No proven linear
row ties G at x_e to G at the binaries' x. So an LP of necessary conditions for C-N cannot be built from what is proven
here, and Neon's Farkas route gives NOT EVALUABLE for it.

## 3. What a flip of G2 would cost each other gate

- **G2 as graded is Arm A's band.**
  - ARA6's form-B fit at L*-hat already sits below it (gamma-hat 1.1575 < 1.1614 canonical, 1.1775 < 1.1917 alt).
  - So even without the planets, form B's own screen at the DR4 length does not flip G2.
  - In R1, the only witness found is L* -> 0, the unscreened law (control C2).
- **G3 (planets).**
  - Form B's quadratic at 0.09 pc: Mars 1.23e4 x its line.
  - The whole form-B class in R1: clean planets force the Sun-mass field to at most 1.6 % (2 kAU) to 14 % (10 kAU) of
    the law. Flipping G2 through this class means giving up G3, unless the embedded, mass-spanning, pooled state
    differs from R1 by these factors.
- **G6.**
  - Central cell: any L* <= 0.13 pc misses the 18.10 / 19.30 pc floor by about 140.
  - Corner: no cost (P4R1).
- **G1 (Cassini).** Passes at 0.09 pc: C6's Route N floor is 0.069 / 0.063 pc. Below 0.069 pc, in the lower part of
  the canonical band (0.061 pc), it is NOT COMPUTED.
- **Moving reading.** It costs G2 itself. At P9 with mu_K in the operator it also costs G3: the core is 7.3e3 / 8.4e3
  times Mars's line.
- **G4, G8, G10.**
  - Form B, L* moved: unchanged (ARA6: they probe scales above 1 kpc or sectors independent of the static stiffness).
  - C-B in R1: the planets alone give the certificate, and G10 would only add rows.
  - An x-keyed C-N screen: G10's outskirts (low x) would have to be checked. Not done.

**What would move the word.**
- **To INFEASIBLE for C-B, three lemmas are needed:**
  1. T2 in the embedded state, where sigma is not spherical beyond about 5 kAU;
  2. a lemma carrying the bound from the Sun to pair masses of 0.5-3 Msun;
  3. an outer bound on the pooled gamma_v given per-pair caps. A boost above the law beyond R* is not excluded by R1.
- **To FEASIBLE:** an explicit U and a 3-D solve in the Milky Way's field.
- Neither is a lane-sized step on this machine.

## 4. Checks

| check | result |
|---|---|
| K0a | PASS: nu equals udp1.py's `nu` (max \|d\| 0); g^2/(1+g) = g_N identity residual 0 |
| K0b | PASS: C6, G M_sun/(24 pc)^2 = 0.1728 of Mars's line |
| K0c | PASS: ARA6 Mars at L*-hat 12650 against 12661 canonical (0.09 %); alt 12120 against 12131 |
| A1 | PASS: hedgehog and EL residuals 0 |
| A3 | PASS: every record figure read from its pinned file |
| K1 | PASS after D1: LP = analytic bound to 4.4e-16 / 6.7e-16; attained by a feasible step profile |
| T2 | PASS: no crossing on [1, 9.58] AU; negative exit excluded |
| CERT | PASS: 41/41, 41/41, 42/42, 41/41 exact Farkas certificates |
| K2 | PASS: quadratic (12 pc) Mars p / (G M/L*^2) = 1.000000, planets 0.11-0.69; capped member planets 0.07-0.85; both under E (max p/E 0.140 / 0.850) |
| C1 | PASS: drop G2 gives FEASIBLE; form B at 25 pc, Mars 0.159 |
| C2 | PASS: drop G3 gives FEASIBLE (LP unbounded); v3s at 0.09 pc printed beside (R1 p/p_law 0.19-0.79 canonical) |
| MUTATE | **bites**: with the G3 rows stripped, 0 of 165 certificates verify and the LP is unbounded; exit 1 (`hhg1_MUTATE.out` / `.json`) |
| Lean | `HHG1.lean` exit 0. It holds 13 theorems: REST inequalities, form B at 25 pc clean, 8 per-interval certificate and root-bound lists, the R1 and A words. `HHG1_MUTATE.lean` (canonical R1 word flipped) exits 1. Beside, not frozen: swapping one certificate pair also exits 1 |

## Files

| file | what it is |
|---|---|
| `HHG1_CRITERIA.md` | frozen criteria |
| `DEPARTURES.md` | D1 |
| `hhg1.py` | the script |
| `hhg1.out` / `hhg1.json` | outputs of the rerun |
| `run1.log` | run 1, before D1 |
| `hhg1_MUTATE.out` / `.json` | the MUTATE run |
| `HHG1.lean` / `HHG1_lean.out` | the Lean certificate and its output |
| `HHG1_MUTATE.lean` / `HHG1_MUTATE_lean.out` | the flipped-word mutant and its output |

The inputs are read only.
