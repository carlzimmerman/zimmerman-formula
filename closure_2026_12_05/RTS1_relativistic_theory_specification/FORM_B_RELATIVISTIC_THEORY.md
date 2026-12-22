# Form B as a relativistic theory: the complete specification (2026-12-05)

**Written at the owner's request:** "i need a relativistic theory today please that is complete". Asked what "complete"
should mean, the owner chose "Full specification".
- This document states the whole theory in one place, as the record adopts it on 2026-12-05: the fields, the action,
  the field equations, the rules on top of them, every constant, and which equation governs each regime.
- Every regime has a defined calculation, so it is complete as a specification. It is not a derived theory. Two of its
  rules are put in by hand (rules 5 and 6). The record shows that rule 6 cannot be built inside the action's own
  family, in the member sense (section 6). At P9 the galaxy regime rests on rule 6 (section 7).
- It computes nothing new, freezes nothing, relabels nothing and adopts nothing.

**How it is checked.** Every phrase in double quotes carries an id [Rnn]. `rts1_audit.py` checks each one verbatim
against its file at a pinned origin commit. It also re-derives two of the equations below independently with sympy:
the Legendre identity behind the law, and the law's own inversion. A planted-error twin must fail every check
(`rts1_audit.out`, `rts1_audit_MUTATE.out`).

An independent Opus review read everything outside the quotes against the sources, and all twelve of its findings
were applied before the first commit. Three were material:
- the law's reduction from the action holds at mu_K = 0, so at P9 the galaxy regime rests on rules 4 and 6;
- the operating L* is 25 pc;
- PAPER70's calligraphic D in T^P clashed with the projected derivative D.

kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Rule 6 and P9
are ADOPTED. Cold dark energy is a gravitating field component, never a particle. Nothing here says the data favour the
theory or LCDM.

## 1. The theory in one paragraph

Gravity is general relativity plus a preferred slicing of spacetime: a clock field, the khronon tau. The acceleration
of the clock's slices carries one new scale, the acceleration of the vacuum, a0 = (1/2) c sqrt(G rho_DE). A polarization
field P on each slice turns that scale into the law g^2 / (a0 + g) = g_Newton wherever the clock stands. Where the clock
falls with the expansion, its conserved charge is cold dust: the cold dark energy, 5.41 units per unit of baryons. A
short-range stiffness on P's charge screens the law out of the Solar System. Two rules, stated on top of the action, say
where the cold charge sits in collapsed systems:
- rule 5: a hot system holds 5.41 times the baryons that fell into it;
  (since 2026-12-21, by Carl's decision, cluster predictions use this text as written: 5.41 times the baryons a cluster still holds
  is the floor, not the prediction, so cluster comparisons are one-sided; see `closure_2026_12_21/CLD_ten_cluster_doors/`)
- rule 6: in a slower system, the cold component is the law's own halo out to the third caustic of the clock's infall,
  and keeps the reference layout's shape beyond it.

## 2. Fields and action

**Fields:**
- the metric g;
- the khronon tau (one clock field that picks a slicing);
- a spatial covector P on each slice (the polarization);
- a Lagrange multiplier lambda;
- matter, minimally coupled.

The record's words: "The metric, one clock field that picks a slicing, and a polarization on its slices." [R01]

**The action.** It is written in Legendre form, the form "every lane has actually solved" [R02]. Units: c = 1 and
K = 4 pi G (restoring c: K -> 4 pi G / c^2, the prefactor of R is c^4 / 16 pi G, and a0 becomes a0 / c^2 inside W).

    S = ∫ d^4x sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] / (4K)
                          + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda n^m P_m }  +  S_matter[g, matter]

    W(p)  = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ]                          the law's potential
    F(Pi) = b^2 f(Pi / b),  b = rho_DE                                   the stiffness (the Pi^6 blend)
            f(q) = (122363904 / 44610575) q^6  for q <= 1/2;  a C^4 convex blend on the layer;  f(q) = q^2 / 2  for q >= 1
    gamma_L = K L*^2 / 2,  L* = 25 pc as run; floor 21.7 pc (canonical) / 22.9 pc (alt)   the screening length
    mu_K = 1e9 per Mpc                                                   the dust stiffness, P9
    a0 = kappa c sqrt(G rho_DE),  kappa = 1/2 FITTED

**Its parts:**
- **The law's potential:** "W(p)=\frac{a_0^2}{K}\Big[-\frac p{a_0}-\ln\!\Big(1-\frac p{a_0}\Big)\Big]," [R03].
  Maximising over P gives back the clock-acceleration term J(Y) of PAPER68's printed action. The record's words:
  "Maximising over $P$ returns the printed $\mathcal J$ exactly:" [R04], where
  max_P [P.A - W(K|P|)] = (a0^2 / K)[u - ln(1 + u)], u = |A| / a0. This audit re-derives that identity (section 9).
- **The stiffness:** the owner's decision of 2026-11-07, "**v3s's stiffness is the blend.**" [R05]. Near zero, the
  stiffness is the pure power "$f(q)=(122363904/44610575)\,q^6$ for $q\le\tfrac12$ ($m=6>d+2=5$)" [R06]. The scale is
  b = rho_DE, the law's own, so there is no new constant.
- **The dust stiffness at P9:** the owner's decision of 2026-12-03, "**mu_K = 1e9 per Mpc (P9)**" [R07], the
  pure-dust limit. It was decided after the data (STF1, STF2).
- **The screening length:** "b = rho_DE; gamma_L = K L*^2 / 2, L* >= 21.7 / 22.9 pc" [R08].

**Definitions,** as in PAPER70:

| symbol | definition |
|---|---|
| Q | sqrt(-g^{mn} d_m tau d_n tau), the clock rate (1/N in unitary gauge) |
| n_m | -d_m tau / Q |
| h_mn | g_mn + n_m n_n |
| l | ln Q |
| A_m | n^n nabla_n n_m = -h_m^n d_n l, the slices' acceleration |
| D_m | h_m^n d_n |
| Pi | nabla_m P^m - P^m A_m |
| P-hat | P / \|P\| |

## 3. The field equations (certified, QX17 / QX17D)

For the blend, read F'(Pi) wherever the raw-kink equations had Pi_+.

    (E1)  n^m P_m = 0                                                     P lies in the slices
    (E2)  (1 + gamma_L F'(Pi)) A_m + gamma_L D_m F'(Pi) = K W'(K|P|) P-hat_m
          lambda = (1 + gamma_L F'(Pi)) n.d ln N + gamma_L n.d F'(Pi)      the P equation
    (E3)  nabla_m [ n^m rho_Q - lambda P^m / Q ] = 0
          rho_Q = nabla_m[(1 + gamma_L F'(Pi)) P^m] / Q + mu_K^2 (Q - 1) / K   the clock's conserved current
    (E4)  G_mn + Lambda g_mn = 2K ( T^mat_mn + T^Q_mn + T^W_mn + T^P_mn )  the metric equation
    (E5)  nabla^m T^mat_mn = 0                                            matter minimally coupled

**The stress tensors:**

    T^Q_mn = g_mn mu_K^2 (Q - 1)^2 / (2K) + (mu_K^2 / K) Q (Q - 1) n_m n_n
    T^W_mn = -g_mn W + K W' P_m P_n / |P|
    T^P_mn = g_mn (P.A) + 2 P_(m d_n) l + (nabla.P) n_m n_n - 2 lambda n_(m P_n)
             + gamma_L [ -g_mn F + Pi F'(Pi) h_mn + h_mn P^r calD_r - 2 P_(m calD_n) ],   calD_m = d_m F'(Pi) - F'(Pi) d_m l

(calD is PAPER70's calligraphic D. It is not the projected derivative D_m of the definitions.)

**Anchors in the record:**
- PAPER70 prints the equations, e.g. "&\text{(E1)}\quad n^mP_m=0,\\" [R09],
  "&\text{(E4)}\quad G_{mn}+\Lambda g_{mn}=2K\big(T^{\rm mat}_{mn}+T^Q_{mn}+T^W_{mn}+T^P_{mn}\big)," [R10] and
  "(E5) Matter is minimally coupled, $\nabla^mT^{\rm mat}_{mn}=0$." [R11].
- They are certified against a direct variation: "Each equation is compared with a direct Euler--Lagrange variation"
  [R12], with residuals at or below 1.2e-40.
- The blend's stress term is certified separately: "QX17D certified the general form against a direct variation"
  [R13].

**3+1 structure.**
- P and the lapse carry no time derivatives, so the P equation and the lapse equation are constraints on each slice.
- The tensor principal part is GR's: "the tensor principal part is GR's, so $c_T=c$." [R14]
- **Status:** these 3+1 steps come from QX17B. Its Lean kernel (12 theorems) passes. The lane as a whole is not
  certified: its numerical ADM row failed as frozen on a sign convention, and its spherical solver did not converge
  (PAPER70, section 3).

## 4. The rules on top of the action

**Rules 1-4 are the action.** Rules 1-5 are the owner's form-B decision of 2026-11-09, and rule 6 that of 2026-11-29.
The record's words:
1. **Fields:** as above [R01].
2. **One conserved charge:** "The clock equation is a conserved current." [R15] The universe carries X = 5.41 units of
   it per unit of baryons, "Omega_c / Omega_b = 5.41, FITTED" [R16].
3. **Falling clock:** "Where the clock free-falls with the expansion the charge is cold dust (w = 0)." [R17]
4. **Standing clock, the law:** "a0 = kappa c sqrt(G rho_DE) and kappa = 1/2 FITTED." [R18]

**Rules 5 and 6 are rules, not solutions of the action:**
5. **Counted once:** "A halo is made of the charge its region brought." [R19] A hot system holds 5.41 times the baryons
   that fell into it: "(The hot branch is a rule, not a solution of the action.)" [R20]
6. **The joint:** "In a system slower than v*(z) the cold component is the law's own halo, unscaled, inside the third
   caustic of the" [R21] clock's infall, R_3. Outside R_3 the rest of the system's share keeps the reference layout's
   shape. A system faster than v*(z) keeps the reference layout at every radius. Rule 6 is "adopted, with the integer
   k = 3" [R22].

**What rule 6 carries at P9.** At P9 the dust stiffness mu_K does nothing in galaxies or the Solar System: "**Rule 6
alone keeps the cold dark energy out of them.**" [R23]

## 5. Every number in the theory

| number | value (canonical / alt) | status |
|---|---|---|
| kappa | 1/2 | FITTED |
| X, the cold share | 5.41 units per unit of baryons | FITTED, to the CMB |
| k (rule 6's caustic) | 3 | an integer, chosen by looking (from a family of two) |
| mu_K | 1e9 per Mpc (P9) | chosen after the data (STF1 / STF2), the owner's decision of 2026-12-03 |
| L* | 25 pc as run; floor >= 21.7 / 22.9 pc | the floor is the outer globular clusters' 95 % limit (D10). The G1-G3 gate numbers were computed at 24 pc |
| eta, f_hot, n | 1, 5.41, 6 | as adopted, listed with L* in STF1's criteria: "XJ1 exact junction, L* 25 pc, eta 1, f_hot 5.41, n 6, b rho_DE" [R37] |
| b | rho_DE | the law's own scale; no new constant |
| power in F near 0 | 6 | the smallest integer with m > d + 2; admissible, not forced |
| v*(0) | 668.5 / 807.9 km/s, falling as H0 / H(z) | an algebraic speed intersection, not a derived transition |
| R_3 | 0.535 R_fold today, 0.47-0.51 at z 2.2-4.4 | a lane's construction (FLD1's shells), not derived from the action |
| Lambda | the observed vacuum energy | input, as in GR; it also sets rho_DE, hence a0 and b |

Two constants are fitted, one integer is chosen by looking, and one stiffness point is chosen after the data.

## 6. What is derived and what is not (gate G0)

**Derived from the action:**
- the law where the clock stands;
- cold dust where it falls;
- the conserved charge;
- c_T = c;
- the PPN values;
- the lensing structure.

**Not derived:**
- **Rules 5 and 6.** The record: "The adopted layout is drawn, not delivered." [R24] And "**The joint is CLOSED in the
  member sense: it is NOT CONSTRUCTIBLE in form B's action family.**" [R25] Only a term outside the family reopens it.
  Seven families of completions (ARA3) died at named gates, and so did all 3,712 concrete action draws of ARA7's
  grammar.
- **kappa = 1/2 and the share 5.41.** Both are fitted. For kappa: "$\kappa$ is fitted; a Lean proof shows that it is
  not derivable from the programme's premises." [R35]

**The two-field route is closed too.** After the owner's "Build form C" (decision b3f427e8c7), FCL1 states:
"**Form C is CLOSED in the member sense: every member written and graded fails at a named wall, on both footings.**"
[R48] (`closure_2026_12_05/FCL1_form_c_closure_statement/`). Its data line (FMC6): KiDS lensing around host-free lenses
asks for rule 6's own structure.

**So G0 reads FAILS.** The law's action (rules 1-4) PASSES on its own: "covariant field equations derived and
certified" [R36] (ARA3, sub-row G0a).

## 7. The theory regime by regime: which equation, and the word it earns

Gate words are ARA3's table (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`), unchanged at
P9 (the open-decisions page written after FBR1: "**9 PASSES, 6 FAILS, 1 NOT DECIDED.** The batch moved no gate word, and
the name is not earned." [R26]). G8 is the exception. It reads by the owner's G8 package
(`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`, the owner's "Yes, adopt it", about 02:35 UTC on
2026-12-05).
Cosmology rows are STF2's at P9.

| regime | what governs it | prediction | word |
|---|---|---|---|
| **Solar System** | stiffness on: inside L*, the "Cassini hedgehog" [R27] screens the law | PPN gamma = beta = 1; alpha1 = alpha2 = 0; the Sun's external-field quadrupole far below Park's line | G1 PASSES, G3 PASSES, G9 PASSES |
| **Gravitational waves** | the tensor principal part is GR's | c_T = c, \|dv/c\| <= 5.1e-32 / 6.2e-32 | G4 PASSES |
| **Light bending** | one potential: Psi = Phi at O(GM) | lensing mass = dynamical mass | G5 PASSES |
| **Wide binaries** (2-30 kAU) | screened, inside L* of the system's stars | Newton: gamma_v - 1 about 8e-6 | G2 FAILS (Arm A's band); G15 NOT DECIDED (the DR4 label is UNDECIDED) |
| **Outer globular clusters** | the law, with L* at D10's floor | passes by construction of L* | G6 PASSES |
| **Isolated galaxies, inside R_3** | **at P9: rule 4's law, with the cold component placed by rule 6.** The action's static weak limit is "Static, weak, $\gamma_L=0$: $\nabla\!\cdot[\mu(\|\nabla\Phi\|/a_0)\nabla\Phi]+\mu_K^2\Phi=4\pi G\rho_b$, $\phi=\psi$." [R28]. It reduces to the law only at mu_K = 0: "Spherical, $\mu_K=0$: the law $g_N=g^2/(g+a_0)$" [R29]. At P9 the dust term's range is 1/mu_K, about 200 AU, so no static solution of the action yields the law in galaxies. The regime rests on rules 4 and 6 | the radial acceleration relation; SPARC rms 0.056 dex | G10 FAILS overall, through G10c: SPARC passes; low-surface-brightness discs and HI-rich UDGs fail. By decision 12-08a the X-ray ellipticals (G10d, graded +0.210 / +0.189 against 0.15) and the FG1 tilt on canonical (G10b, graded +0.170 against 0.15; alt PASSES) read NOT DECIDED (RED TEAM) |
| **Milky Way** (to 82 kpc, inside R_3) | the law | Gaia DR4 curve: every sealed row NOT DIAGNOSTIC; like for like with LCDM's predicted halo LEVEL / LEVEL | G12 PASSES |
| **Galaxy outskirts beyond R_3, galaxy-galaxy lensing** | rule 6: the reference layout beyond R_3 | KiDS 0.5-3 Mpc profile | G11 FAILS: G11a FAILS; G11b (rows 12 and 13 with rule 6) NOT DECIDED; G11c (lensing = dynamics) PASSES. On the data side, KSY1, KSI1, KSI2 and HFG1 are consistent with the 0.5-1.1 Mpc gap living in the lens sample's isolation and environment. Three readings stand: leaked satellites, a shortfall of the harness, and emptier sight lines. Around host-free lenses the outer groups pass, and G11a still FAILS: canonical on chi^2 and at 0.08-0.13 Mpc; alt on chi^2, FRAGILE |
| **Hot systems: clusters, groups** | rule 5, the hot branch, with the reference layout at every radius | X-COP amount; Bullet offsets; outer shear | G13 FAILS (outer shear, ZN4 +4.41 with statistics only); other cluster rows NOT DECIDED. Since 2026-12-21: G13a reads NOT DECIDED, and a cluster row can read FAILS or NOT FALSIFIED (one-sided), never PASS |
| **Cosmological background** | FRW with P = 0: "$\bar Q=1+I_0/(2\mu_K^2a^3)$ and a dust-like $\rho\propto a^{-3}(1+w_0/a^3)$." [R30]; at P9 the stiff part is negligible | dust, 5.41 times the baryons | G14 PASSES (by construction: 5.41 is fitted to the CMB) |
| **Early universe at P9** | the same, at mu_K = 1e9 per Mpc | BBN stiff phase 5.3e-6 (line 0.067); DESI DR2 BAO (carried from CSA1, because STF2's absolute-BAO check failed); DESI DR1 f sigma8; PR4 CMB-lensing amplitude 0.993 +- 0.024 | STF2: "P9 passes 7 of the 8 data rows" [R31]; KiDS S8 FAILS (sigma8 0.827, 5.6 widths above raw KiDS) |
| **Lyman-alpha forest** | rule 6's third caustic | holds at flux level, blind, fragile to the gas smoothing scale | not a gate; at matter level (the older gate) it PASSES canonical and FAILS alt |
| **Health** | the quadratic action | no ghost (H1); no gradient instability, with limits (H2); instantaneous constraints on each slice (H3) | **G8 PASSES, by the owner's G8 package**: G8a PASSES; G8b "**PASSES, with limits.**" [R38]; G8c PASSES by one global time. Printed beside it: "Criterion A, the light cone, reads **FAILS** for form B and for every theory of its family" [R39]. The criterion was chosen after grading |
| **Dark-matter particle** | none | cold dark energy is a field component | G7 PASSES |

**The count at P9, both footings, by decision** (the owner's G8 package; the light-cone FAILS is printed beside G8; the
revised G8 rows are in `closure_2026_12_04/GTL3_every_passing_row_in_lean/G8_ROWS_REVISED.md`):
- PASSES: G1, G3, G4, G5, G6, G7, G8, G9, G12, G14 (10);
- FAILS: G0, G2, G10, G11, G13 (5);
- NOT DECIDED: G15 (1).

The decision's line: "Counts on both footings become 10 PASSES (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14), 5 FAILS
(G0, G2, G10, G11, G13), 1 NOT DECIDED (G15)." [R40]

**Before the decision,** the frozen table's count stood as follows: "**Counts, both footings.** PASSES: G1, G3, G4, G5,
G6, G7, G9, G12, G14 (9). FAILS: G0, G2, G8, G10, G11, G13 (6)." [R32]
- G8 moved by the owner's choice of what the gate grades. Two parts are choices and one is a calculation with its
  review.
- The frozen table is left as committed.

**Note 2026-12-07: a seventeenth row, G16 (pulsars).**
- **How it was added.** The owner added it by decision 12-07l
  (`closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md`):
  "**G16, the Milky Way's off-plane (vertical) field from pulsar line-of-sight accelerations: FAILS on both footings.**"
  [R49] That decision stays as written.
- **How it reads now.** Its word was changed by decision 12-07n
  (`closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md`, the owner's "Yes, change it"):
  "**G16, the Milky Way's off-plane (vertical) field from pulsar line-of-sight accelerations: NOT DECIDED for form B on
  both footings.**" [R51]
- **Why.** Form B does not fix the cold component's shape around a disc. By the decision of 2026-11-24 a vertical row
  is scored kill-only on a bracket of three readings, and PSR1 graded only one of them. RKZ2 and RKZ3 read the bracket
  as NO VERDICT. The row now reads as in `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/G16_ROW_2026-12-07n.md`.
- **Always printed beside it:**
  1. The exact-field (disc-hugging) reading alone FAILS on both footings. It carries the flag NEITHER DESCRIBES THE DATA
     (chi^2 per pulsar 31 to 41 for every model), and its size is about 2 to 4 sigma.
  2. The round reading was read on the pulsars only after the result.
  3. NOT DECIDED is not PASSES. Of the three readings only the exact field solves a field equation, and no equation of
     the record produces a round reading. Section 7's isolated-galaxies row says why: at P9 no static solution of the
     action yields the law in galaxies.
  4. The row was made a gate after it had been graded, and its word has been changed once.
- **Tally by decision:** "**10 PASSES / 5 FAILS / 2 NOT DECIDED over seventeen rows**" [R52].
  - FAILS: G0, G2, G10, G11, G13. NOT DECIDED: G15, G16.
  - Decision 12-07l's "**10 PASSES / 6 FAILS / 1 NOT DECIDED over seventeen rows**" [R50] is superseded.
  - The sixteen frozen gates' counts above are unchanged.

**Note 2026-12-08: G10b canonical and G10d read NOT DECIDED (RED TEAM).**
- **How.** By decision 12-08a
  (`closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md`, the owner's "Yes, move both"):
  "**G10b canonical (FG1's Upsilon tilt on the exact field) and G10d (X-ray ellipticals) move from FAILS to NOT
  DECIDED (RED TEAM)**" [R53], as RTG10 reads them. The rows now read as in
  `closure_2026_12_03/RTG10_red_team_g10_rows/G10BD_ROW_2026-12-08a.md`.
- **Always printed beside them:** G10b canonical's graded +0.170 against the 0.15 line (bootstrap sd 0.127; alt PASSES
  at +0.090); G10d's graded +0.210 / +0.189 dex (Kroupa) against the 0.15 line. EIM1 reads, as information only (its
  frozen word is NOT EVALUABLE), +0.055 / +0.037 (G + gas) and +0.111 / +0.091 (C + gas). The ellipticals' outward
  growth to 8 R_e is measured (EIM2) and reproduced by another team (EIM3). NOT DECIDED (RED TEAM) is not PASSES.
- **G10 as a whole:** "**G10 as a whole still FAILS, through G10c**" [R54] (AGC 114905 -0.73 dex, 105 HUDs -0.65 dex
  below form B on canonical). The tally by decision stays 10 / 5 / 2 over seventeen rows; FAILS G0, G2, G10, G11, G13.

## 8. Limits stated with the theory

These are stated wherever the action is stated.

1. **Well-posedness is local in time, and spherical only.** "well-posedness is local in time; it is tested in spherical
   3D only, and non-radial ($l\ge1$) modes are untested;" [R33] Folds are unchanged by the blend. Smooth solutions form
   ordinary gas shocks after about sqrt(a / Pi) of a crossing time (AC20, as the Pi^6 decision states). Weak or shock
   solutions are not graded.
2. **Causality.** The P equation and the lapse equation are constraints on each slice, so they act instantaneously
   along it. The signal is about 1e-67 m/s at 3 light-seconds from 1000 kg moving at 1 m/s (ARA3 G8c).
   - The owner's G8 package grades H3 by one global time, with no closed signal loops: PASSES.
   - Read against the light cone it FAILS, for form B and its whole family, and that line is printed beside the word.
   - "The choice of criterion was made **after the row had been graded** under criterion A" [R41].
3. **Screened stars and the law: answered by SSG1** (`closure_2026_11_30/SSG1_screened_star_superposition/`).
   - "**WORD [canonical]: SUMS TO THE LAW.**" [R45] The same holds on alt. The largest |R - 1| is 6.4e-9 / 6.8e-9 over a
     sphere and a disc at 1-30 kpc, against a line of 1e-3.
   - **Scope.** "Since the response is linear, the coarse-grained field is the smooth law at first order, exactly." [R46]
     That is first order about the galaxy's own field. The second-order correction is a deficit, "only 7e-6 to 3e-5 of
     x0" [R47].
   - The lone star is the exception: it recovers the law only beyond L*^2 / (2 r_M), about 6 kpc for the Sun.
   - Before SSG1 the question was open; PAPER70 said so: "An isolated point Sun reaches only 0.71/0.67 of the law at
     $10^3L_\star$, so whether a galaxy built from screened stars shows the law is open." [R34]
4. **Rule 6 is load-bearing everywhere at P9.** It is adopted, not derived, and without it the family is EMPTY (RPS1).
   - At P9 the K(Q) dust is Jeans-unstable inside the Solar System at every wavelength above about 1,300 AU, with an
     e-fold of about 55 Myr. Only rule 6 keeps it out. The G8 package leaves this branch out of G8 and charges it to
     G0. G8b's own limits travel with its word: a positive floor on the graded domains only; a linear test only; the
     P9 word rests on the mu_K = 0 operator bound.
   - In galaxies, too, the law holds by rules 4 and 6, not as a static solution of the action at P9 (section 7).
5. **The fitted and chosen numbers** of section 5 carry no predictive weight as fits.
6. **Past shock formation, the action alone does not fix the solution.** BL2D3's review (PROPOSED wording for limit
   L5, not applied) says: "Past breaking the action fixes the solution only after a choice of jump conditions" [R42].
   The choice is which two of charge, momentum, energy or the phase's Bernoulli law, together with an admissibility
   rule. Neither is made in the record.
7. **The clock's rest frame for systems inside a host** is not fixed by an adopted statement.
   - KFR1 proposes a convention, and KFR2 reviewed it: "**STANDS WITH LIMITS**: it removes the inventory's
     contradictions and changes no gate word under the record's primary reading" [R43].
   - It is not adopted. Its consequences for hosted systems are under test (HSG1 / HSG2, FCG1 / FCG2; a disc-galaxy
     run is in progress).

## 9. The audit's independent checks of two equations (sympy; `rts1_audit.py`)

1. **The Legendre identity.** For K|P| = p in [0, a0) and |A| = a:
   - max_p [p a / K - W(p)] = (a0^2 / K)[u - ln(1 + u)], with u = a / a0;
   - the maximum is attained at p = a0 u / (1 + u).
   - The audit checks the stationarity condition, the value at the maximum and the second derivative's sign
     symbolically.
2. **The law from the Legendre map.**
   - The maximiser defines mu(x) = p*/a0 = x / (1 + x), with x = g / a0 and g = |A|, the slices' acceleration
     (|grad Phi| in the weak limit). That is the mu of the static weak limit [R28].
   - In spherical symmetry and at mu_K = 0, that equation's Gauss law reads mu(g / a0) g = g_N. The audit checks that
     this equals g^2 / (a0 + g), the law [R29].
   - This is the law as the action delivers it at mu_K = 0. At P9 it holds in galaxies as rule 4, placed by rule 6
     (section 7).
   - It also checks that g -> g_N is increasing for g > 0, so the law inverts uniquely, with
     g = [g_N + sqrt(g_N^2 + 4 a0 g_N)] / 2.

## 10. What can still kill it, and what is the owner's to decide

**Dated kill tests.** These are the closure statement's seven frozen lines, unchanged, every sealed prediction scored as
frozen.
- The Gaia DR4 wide-binary label read UNDECIDED on both footings: survival, never confirmation.
- The Milky Way seal read NOT DIAGNOSTIC, and the like-for-like test LEVEL.

**The owner's open decisions** (`closure_2026_12_03/OWNER_DECISIONS_OPEN_2026-12-03.md`). Items 1 and 2 there, the
causality criterion and the Jeans branch, were decided by the G8 package. Three remain:
1. the G2 / G15 wording: both are Arm A's gates by construction, so a screened form can never pass both;
2. an erratum to scorecard rows 12 and 13;
3. whether the red-team words enter the gate table.

**Health questions the G8 package leaves open and named:**
- **The nonlinear test of the blend.** Section 8, item 6.
- **Strong coupling.** KSC1 reads **NOT DECIDED** at P9 on both footings. At 1 AU the strong-coupling length is
  41-44 micrometres, against the frozen laboratory scale of 50 micrometres. At mu_K = 0 it reads WEAKLY COUPLED ON
  THE SCALES USED.

**Lanes landed on 2026-12-04/05 that bear on the specification.** All are information only, and none moves a gate word.
- **The action alone at P9, in the Solar System (JDB1).** "For the action alone (Case A, no rule 6), on both footings,
  the planetary" [R44] ephemerides are exceeded, by about 1e7 times the bounds. With rule 6, nothing reads outside.
  This is section 8, item 4, measured.
- **The moving Sun's inner core at P9 (MSC1).** NOT DECIDED (KNOWN ANSWER FAILED) everywhere. The core's l >= 2 part
  stays far under every line. The deciding l = 1 term is the solver's.
- **Lean certificates.** The step from each row's numbers to its word is indexed, row by row, in
  `closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5_INDEX.md`. The statuses run from NOT CERTIFIED up to CERTIFIED.
  - G8b's chain is certified in its discretised form (H2N5: "G8b CHAIN CERTIFIED (DISCRETISED)" on both footings).
  - Its continuum step is certified under three named hypotheses.
  - It counts for G8b only on an owner line.

**What would make it a derived theory, not a specified one** (none exists in the record):
- an action outside form B's family whose solutions place the cold charge as rules 5 and 6 do;
- a derivation of kappa = 1/2 (the vacuum-response identity, named and missing);
- a derivation of the share 5.41.

## 11. The theory in one statement

Form B is general relativity plus a clock field whose slices' acceleration carries the vacuum's acceleration
a0 = (1/2) c sqrt(G rho_DE). The theory is complete as a specification:
- one certified action at P9 with the Pi^6 screen;
- five field equations;
- two rules that place the cold charge in collapsed systems;
- a constants table with two fitted numbers, one integer chosen by looking and one stiffness chosen after the data.

It gives a defined prediction in every regime:
- the Solar System and gravitational waves are GR's;
- light sees one potential;
- galaxies follow the law inside the third caustic, by rules 4 and 6 at P9;
- the cosmology is dust at 5.41 times the baryons.

By decision, it passes 10 of the 16 frozen gates and fails 5. The seventeenth row, G16 (pulsars), reads NOT DECIDED for form B (its exact-field reading alone FAILS), for 10 / 5 / 2 over 17 rows. G8 PASSES by the owner's package, graded by one global time,
with the light-cone FAILS printed beside it (criterion chosen after grading). The 5 fails are:
- G0, because rules 5 and 6 are rules, not solutions of the action, and rule 6 is not constructible in its family
  (member sense);
- G2, Arm A's wide-binary band;
- G10, low-surface-brightness discs (through G10c; G10b canonical and G10d read NOT DECIDED (RED TEAM) by
  decision 12-08a);
- G11, KiDS lensing beyond 0.5 Mpc;
- G13, the outer cluster shear.

One gate, G15, is NOT DECIDED, and so is the added row G16. No registered prediction has come true. The record says the missing step is a derivation,
not a measurement.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 ADOPTED. Adopts nothing.
