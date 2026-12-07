# CQ2X1 record check: Solar System / Cassini / EFE quadrupole rows already on the record

Written before any CQ2X1 number. Lane id: `CQ2` is taken (`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/`, the v3s DR4 seal,
and the 12-05 "CQ2 = MOVE" decision); `CQ2X` appears nowhere in the record or in `git log`. kappa = 1/2 FITTED.
Footings never pooled. Adopts nothing.

## 1. The record already has a Q2 number for the standing law (FPP1's "NOT FOUND" is wrong in substance)

FPP1 (`closure_2026_12_07/FPP1_first_principles_phase0/FPP1_AXIOM_MATRIX.md`, 8bd954ed5c) lists "Cassini +10 sigma /
Saturn -6322 mas/cy" as NOT FOUND. Neon's exact wording is not on the record, but its substance is: the standing
law's unscreened EFE quadrupole has been computed three times.

| row | origin | quoted |
|---|---|---|
| ARA3 G1 calibration, exact AQUAL (ARA2's solver), g_ext = 1.778e-10 | `closure_2026_12_03/ARA3_action_search_all_gates/ara3_calibrate.out:4-5` (47d8fb2b1a) | "simple mu (form B law, unscreened)     canonical \|q_zz\| 0.2642  \|Q2\| 3.114e-26    5.99x Park  -> FAILS"; "alt       \|q_zz\| 0.2221  \|Q2\| 3.480e-26    6.69x Park  -> FAILS" |
| ARA3 criteria, the earlier exact-AQUAL row | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:7` | "simple mu = x/(1+x) (form B's law, unscreened)  must FAIL G1   (record E2: 2.44-5.19x Hees in AQUAL)" |
| f28, the one-argument pincer on mu_n (QUMOND integral, g_ext = 2.32e-10, SPARC with a0 and disc M/L profiled) | `hunt_2026/f28_one_argument_pincer.out` (38f77ce0ff) | "mu_1   : Q2/ceiling canonical 6.064, alt 6.598"; "mu_3 ... 1.244, alt 1.959"; "mu_4 ... 0.593, alt 1.096"; "the boundary is n_c = 4"; "[PASS] P1 (THE PINCER, and it can fail) no member of the mu_n family, n = 1..10, is both Cassini-safe and galaxy-tolerated" |
| f24, exact AQUAL for nu_RAR and mu_exp | `hunt_2026/f24_aqual_quadrupole_rar_kernel.out` (6f9b445e48) | "canonical framework kernel (RAR) eta = 2.479: AQUAL \|q_zz\| = 0.3398 ... 7.70x ceiling" |
| STANDING narrative | `STANDING.md:389` (146b8ca2b9) | "No one-argument static law mu(g/a_0) passes both (f28, on the mu_n family: the Cassini boundary is n = 4 and the galaxy data reject every n >= 3)" |
| Published literature row | `qwen_claude_field_theory/gates_2026/DHF2024_KEY_EQUATIONS.md` (b2910549b5) | Desmond, Hees & Famaey 2024: "8.7 sigma tension under fiducial assumptions" between the SPARC RAR and Cassini Q2 for the n family |

So Neon's pincer is the record's f28 pincer and DHF24's published tension. What is new in CQ2X1: the standing law's
Q2 at Neon's field (e = 2.03) against Hees 2014 in sigma; two independent AQUAL solvers on the standing law; Milgrom
2009 controls; Neon's mu_n and cutoff rows; and the SPARC side on the record's current grader (SPD1 `grade_set`,
footing a0 fixed) instead of f28's profiled descriptive MSE.

## 2. Solar-System monopole (planets) on the record

| row | origin | quoted |
|---|---|---|
| MGMI1, standing law unscreened | commit 8f856bf18f | "Solar System FAILS UNSCREENED for every eta (a - g_N = a0, 2557x / 3091x the Earth bound)" |
| STANDING liability 0 | `STANDING.md` | inner-planet delta A_R <= 3.66e-14 m/s^2 (quoted via FPP1 addendum line 44) |

Neon's Saturn -6322 mas/cy is the precession of this constant a0 tail; CQ2X1 recomputes it as a check.

## 3. Form B (adopted) is screened in the Solar System: its static limit at u ~ 2 is NOT AQUAL

| row | origin | quoted |
|---|---|---|
| RTS1 regime map | `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:201` (d11b5088a6) | "**Solar System** \| stiffness on: inside L*, the "Cassini hedgehog" [R27] screens the law \| PPN gamma = beta = 1; alpha1 = alpha2 = 0; the Sun's external-field quadrupole far below Park's line \| G1 PASSES, G3 PASSES, G9 PASSES" |
| RTS1 screening length | same file :59, :73 | "gamma_L = K L*^2 / 2,  L* = 25 pc as run; floor 21.7 pc (canonical) / 22.9 pc (alt)   the screening length" |
| PAPER70 (R27) | `qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex:98,102` (f639380e36) | "Static, $\gamma_L>0$: the Cassini hedgehog inside $L_\star$."; "the solar hedgehog to $7.1\times10^{-6}$ of $g_\star=GM/L_\star^2$" |
| G1 row of form B | `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:40` (27126ce5b1) | "**PASSES** \| max Q2 1.9e-34 s^-2, 3.6e-8 of Park's line at L* = 24 pc; second route: Richardson 1.60865e-34 against Route F 1.60875e-34 (canonical) ... moving Sun, Cassini at most 0.063 of the line"; the clean label is "UNDECIDED on one float-rounding check" (C6 check C2) |
| G2 beside it | same TABLE:41 | "form B predicts gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc): Newtonian, on both footings"; "Unscreened, the law fails G1 ... 5.99x Park ... 6.69x Park" |
| SSG1 (lone star) | RTS1 :244-252 | "The lone star is the exception: it recovers the law only beyond L*^2 / (2 r_M), about 6 kpc for the Sun." |
| Moving Sun | PAPER70 :304 (XF1) | "the Sun stays under every AC15/MS3 line" |
| Rule 6 / JDB1 | RTS1 :307 | the action alone at P9 exceeds the planetary ephemerides "by about 1e7 times the bounds. With rule 6, nothing reads outside." |

**Answer to "what does form B's static limit do at u ~ 2 in an external field":** u ~ 2 is r ~ r_M ~ 7-8 kAU
~ 0.04 pc, three orders inside L* = 25 pc (floor 21.7 / 22.9). There form B is **screened** (the Pi^6 stiffness; the
"Cassini hedgehog"), not AQUAL; its own Q2 is 1.9e-34 s^-2 (form B's G1 PASSES, record row above, two routes). The
AQUAL Q2 computed in CQ2X1 is the **unscreened** law's, i.e. the law read as a Solar-System theory without form B's
screen. The price of the screen is on the record: G2 wide binaries Newtonian (FAILS Arm A's band), and the screen
length is fitted.

## 4. Field conventions

- The Sun's external field (the Milky Way's field at the solar circle) on the record: g_ext = 1.778e-10 m/s^2
  (prereg primary, ARA3 G1 line), 2.078e-10 (prereg alt convention), 2.32e-10 (Gaia EDR3 total, DHF24 sec 3.3).
- The 11-12 owner rule "ACTUAL-FIELD reading" (`campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md`,
  1637c4424a) concerns the field **on the Milky Way** from the large-scale structure (e_N = 0.000160 / 0.000110).
  It does not set the field **on the Sun**, which is the Milky Way's own acceleration at R0. The ARA3 G1 field
  1.778e-10 is used as the primary, read as the actual (total) field, which is the AQUAL boundary condition
  (grad Phi -> -g_ext). Neon's e_tot = 2.03 (1.900e-10 at canonical a0) is run as information.

## 5. Cassini bound (citation verified 2026-12-07, arXiv:1402.6950v2 read)

Hees, Folkner, Jacobson & Park 2014, PRD 89, 102002, Eq. 12 and abstract: "Q_2=(3 ± 3) × 10^-27 s^-2", a **1-sigma**
uncertainty (Sec. V: "The value Q2=q=0 is included in the 1-σ confidence interval"); 9 yr of Cassini range data
with DE430. The paper's own Table 1 "All data" row reads (-0.3 +- 0.3)e-26, the opposite sign: both readings printed.
Hees+2016 (MNRAS 455, 449) was NOT verified (the arXiv id tried was a different paper); not used. Milgrom 2009
(arXiv:0906.4817v2, read) is AQUAL (his Eq. 2), Table 1 gives exact AQUAL -q in parentheses, and his Eq. 26 gives the
large-eta limit q = -eta^(-7/2)/30 for the limiting mu_inf; he gives **no closed deep-MOND (eta << 1) formula**, only
that |q| decreases as eta -> 0 and vanishes at eta = 0.
