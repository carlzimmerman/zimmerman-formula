# WID1: where the one-stiffness lanes die, and how solid the inputs at that point are

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Read-only audit of the record. No fit, no run, no download, nothing graded. Lines marked [arith] are arithmetic on
record values, not graded. The cold component is cold dark energy, a gravitating field component. Footings never
pooled. Path prefixes: `RB/` rebuild_2026_10_22, `F52/` fable52_push, `Cmmdd/` closure_2026_mm_dd. `f:n` = line n.
Glossary: mu (per Mpc, physical) is the cold term's stiffness, its Jeans wavenumber (C1128/FLH1.../RESULT.md:142-143);
k_c is a comoving Jeans wavenumber, k_c = mu/(1+z); c_s is the cold part's sound speed; "split law" is the action's
own linear growth law, where the cold carrier holds the share m/(k^2+m) of a mode and the gravitating charge keeps
growing (C1210/CTS1_clock_time_stiffness_regrade/VERDICT.md:24-30); "single-fluid" is the older factor 1-(k/ak_J)^2.

## 1. The death point in one statement

Every lane needs one stiffness rule that makes the cold part dust-like on comoving scales of about 0.1-1 Mpc in the
z 2-3 intergalactic medium (and, by extension, earlier), yet leaves at most 0.1-0.35 of the law's phantom mass inside
galaxy wells; the variables a lane can key on (cold density, baryon density, clock time) take overlapping values at
the two sites, and the one that separates them (the clock's expansion) makes the equations ill-posed. The single most
cited number at that point is the forest row, mu >= 17.0 per Mpc at z 2 (c_s <= 13 km/s).

| # | requirement | number | epoch / site | source | closes |
|---|---|---|---|---|---|
| Q1 | BBN stiff phase <= 0.067 of radiation | mu >= 8.89e6 (constant mu) | T 0.1 MeV, z 4.26e8 | C1106/KD1_unpinned_kq_dust/RESULT.md:35-37,45; FROZEN_CRITERIA.md:65 | constant mu (FLH1 M1, KD1, MK1) |
| Q2 | cold by z 3400 (w <= 0.01) | mu >= 198.25 | z 3400 | KD1 RESULT.md:45; F52/MK1_one_dust_constant/RESULT.md:50 | constant mu |
| Q3 | CMB-lensing Jeans line | 2.51e4, corrected 631 (constant mu) | z 0-1100 (not split by epoch) | MK1 RESULT.md:51; C1107/GL1_limber_kernel_reread/RESULT.md:28 | MK1 binding pair (with Q8) |
| Q4 | seeds: cold on minihalo scales | >= 5.6e3-1.8e6 | horizon entry | C1120/SLR1_second_law_requirements/REQUIREMENTS.md:28 | not used by the 12-10 lanes |
| Q5 | forest (R13) | c_s <= 6-13 km/s at z 2-3; mu >= 17.0 at z 2 (26.2 at z 3; 36.9 / 56.8 at 6 km/s); k_c >= 5.67-14.2 [arith] | IGM, z 2-3 | C1120/.../census_A.md:25; C1128/FLH1_field_law_cold_part_not_gathering/FROZEN_CRITERIA.md:52; FLH1 RESULT.md:110 | FLH1 M1, OSP1 (via H), OSP2, X22, X57 M2-M4, KR1, TKS1 floor, CTS1 history |
| Q6 | late clustering, OSP1's L | cold clusters on comoving k = 1 per Mpc for z < 2 (c_s 42.6-73.8 km/s) | z 0-2 | C1210/OSP1_one_stiffness_barotrope_class/FROZEN_CRITERIA.md:29-30; RESULT.md:72-74 | OSP1 static loophole |
| Q7 | late power (R34 / R7) | T^2(1 h/Mpc, z 0) >= 0.835; c_s today <~ 270-330 km/s | z 0, KiDS shear | RB/COLD_SECTOR_SPEC_2026-10-24.md:33; census_A.md:46 | heated families; beside OSP1 T3 |
| Q8 | KiDS host lensing | <= 1.00 / 0.765 (capped host); <= 0.3149 (uncapped, SV5); <= 0.063 (AeST, EW2) | z 0.1-0.5, 1 kpc-3 Mpc | MK1 RESULT.md:55,63-75; C1210/CTS1.../TRACE.md:47,57-60; C1107/EW2_aest_nonlinear/README.md:34-35 | OSP2, CTS1 window, MK1, C56 |
| Q9 | SPARC (galaxy law kept) | mu <= 7.08 / 5.62; cold <= 0.345 / 0.215 of demand; <= 0.196 / 0.027 of fair share | z 0, discs | MK1 RESULT.md:54; C1123/DEC1_decouple_phantom_from_charge/RESULT.md:46-50; RB/X22_cosmic_dust_window/README.md:46 | FLH1 M0, X22, X57 M1, OSP1 (eta 0.1) |
| Q10 | the law itself | the law holds on a held region iff mu_K = 0 there | held zones | C1210/FPC1_first_principles_chain/FPC1_FS.lean:305; FPC1_A11.lean:336 | the seam; TKS1/FLK1/EGR1, DJN1 |
| Q11 | formation, OSP1's F | dust-like at assembly, X M_b inside R3 | assembly | OSP1 FROZEN_CRITERIA.md:31; RESULT.md:79-91 | OSP1 T4, loophole |
| Q12 | clusters | law alone short +0.4675 / +0.4345 dex; X-COP: no mu in 1e-3-1e4 passes | X-COP, z ~0 | FLH1 RESULT.md:113; MK1 RESULT.md:32-33,52 | heated families, MK1, CTS1 (X-COP unchanged) |
| Q13 | web amplitude / law off on the linear web | mu >= 10, corrected 0.63 / 1.0; F_web <= 0.00798 / 0.00720 (corrected) | z 0-3 | census_A.md:22,117; C1107/GL3_kernel_reread_web/RESULT.md:50,56 | C56 (EW2) |

## 2. Provenance of each requirement

| # | raw data vs own prediction, or imported? | own rules used | slack in the record | red-teamed? |
|---|---|---|---|---|
| Q1 | own homogeneous FRW solution of the quadratic term vs a declared Delta N_eff <= 0.5 line (KD1 FROZEN:65); not a BBN likelihood (KD1 RESULT.md:3-11) | quadratic cold term, constant mu, single fluid | >= 2.30e6 if stiff energy equals all radiation (SLR1 REQ:17) | CP02 forward note: conditional on frozen temperature and history (KD1:3-11). Specific to constant mu (section 5) |
| Q2 | own background equation of state, no likelihood (MK1 RESULT.md:50) | quadratic term | none stated | no |
| Q3 | CLASS + raw PR4 bandpowers, but single-fluid growth; kernel wrong before 11-07 | quadratic, single fluid | 2.51e4 -> 631 after kernel fix (GL1 :28) | yes: GL1/GL2 kernel; MK1/KD1 notes: not transferable to the split law, no replacement likelihood (MK1 RESULT.md:3-11) |
| Q5 | **imported**: a linear 3-D matter-power proxy, no flux, no spectrum (X22 ASSUMPTION_LEDGER.md:49); cut family = a warm-relic fitting formula labelled "LCDM-calibrated" (ledger :21); reference = PM matter power vs LCDM, "LCDM-PROCESSED" (ledger :20); flat LCDM background in the ODE (X22 FROZEN_CRITERIA.md:76) | single fluid (CTS1 TRACE.md:92); law off at linear order on FRW (ledger :13) | pairing 6-13 km/s, z 2-3 gives 17.0-56.8 (FLH1 RESULT.md:110); lambda_hm form ~30 (:171-172). The 6 and 13 km/s are one trajectory (p = 3, c_s ~ a^2.5) at z 3 and z 2, read UNDECIDED, not a fitted cap (X22 README.md:79) | yes, but not this row: section 2b |
| Q6 | none: a scenario "printed apart" (OSP1 FROZEN:29-30) | single fluid implied | none | no |
| Q7 | raw KiDS-1000 xi+- scored against a framework S0 box; T^2 edge read off a sampled single-fluid family; c_s line = survivors' range, not a limit (CTS1 TRACE.md:62-79) | single fluid | 0.81-0.835 gap unresolved (TRACE :68-70) | CTS1: split law gives T^2 0.94-0.97 at the host bound (VERDICT.md:36-39); the S0 reference file is not on disk (TRACE :79-82) |
| Q8 | capped: raw KiDS-1000 isolated lenses, own static equation, cap 59.5 M_b; uncapped: published RAR bins (Brouwer et al. 2021), point masses, retained 0.76 x 5.56 M_b (TRACE :30-47) | quadratic static term; rule 5 cap | factor 16 between the three numbers | MK1 calls its row "a degeneracy between share and mu_K, not a measurement" (RESULT.md:72-75) |
| Q9 | raw SPARC on the law (DEC1 shape line, 0.10 dex); the fair-share line rests on a stellar M/L window, not the RAR rms (X22 README.md:55-56,135; RB/X6_dust_coupling/README.md:128-130) | the law, rule 5 | 0.345 / 0.215 (DEC1) vs OSP1's eta 0.1 | partly (X6) |
| Q10 | theorem (Lean), scope: uniform-rate held clock, cold term f(Q) (RDR1 THE_CHAIN_FOR_PHYSICISTS.md:348-350) | action (A) | none | no |
| Q11 | lane assumption; support: X22 capture 0.76 (single-fluid T^2, README.md:61); RRG1's NFW reference "N-body calibrated", "LCDM-like" (C1121/RRG1_rearrangement_budget/RESULT.md:90-91); FLH1 A1 own-field test shells, post hoc (FLH1 RESULT.md:39-42) | law put in by hand | none | partly, post hoc |
| Q12 | X-COP hydrostatic masses, own static equation | rule 5 | none | many lanes; G11a FAILS |
| Q13 | raw PR4 amplitude; kernel corrected | single fluid | 10 -> 0.63 / 1.0 | GL3; FLH1, OSP2 still quote 10 (section 7) |

**2b. The earlier forest red team.** (i) The forest is "out of every verdict" for the framework's own models:
P1D4 and RF5 NOT DIAGNOSTIC, and plain early dust gives 424.0/327 on raw P1D (RB/REQUIREMENTS_2026-11-01/
FOREST_KILL_AUDIT.md:19); census_A carries that note on R13 itself (census_A.md:25). (ii) Matter against flux: for
rule 5's redistribution the matter-level Delta chi^2 was 4720 / 4120 and the flux level 4.71 / 2.58 (FRZ3), or 5035 /
4377 against 363 / 425 (FRZ3R reading T); flux/matter 0.001 to 0.10, with the two builds 77-165 x apart on two
PROVISIONAL inputs, saturation being the softening step (C1112/FRZ3R_blind_flux_forest_regrade/RESULT.md:5-16,22-30).
(iii) The standing specification lists the forest as "not a gate" at flux level (C1205/RTS1_relativistic_theory_
specification/FORM_B_RELATIVISTIC_THEORY.md:212). **The 13 km/s line (dated 10-24) includes none of this**: it was
never re-derived at flux level or with the split law (CTS1 VERDICT.md:57, :75-76; OSP1 RESULT.md:32-33 uses it "as
the record states it").

## 3. How each lane died

| group | lane | failing step | forced by |
|---|---|---|---|
| A one constant stiffness | FLH1 M1 | caps 2.80-21.46 vs BBN +6.50 dex, forest +0.78 dex (FLH1 RESULT.md:17,117-120) | Q1, Q5, Q9 |
| A | KD1 | galaxies need mu <= 0.1-79; BBN 8.9e6 (KD1 RESULT.md:78-80) | Q1, Q9 |
| A | MK1 | Jeans line vs KiDS, x2.5e4; X-COP empty (MK1 RESULT.md:27-33) | Q3, Q8, Q12 |
| A | QX3 iter2 | mu_min 631 (corrected) > 79.4 (GL1 RESULT.md:24) | Q3, Q9 |
| A | EW2 / census C56 (AeST) | web mu >= 10 vs KiDS <= 0.063 (EW2 README.md:35); corrected gap x10-16 (GL3 :56) | Q13, Q8 |
| A | H2_aest_clusters | ramp then oscillation, "CANNOT" (census_A.md:117) | Q12 |
| A | CPF1 (b2), MBS1 law-on | the same quadratic at galaxy-side mu (FLH1 RESULT.md:97-98) | Q5, Q1 |
| B own-density barotropes | QX3 iter3 | 35 / 2501 pass galaxy + forest, all fail growth (README.md:12-17); one passes on the fixed kernel (GL1 :25) | Q3 (then Q1, Q2 via KR1) |
| B | KR1 | the dust in a galaxy feels the mass at its own density; forest line M >= 53 forces capture; GL1's member: BBN log X 47.3 (C1108/KR1_running_k_mass/RESULT.md:24-28,102,108-120) | Q5, Q3, Q1 |
| B | DF2 / DF3 (C16) | Gamma 5/3 collapses, Gamma <= 1 no equilibrium (census_A.md:77) | Q9 |
| B | X22 Jeans ~ a^p, p <= 0.5 | forest FAIL at every p <= 2 (X22 README.md:72-79) | Q5 |
| B | OSP1 | cap-saturating member gathers from v 80 (OSP1 RESULT.md:9-14,40-46) | Q5 + H, Q11, Q6 |
| C local / environment keys | OSP2 | forest and KiDS wells share rho_b and n (OSP2 RESULT.md:9-15) | Q5, Q8 |
| C | X22 step 3C | rho_b, x, env do not separate; rho_b key fails forest (X22 README.md:84-101) | Q5 |
| C | AKD1, REL1, depth, host properties (A.C43-46), PIK1/PIK2/CP02 | closed keys (SLR1 REQ:54-62) | Q9, Q8 (not traced per lane) |
| C | CKC1 / TDK1 | switch costs 5.7-242 x infall energy; tidal key +3.92 dex (C1128/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:38) | Q10 (energy) |
| D time-only, heating | SV5 | hosts need lambda_J >= 20 Mpc at z <= 0.5 vs lensing (README.md:29-33); lensing half STALE (CTS1 VERDICT.md:31-35) | Q8, Q3 (stale) |
| D | X23 late heating | KT terciles Z -17 to -36 (census_A.md:78) | Q12 |
| D | X26 / X30 / X24b | OUTER points fail (census_A.md:79) | Q12 |
| D | QX12, QX13, SE1 / EN1 | all-or-nothing retention; clusters under; adiabat order reverses (census_A.md:80-82) | Q12, Q9 |
| D | QX27 | lambda_J(z 3) 490-1020 Mpc vs 0.65 (census_A.md:83) | Q5, Q3 |
| D | QX7 / CE2 late-switched | clusters, kernel-free (GL1 RESULT.md:41-45) | Q12 |
| D | DJN1 A1 | clock-time stiffness = time-only switch; cited closure withdrawn (C1210/DJN1_dynamic_join/JOIN_VERDICT.md:46-49) | none left |
| D | CTS1 | not dead: window [0.912, 1.00] / [0.759, 0.765] on the capped host only; history must fall from >= 17 at z 2 (VERDICT.md:14-15,52-57) | Q5, Q8, Q12 |
| D | SHL1 | dwarfs fold, massive galaxies lag 0.15-0.31 dex at lensing radii (C1210/SHL1_shell_switch_relaxation/VERDICT.md:41-51,64-70) | Q10 dynamics; start at the forest-floor stiffness |
| E expansion keys (health) | TK1, CFG944 Theorem G | ghost or not off on the linear universe (X22 README.md:23-25) | Q13 |
| E | TKS1 | short-wave growth 915-1.36e5 e-folds per Gyr; m_2 set by the forest floor (C1210/TKS1_theta_keyed_stiffness/VERDICT.md:33-59) | Q10 + Q5 (sets size only) |
| E | FLK1 | any key softer on the mean than at rest has an elliptic band every held zone crosses (C1210/FLK1_flat_expansion_keys/VERDICT.md:19-29,80-84) | Q10 (structural) |
| E | EGR1 | law-keyed regulator elliptic again on a moving background; NOT EVALUABLE (C1210/EGR1_expansion_gradient_regulator/VERDICT.md:14-15,56-70) | Q10 (structural) |
| E | AEK1 | frame folds; acceleration key gives negative inertia (JCL1 :30,45-62) | Q10 |
| F gravity-only keep-out | X22 frozen cut, X57 M1 | capture 0.76 / 0.541 vs f_max 0.196 / 0.027 (X22 README.md:9-12; RB/X57_exclusion_mechanism/README.md:19) | Q5 + Q9 |
| F | X6 C1b, MBS1 D4, HY1, DEC1 D-a, FLH1 M0, SLR2a K1, census C38 | gathered dust fails SPARC shape (DEC1 RESULT.md:16,46-50; FLH1 RESULT.md:81-86) | Q9, Q11 |
| G non-gravitational exclusion | X57 M2, M3, M4 | forest allows beta <= 0.036-0.064 vs >= 1.035; phantom push stops cold growth; wave length (X57 README.md:20-22) | Q5 |
| G | X57 M6; H1_aest_F | NOT DECIDABLE / R4b; growth-mode ghost (X57 :23; FLH1 INVENTORY.md:40) | Q12, health |
| H rule-6 bookkeeping | FLH1 C_u (L4), X6 X-D6, DEC1 D-b/D-c, DEC1 wall 1, KRR1, OUT1, TCM1, SMF1, MSE1, DJN1 | law has no source / supply 59.5 vs demand / no outlet / cones / streams; join closed as keep-out (JCL1 :29-40; FLH1 RESULT.md:61-67; JOIN_VERDICT.md:11-22) | Q10, W2 amount (SLR1 REQ:18) |

Counts by group (lanes, a row with several named lanes counted per name): A 8, B 5, C 8, D 11, E 5, F 8, G 5, H 10;
60 in all. The forest row Q5 is a forcing input in about 19 of them (FLH1 M1, OSP1, OSP2, X22 x3, X57 M2-M4, KR1,
QX27, TKS1, CTS1, CPF1/MBS1, F-group's X22/X57 M1); the galaxy rows Q8/Q9 in about 30; clusters Q12 in about 10; the
seam Q10 alone in 15 (groups E and H) [count from this table].

## 4. The shared assumptions

| assumption | who takes it | status | file |
|---|---|---|---|
| S1 the forest requires the cold part itself to cluster to k_c ~ 5.7-14 per Mpc at z 2-3 | A, B, C, G, TKS1, CTS1 | **imported** (LCDM-calibrated warm-relic cut, LCDM-processed reference) and **single-fluid**; never at flux level; the split law lets the charge grow above the Jeans scale | X22 ledger :20-22,49; CTS1 TRACE.md:92; VERDICT.md:24-30 |
| S2 the law is off on the mean at every scale the forest sees | X22, OSP1, OSP2 | own terms at linear order only (Q6 D0); the flux forest lanes put the law's layout in at z 2-4 | X22 ledger :13; SLR1 REQ:31; FRZ3R RESULT.md:5-16 |
| S3 H: the forest's comoving Jeans scale holds back to z 1100 | OSP1 (closes T1) | **never tested**: a lane extension; galaxy trapping densities 117-2395 n_2 are the mean at z ~14-39 [arith] | OSP1 FROZEN:26-28; RDR1 :388 |
| S4 a galaxy's cold part fell in and must be removed (F), versus never having fallen in | OSP1 T4, SHL1 start, CTS1 test 1, X22, FLH1 M0 | partly own terms (FLH1 A1, post hoc, test shells, radial orbits); otherwise single-fluid capture and an N-body NFW layout ("LCDM-like") | FLH1 RESULT.md:39-42,169; RRG1 RESULT.md:90-91 |
| S5 the stiffness is a function of local variables only | B, C, E | definitional for the classes; nonlocal/history keys only partly graded (entropy keys, FA3 kernels) | JOIN_VERDICT.md:60; SLR1 REQ:61 |
| S6 one fluid, one stiffness, quadratic term | A (and the conversion c_s -> mu in Q5) | definitional; the c_s -> mu translation is the single-fluid Jeans relation | FLH1 FROZEN:52; CTS1 TRACE.md:92 |
| S7 the cold part must cluster on k = 1 per Mpc late (L) and c_s today <= 270-330 | OSP1 loophole, X26 family | single-fluid; sampled-family edge; S0 reference absent | OSP1 FROZEN:29-30; CTS1 TRACE.md:62-82 |
| S8 KiDS host bound | OSP2, CTS1, MK1, EW2 | raw data on own static equation, but three host models give 0.063-1.00 | TRACE.md:10-60 |
| S9 galaxy-side tolerance eta | OSP1 (0.1), X22 (Upsilon window) | raw SPARC on own law (DEC1: 0.345 / 0.215); OSP1's 0.1 is stricter; X22's line rests on a stellar M/L prior | DEC1 RESULT.md:49; X22 README.md:55-56 |

## 5. Relaxation table [arith on record values, not graded]

Per requirement alone, for the nearest studied member:
- Q1 BBN: binds only constant mu. Removing it leaves constant mu dead on Q2 against the largest cell cap (+0.97 dex)
  and Q5 (+0.78 / +0.89 dex) (FLH1 RESULT.md:117-120).
- Q5 forest: constant mu still dies on Q1. For OSP2 the forest bound would have to fall from 17.0 to <= 1.00 / 0.765
  at the shared densities (1.23-1.35 dex). For the constant-k_c family, see below (about 0.9-1.3 dex).
- Q8 KiDS: moving between host models opens (capped) or empties (uncapped) CTS1's window (VERDICT.md:14-15);
  OSP2 stays closed through the forest/SPARC pair (OSP2 RESULT.md:38).
- Q6 L alone: the loophole is still closed by F for v >= 80 (OSP1 RESULT.md:13-14); L and F must both go, and then
  the needed c_s 318-398 km/s today sits at or above Q7's 270-330 edge (OSP1 RESULT.md:64-66,75-77).
- Q9 eta: moving OSP1's 0.1 to DEC1's 0.345 moves v_crit from 68 to about 80 km/s canonical (OSP1 RESULT.md:42).

**Constant comoving Jeans wavenumber k_c (mu = k_c(1+z), OSP1's H member).** Scalings used: c_s(z) =
42.6 km/s x sqrt(1+z) / k_c (OSP1 RESULT.md:72 with FROZEN:26,29-30); w = 0.75 c_s^2/c^2 for c_s ~ n^(1/6); OSP1 T1
cells with M_c/M_ph(s v, s c0) = s^2 M_c/M_ph(v, c0), s = 5.67/k_c (exact for the profile, broken only by r_in = 1 kpc
and the z 1100 cap); T4 ratio x s; BBN crude: once c_s reaches c (1+z = 4.96e7 k_c^2) the part is taken as stiff,
cold/radiation = 3400/(1+z). Canonical, eta 0.1, edge n_2.

| k_c per Mpc | Q1 BBN | Q2 z 3400 | Q5 forest (>= 5.67, tightest 14.2) | Q6 L (>= 1) | Q7 c_s0 (42.6/k_c) | Q9 v_crit (T1) | Q11 F at v 300 (ratio) | Q8 KiDS capped (mu(z 0.3) <= 1.00) |
|---|---|---|---|---|---|---|---|---|
| 0.3 | FAIL (6.9 vs 0.067) | pass | FAIL | FAIL | 142, pass | ~550 | 2.6, pass | pass |
| 0.7 | edge (pass above 0.65) | pass | FAIL (x8-20) | FAIL (x1.4) | 61, pass | ~300 | 1.10, pass | pass (0.91) |
| 1 | pass (5e-3) | pass | FAIL | edge | 43, pass | ~235 | 0.77, FAIL | FAIL (1.3) |
| 3 | pass | pass | FAIL | pass | 14, pass | ~107 | 0.26, FAIL | FAIL |
| 5.67 | pass | pass | pass (loosest only) | pass | 7.5 | 68 (record T2) | 0.136 (record) | FAIL |
| 10 | pass | pass | pass except 6 km/s at z 3 | pass | 4.3 | ~45 | 0.08 | FAIL |
| 30 | pass | pass | pass | pass | 1.4 | ~20 | 0.03 | FAIL |

- Q3 and Q13 are not graded for this member anywhere on the record (the 631 line is for constant mu). The record's
  only single-fluid point of this family is X22's frozen-comoving row (c_s 190 km/s today, k_c ~0.22 [arith]):
  forest FAIL, T^2(1 h/Mpc) 0.000, sigma8 ratio 0.568 (X22 README.md:76).
- Reading: no k_c passes Q5 and Q9 together; galaxies to 300 km/s and F need k_c <~ 0.7-0.8, the forest needs
  >= 5.67-14.2. With the forest moved by ~0.9-1.3 dex (c_s at z 2 up to ~105 km/s), k_c ~0.7 would meet every other
  row here except L, which it misses by x1.4 and which is single-fluid; it would gather in clusters (v 1000 km/s),
  which Q12 wants. This is a statement about which row decides, not a pass.
- What OSP1 concluded: BAROTROPIC CLASS CLOSED conditional on H and F, v_crit 57-97 km/s (RESULT.md:9-14,53-57).
  Its loophole (stiff on [n_0, n_2], c_s ~320-400 km/s) is "closed by L or by F" (:13-14,72-74): L is a scenario
  printed apart, F an assumption on formation (FROZEN:29-31); neither is a data row. The loophole needs both relaxed.

## 6. Shortlist (weakest by the evidence, ranked)

1. **The forest row Q5 as a bound on the cold part's own stiffness.** Weak: linear matter proxy, LCDM-calibrated cut
   and LCDM-processed reference (X22 ledger :20-22,49); single-fluid twice (CTS1 TRACE.md:92); 6-13 km/s are one
   UNDECIDED trajectory (X22 README.md:79); the record's own audits: not diagnostic for its own models, flux response
   0.001-0.1 of matter level (FOREST_KILL_AUDIT.md:19; FRZ3R RESULT.md:5-16). Reopens: OSP1 (via H), OSP2, X22's
   window, X57 M2-M4, KR1's forest step; about 8 lanes, with constant mu still dead on BBN. Test on disk: rerun X22's
   grower with the split factor in the cold row (RB/X22_cosmic_dust_window/x22_cosmic_dust_window.py:486-496) for
   k_c = 0.3-5.67, then the flux-level DESI DR1 P1D grade with FRZ3R's pipeline
   (C1112/FRZ3R_blind_flux_forest_regrade/frz3r_core.py, frz3r_grade.py; data `_external_data/desi_dr1_p1d_qmle/raw/`
   is on disk), carrying FRZ3R's lambda_P bracket. A forest that excludes k_c ~0.7 at flux level would make the row
   solid. Hand estimate [arith, EdS, k >> k_c, not graded]: with f_b = 1/6.41 the split law's growth exponent is
   about 0.61 instead of 1, so a member stiff since early times still loses most small-scale power; the test may
   well hold the row.
2. **L and the late-power edge (Q6, Q7).** Weak: L is a scenario; Q7 is single-fluid, a sampled-family edge whose S0
   reference is absent; the split law passes late power at the host bound (CTS1 VERDICT.md:36-39; TRACE.md:62-82).
   Reopens: OSP1's static loophole (only if F also goes) and the k_c ~0.7-1 edge; 1-2 lanes. Test: CTS1's harness
   (C1210/CTS1_clock_time_stiffness_regrade/cts1_grade.py, cts1_a1.py, split law, corrected kernel) on the loophole
   history (OSP1 RESULT.md:64-69) and on k_c = 0.7, 1: T^2(1 h/Mpc, z 0) against 0.835 and lensing Delta chi^2.
3. **The KiDS host line Q8.** Weak: three record values 0.063 / 0.3149 / 1.00, from three host models; the capped one
   is a declared share-stiffness degeneracy (MK1 RESULT.md:72-75; CTS1 TRACE.md:49-60). Reopens or closes CTS1's
   window; touches OSP2 only beside. Test: run MK1's raw KiDS grader (F52/MK1_one_dust_constant/mk1_kids.py,
   mk1_lib.py) on SV5/QX10's retained-mass end state (C1106/QX10_window_hardening/iter_2_capture_dynamics/) so both
   host models face one product.
4. **H (S3).** Weak: a lane extension; nothing on record tests dust-like clustering at k ~5-14 per Mpc at z ~14-39,
   where galaxy trapping densities are the mean. Reopens OSP1 for barotropes stiff only in a density band (never
   graded; QX3 iter3 graded power laws only, README.md:6-8). Test: a band member through KD1 B1a/B1b (KR1's machinery,
   C1108/KR1_running_k_mass/kr1.py), GL1's corrected kernel (C1107/GL1_limber_kernel_reread/gl1.py) and X22's
   forest class. Likely to fail on growth into z 2-3, by the hand estimate in item 1.
5. **The CMB-lensing Jeans line Q3.** Weak: single-fluid, no replacement likelihood (MK1 RESULT.md:3-11). Reopens
   nothing alone (constant mu dies on BBN). Test: GL1's gl1.py with the split factor at mu = 79-631.

Inputs found solid: Q1 and Q2 for constant mu (own background equations); Q10 (theorem); Q9's DEC1 shape line (raw
SPARC on the law); Q12 (X-COP empty at every mu); the structural deaths of groups E and H do not depend on any number.

## 7. Limits and disagreements

Not read beyond the record's own summaries: AEK1, OUT1, TCM1, CKC1, KRR1, MSE1, SMF1 (JCL1 only); X23, X26, X30,
QX12, QX13, SE1, EN1, QX27, DF2/DF3 (census_A rows only); census_B; CP02's folder; X29's code; L319 and L346 sources;
QX3 iter3's forest gate G4'; HYF1, EFD1, FRZ6, FWN2; any .out file. The BBN 0.067 line is declared in KD1, not traced
to a likelihood. Q4's epoch was not traced. The v_crit column uses a scaling, not OSP1's solver.

Disagreements in the record:
- Web line: census_A C56 / EW2 mu >= 10 (census_A.md:117) against 0.63 / 1.0 on the corrected kernel (GL3 :56); FLH1
  RESULT.md:37,111 and OSP2 RESULT.md:24 still carry 10.
- Time-only switches: SLR1 REQ:56 and census_A R11 (:23) closed them; stale on the standing kernel (GL3 :45; CTS1
  VERDICT.md:31-35,62-63).
- CMB-lensing line: 2.51e4 (KD1, MK1 row 2) against 631 (GL1 :28); MK1's own notice says neither transfers.
- KiDS host: 1.00 / 0.765 vs 0.3149 vs 0.063 (CTS1 TRACE.md:57-60).
- The forest: used as a gate by FLH1, OSP1, OSP2, TKS1, CTS1, but "not diagnostic" (FOREST_KILL_AUDIT.md:19;
  census_A.md:25) and "not a gate" (RTS1 :212).
- FLH1 calls 13 km/s at z 2 "the loosest pairing" (FROZEN:52); in X22 the 13 and 6 km/s are the same trajectory's
  z 2 and z 3 values (README.md:79), so pairing 13 with z 3 is looser than the trajectory itself.
- KR1 reads GL1's constant-mu line 631 as a stiffness at z 3 (RESULT.md:37); GL1 states it for a constant mu.
- JOIN_VERDICT first said no untested entry was left; its addendum withdraws that (RDR1 :534-535).

## 8. Lead's check (2026-12-10)

Nine citations re-read line by line and found as cited: X22 ASSUMPTION_LEDGER.md:20-22,49 (warm-relic cut
"LCDM-calibrated", reference "LCDM-PROCESSED", "linear proxy on 3D power"); X22 README.md:76-79 (the p = 3 row,
5.94 / 12.2 km/s, UNDECIDED); CTS1 TRACE.md:92 (the source chain of 17.02 per Mpc); CTS1 VERDICT.md:24-30,36-39 (the
split law; late power 0.94 to 0.97); FOREST_KILL_AUDIT.md:19; RTS1's specification :212; OSP1 RESULT.md:13-14,72-77.
The DESI DR1 P1D archive and FRZ3R's scripts are on disk. Not checked by a second route: the group counts, the
relaxation table of section 5 and the hand estimate in section 6 item 1. Independent arithmetic by the lead agrees
on one point: for mu = k_c (1 + z) the constant-mu BBN line scales to a stiff fraction far below 0.067 at
k_c = 1 per Mpc [arith, not graded]. Nothing here is a pass; the forest row is awaiting re-grade on the action's own
growth law, and the hand estimate says it may well hold.
