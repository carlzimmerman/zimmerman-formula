# PNF1 part FCN1 — does the full-chain note say what the Lean says?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `closure_2026_12_11/PNF1_published_note_fidelity/FROZEN_CRITERIA.md` (method, verdict words, controls).

## Input

| file (repository-relative) | SHA-256 |
|---|---|
| `closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_full_chain_note_2026.tex` | `5c95b9af665368005fd99a70bcb49a8d7f4b40a6a427dbee9766d3b0a7cf2113` |
| `closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_facts_macros.tex` | `33e367fab235568f273fab8a8f2318e18cc5258aa554641788923e632f9249e4` |

- The `.tex` is the committed kit file (commit 6d06b8e8eb; no working-tree change). Every `\fact{...}` was expanded from
  the macro file (facts read at the kit's pin af8bf7031e).
- Lean compared at the pin af8bf7031e. `git diff af8bf7031e HEAD` is empty for
  `closure_2026_12_10/FPC1_first_principles_chain/`, `closure_2026_12_10/DJN1_dynamic_join/`,
  `fable_independent_2026/lean_2026/DRV1/Spine.lean`, `BHS1/Reduced.lean`, `BHS1/Covariant.lean`: the statements read
  in the working tree are the statements at the pin. BHS1 A4/A5 were also read with `git show af8bf7031e:...`.
- Later lanes read: NVA1 (`VERDICT.md`, `NVA1_A1.md`, `NVA1_C.md`, `NVA1_D.md`), FEQ1 `VERDICT.md`, GCW1
  `TRUSTED_BASE.md` (through NVA1 D's premise-field list).

Abbreviations for files: FULL = `FPC1_FULL.lean`, FS = `FPC1_FS.lean`, A*n* = `FPC1_A`*n*`.lean`, FPC1 = `FPC1.lean`,
CLOSED = `FPC1_CLOSED.lean`, BH = `FPC1_BH.lean`, all in `closure_2026_12_10/FPC1_first_principles_chain/`.

## Table of entries

Confidence is given for every STRONGER IN PROSE entry (high / medium / low).

| # | line | claim (note's words, short) | Lean declaration(s), file:line | Lean statement in brief | verdict | gap or note | NVA1 |
|---|---|---|---|---|---|---|---|
| 1 | 12, 25 | title: "A Machine-Checked Conditional Chain for a Dark-Energy-Scaled Acceleration Law ... One-Stiffness Problem It Leaves Open" | `FPC1Full.full_chain` FULL:273; `full_chain_nonvacuous` FULL:429; `seam_holds` FULL:212 | F : FullPremises (73 fields) ⊢ 6 conjuncts; non-vacuous on each footing with matter; seam at mu_c | FAITHFUL | "conditional" stated in title | full_chain WITNESSED |
| 2 | 33-35 | abstract: "one Lean theorem, full_chain ... from 73 listed premises 6 conclusions follow, from the expanding background with matter to the law, the Jeans relation and the seam" | `full_chain` FULL:273; `FullPremises` FULL:45 | 64 top-level + 9 nested fields (#print, `fpc1_full_premises.out`); conclusion BackgroundHolds ∧ ClockFRWHolds ∧ StaticAll ∧ (∀E0, SeamHolds) ∧ JeansHolds ∧ ScopeHolds (6) | FAITHFUL | counts match the structure | WITNESSED |
| 3 | 35-37 | abstract: rule 6 written into the static action by definition, rule 5 the hypothesis of one conjunct, three reductions cited, the law in spherical symmetry | `Aof` A9:525 (mu_K := 0); `P15CountedOnce` hypothesis in `T8Static` FS; `L3_law` A5:248 | as said | FAITHFUL | | — |
| 4 | 38-40 | abstract: background needs positive stiffness, law needs zero stiffness, on a held clock one constant cannot do both | `seam_holds` FULL:212 → `one_stiffness_seam` FS:305; `μc_pos` field | given mu_c > 0 (premise): held-clock density non-zero in every shell; carrier mu_K = 0 | FAITHFUL | "needs a positive stiffness" is the premise `μc_pos` (stated as premise in Sec. 2, line 135) | — |
| 5 | 47-49 | box: given the 73 premises of FullPremises, 6 conclusions follow; axioms only propext, Classical.choice, Quot.sound; 0 sorryAx over 30 declarations | `full_chain`; `fpc1_full_axioms.out` | 30 declarations, all on the three standard axioms, 0 sorryAx lines | FAITHFUL | | WITNESSED |
| 6 | 62 | box, proved in Lean: "the background on a time interval from Einstein's equation with the clock's stiff remainder dropped" | `background_holds` FULL:126 → `FPC1A13.T8_background_on` A13:373; premise `FullPremises.efe` FULL:85 | efe: ELV1 Gup = 8 pi G TT with density rho_L + B0/a^3 + X B0/a^3, pressure -rho_L, on the slab y0 ∈ I; conclusion T8BackgroundOn | STRONGER IN PROSE (low) | Same gap as #44: the premise differs from action (A)'s metric equation in two ways (FEQ1 `premise_link`: efe = (A)'s metric equation PLUS baryon dust MINUS the clock's stiff remainder); the phrase names only the dropped remainder. The Lean implication itself is reported correctly. | NVA1 D: `efe` PRINCIPLE, bare assumption |
| 7 | 62-63 | box: the clock's charge conserved and its share constant | `clock_frw_holds` FULL:167 (`charge_eq`, `share_const_I`) | on I: a^3 n = X B0; n/nb = X | FAITHFUL | | — |
| 8 | 63 | box: the clock's content as dust plus a stiff part | `ClockFRWHolds` 6th conjunct; `quad_eps_scaling_I`, `quad_p_scaling_I` A14:238,246 | eps = X B0/a^3 + K (X B0)^2/(2 mu^2 a^6), p = K (X B0)^2/(2 mu^2 a^6) | FAITHFUL | | — |
| 9 | 63-64 | box: static field equation in planar and spherical form; in spherical symmetry with the cold term absent, the law | `ELplanar_iff` A5:138, `ELsph_iff` A5:190, `L3_law` A5:248, `L5_link` A5:417 | EL expression of L_static (built from `deriv`) = 0 iff AQUAL + Helmholtz term; mu_K = 0 + spherical data ⇒ g_N = g^2/(a0+g) | FAITHFUL | | L3_law: SC4 NOT DECIDED (no contradiction found) |
| 10 | 65 | box: interpolating function forced by the cap principle (cap equivalent to the law) | `T1_cap_iff_law` FPC1:35, `T2_mu_forced` FPC1:83, `T3_F_forced` FPC1:126 | cap ⇔ law for g, a0 > 0; CapPrinciple ⇒ mu_q = x/(1+x) on x > 0; F_q forced on [0, ∞) | FAITHFUL | | — |
| 11 | 65-66 | box: kappa = 1/2 as equivalent to the vacuum postulate | `T4_iff` FPC1:190 | VacuumSourced(kappa c sqrt(G rho)) ⇔ kappa = 1/2 | FAITHFUL | | — |
| 12 | 66 | box: the static spherical solution | `sph_exists` A9:407, `sphere_holds` FS:215 | continuous rho ≥ 0 with SuppAtZero, mu_K = 0 ⇒ SphData exists, cold term absent | FAITHFUL | | — |
| 13 | 66 | box: "the screen's linear kernel" proved in Lean | `kernel_lorentzian` A2:60; `ScreenHolds` CLOSED:443 | algebraic identity m/(1-m+(L^2 m/2)k^2) = chi0/(1+lam^2 k^2) for a GIVEN closed form | STRONGER IN PROSE (medium) | Same gap as #60: that the kernel is the action's linear response is computer algebra (SKY1: "variations and dispersion relations are sympy"), not Lean; Lean proves only the algebra of the given kernel. | — |
| 14 | 66 | box: "the Jeans relation" proved in Lean | `jeans_holds` FULL:256 → `jeans_derived` A12:648, `rate_half_at_mu` A12:710 | see #64; hypothesis `hsub : rhob = -N0bg` | STRONGER IN PROSE (medium) | Same gap as #64 (uniform-source subtraction not stated anywhere in the note). | jeans_derived: not examined in Lean |
| 15 | 67 | box: Schwarzschild-de Sitter from cited reduced equations | `sds_of_fe` BH:294 | from `StealthEqs` (field `fe`, CITED) and `mass_at`: Frad = Nlap = f on r > 0 | FAITHFUL | | — |
| 16 | 67 | box: the seam as an obstruction | `one_stiffness_seam` FS:305 | see #73-75 | FAITHFUL | | — |
| 17 | 68-70 | box, "assumed": Einstein's equation with a stated content; baryon conservation; the clock's reduced equation; cap principle in AQUAL class; vacuum postulate; screen key; no slip; three cited reductions; rules 5, 6 | `FullPremises` fields `efe`, `baryons`, `clock_eq`, `cap`, `Fq_*`, `vac`, `m`, `noSlip`; `Aof`; `P15CountedOnce` | as listed | FAITHFUL | `μc_pos`, `X_measured`, `share0` listed elsewhere (lines 71, 135-139) | NVA1 D bare-assumption list agrees |
| 18 | 84-87 | assembled into one Lean theorem whose hypotheses are one structure; premises are fields, not Lean axioms | `full_chain` | single binder F : FullPremises | FAITHFUL | | — |
| 19 | 91-95 | displayed statement of `full_chain` | FULL:273-275 | identical up to typesetting | FAITHFUL | | — |
| 20 | 96-99 | six conjuncts in order: background, clock, static sector, seam, Jeans, scope block "that records what is not derived" | FULL:274-275; `ScopeHolds` CLOSED:500 | order matches; ScopeHolds = consistency of A7 premises, T7a, T7b, Lstar_free, P16 not enough, cold ⇔ mu_K = 0, L4 sizes, null slowness, theta EL | FAITHFUL | StaticAll and the seam quantify over A7's global `EinsteinFRW` slot; `static_indep` FS:185 proves the static conclusion does not read it, and `carrier_exists` shows the slot is non-empty (de Sitter) | — |
| 21 | 99-100 | `full_chain_bh` adds the black hole under its own premises | FULL:200 | ∀ E0, ∀ B : BHPremises(carrier), StaticHolds ∧ BHHolds | FAITHFUL | | — |
| 22 | 100-102 | `full_chain_nonvacuous` exhibits on each footing a model of all premises with matter and a non-trivial clock; "joint satisfiability, not a physical universe" | FULL:429, `fullWitness` FULL:354 | ∃ F with footing f, B0 > 0, X > 0, I = (tb, ∞), tb < 0, and the whole conclusion; clock rate 1 + c0/sinh^2, c0 > 0 | FAITHFUL | | full_chain WITNESSED (`w_full_chain`) |
| 23 | 107-109 | earlier assembly A7 (82 premise fields) had a background only a universe without positive matter density can meet: every solution defined for all times has no positive matter density (`no_global_matter`) | `FPC1A13.no_global_matter` A13:810 | ∀ E : EinsteinFRW (all t), ¬ (0 < E.n 0); dust law then gives n ≤ 0 at all t | FAITHFUL | 82 is FULL_CHAIN.md's machine-derived count | no_global_matter_nonnegLambda: EMPTY by design (no-go), not a defect |
| 24 | 109-111 | CONTROL: the final assembly (A16) states the background on an open time interval and supersedes A7 for a universe with matter | `FullPremises` I, I_open, I_conn, zero_mem, a_pos/da/da'/dρL on I, efe on y0 ∈ I; `full_chain_nonvacuous` | as said; witness has B0 = 1 > 0 on (tb, ∞) | FAITHFUL | control as required | WITNESSED |
| 25 | 114-116 | FullPremises has 64 top-level fields (28 own, 36 inherited) and 9 nested, 73 in all | `fpc1_full_premises.out` (#print) | own fields counted in source: 28; inherited Core 21 + FirstPrinciples 2 + StaticPremises 13 = 36; nested `Fld` 6 + `SmF` 3 | FAITHFUL | | — |
| 26 | 117-131 | typing table PRINCIPLE 12 / RULE 1 / MEASURED 10 / CITED STEP 1 / EXISTENCE-REGULARITY 49 | FULL_CHAIN.md ledger | record's typing of the fields (labels are doc comments, not Lean content); total 73 matches | NOT A LEAN CLAIM | typing is the record's reading | — |
| 27 | 132-135 | Einstein's equation on flat FRW at every time in an open connected I ∋ 0, density rho_L + B0/a^3 + X B0/a^3, pressure -rho_L | `FullPremises.efe` FULL:85 | exactly this, ELV1's Gup/TT form, on the slab y0 ∈ I | FAITHFUL | stated as a premise; see #44 for the relation to the action | NVA1 D: PRINCIPLE, stiff remainder dropped |
| 28 | 135 | baryon conservation n_b a^3 = B0 on I | `baryons` FULL:69 | ∀ t ∈ I, nb t a t^3 = B0 | FAITHFUL | | — |
| 29 | 135-137 | positive clock stiffness and the clock's equation of a reduced action; cap principle in AQUAL class; vacuum postulate; two free constants | `μc_pos`, `clock_eq` FULL:80, `cap`, `Fq_*`, `vac`, `C`, `Λ` | as said | FAITHFUL | FEQ1 (later) proved `clock_eq` is action (A)'s clock equation on FRW | — |
| 30 | 138 | rule: screen key m, 0 < m < 1 | `m`, `m_pos`, `m_lt_one` FS | as said | FAITHFUL | | — |
| 31 | 139-141 | measured: B0; a(0)^3 n(0) = X B0; G, c, H0, Omega_L; X and 5.41; L*; footing. Cited step: no slip, lensing potential = dynamical one | `B0`, `share0`, Core fields, `X_measured`, `noSlip` with `P12NoSlip` A1:235 | P12NoSlip g dPhi := ∀ r > 0, dPhi r = g r | FAITHFUL | | — |
| 32 | 141-143 | existence/regularity: time set open, connected, ∋ 0; derivatives on I; galaxy density continuous, non-negative, positive enclosed mass at every radius | fields I_open..., `ρ_cont`, `ρ_nonneg` (on [0, ∞)), `ρ_supp` (SuppAtZero) | SuppAtZero: every ball about 0 holds a point of positive density (with continuity and ≥ 0 this is positive enclosed mass at every radius) | FAITHFUL | | — |
| 33 | 144-145 | the time set must be connected for the charge to be constant | `charge_not_const_disconnected` A14:158 | on (0,1) ∪ (2,3) there is a solution of the tau equation whose charge differs at 1/2 and 5/2 | FAITHFUL | | — |
| 34 | 145-147 | positive enclosed mass at every radius is necessary and sufficient for a positive field in the spherical construction without a central mass | `gpos_iff_supp` A9:306 | (∀ r > 0, 0 < deriv (phiOf a0 K 0 rho) r) ⇔ SuppAtZero rho | FAITHFUL | | — |
| 35 | 149-152 | rule 6 written into the static action as mu_K = 0 (definition `Aof`); rule 5 the hypothesis of one conjunct | `Aof` A9:525; `T8Static` FS (P15CountedOnce as hypothesis) | as said | FAITHFUL | | — |
| 36 | 170-171 | "The chain does not start from the covariant form. It starts from three reductions of it." | A5, A6/A12, A10 headers ("CITED"; "the Lean STARTS at L_static") | the static, minisuperspace and 1+1 Lagrangians are definitions in Lean | FAITHFUL | The background part also starts from `efe`, which is not a reduction of (A) (FEQ1); the note lists efe separately as assumed (lines 68, 132). Read with #44. | — |
| 37 | 182 | status of the three reductions: CITED (computer algebra and the record's reading, not Lean) | — | — | NOT A LEAN CLAIM | stated as cited | — |
| 38 | 185-190, 195-197 | the clock's charge conserved; n = f'(Q), eps = Q f' - f, p = f, continuity; EL in the tau slot is -d/dt[a^3 f'(Q)]; charge constant on the connected interval by the zero-derivative theorem | `EL_tau_explicit` A10:145, `nF_eq` A10:150, `eps_eq` A10:187, `p_eq` A10:195, `continuity` A10:202, `charge_const_I` A14:147, `continuity_I` A14:114 | EL computed from `deriv` of L = N a^3 f(tau'/N); eps from the lapse slot, p from the a slot; charge constant on preconnected open I given EL = 0 on I | FAITHFUL | | — |
| 39 | 191-194 | for f = mu^2 (Q-1)^2/(2K), a^3 n = N0: eps = N0/a^3 + K N0^2/(2 mu^2 a^6), p = K N0^2/(2 mu^2 a^6) | `quad_eps_scaling_I` A14:238, `quad_p_scaling_I` A14:246 | exactly | FAITHFUL | | — |
| 40 | 197-201 | status PROVED, conditional on the cited minisuperspace reduction; the clock's equation on I is itself a premise | `clock_eq` field | as said | FAITHFUL | later: FEQ1 `frw_Etau_reduced`, `premise_link` derive it from (A) (repair beside, verdict unchanged) | — |
| 41 | 204-209 | Friedmann's equation, constant rho_L, dust dilution, H^2/H0^2 = (1+X) Omega_b a^-3 + Omega_L, constant a0 on I | `T8BackgroundOn` A13:361, `T8_background_on` A13:373, `friedmann_of_einstein` A1:36, `rhoL_const` A13:289 | the seven conjuncts on I, with Omega_b = n(0)/rho_crit and rho_L read as rho_L(0) | FAITHFUL | | — |
| 42 | 210-212 | tt component of the Einstein tensor from the FRW metric gives Friedmann; Bianchi with conservation of the rest gives constant rho_L; matter density B0/a^3 built, not assumed | `friedmann_of_einstein` (ELV1.FRW.einstein); `background` FULL:100 (n := B0/a^3; `dust_conserved_I` proves conservation) | as said | FAITHFUL | | — |
| 43 | 212-214 | witness a^3 = (M_w/rho_L) sinh^2(beta (t - t_b)), M_w = (1+X) B0, beta = sqrt(6 pi G rho_L) | `aw_cube` A13:479, `Mw` A13:418, `βw` A13:420; `fullWitness_fields` FULL:396 | exactly | FAITHFUL | | — |
| 44 | 215-217 | "Status: PROVED, conditional on Einstein's equation with the clock's stiff remainder dropped; the record states that drop openly" | `background_holds`; premise `efe` FULL:85 | conclusion T8BackgroundOn from efe (content rho_L + B0/a^3 + X B0/a^3) | STRONGER IN PROSE (low) | The sentence presents the premise as the theory's Einstein equation with one term dropped. FEQ1 (`premise_link`, origin later than the pin) shows efe is action (A)'s metric equation plus baryon dust that is not in (A)'s Lean density, minus the stiff remainder; so efe is not (A)'s own equation in two respects and the note states only one. The Lean implication is reported correctly; the gap is in what the premise is said to be. Borderline: the note also calls efe "assumed ... with a stated content" (line 68) and writes the baryon content out (line 133); the lead should decide. | NVA1 D: `efe` bare PRINCIPLE; FEQ1: metric equation + dust − stiff |
| 45 | 220-224 | a^3 n = X B0 on I, n/n_b = X, ∇_mu T^{mu nu}[n_b + eps, p] = 0 | `charge_eq` FULL:161, `clock_frw_holds` (conjuncts 2, 3, 5), `clock_conserved_full_I` A14:462 | as said, divT on the slab | FAITHFUL | | — |
| 46 | 225-226 | exact minus dust content = K (X B0)^2/(2 mu_c^2 a^6) in density and pressure | `exact_content_remainder_I` A14:308; ClockFRWHolds last conjunct | exactly | FAITHFUL | | not examined |
| 47 | 227-228 | status PROVED conditional on baryon conservation, the clock's equation and the initial condition; value FITTED | `clock_frw_holds` uses `baryons`, `clock_eq`, `share0` | as said | FAITHFUL | | — |
| 48 | 235-238 | EL equation of L_static is AQUAL with a Helmholtz term, mu(x) = x/(1+x) | `ELplanar_iff` A5:138, `ELsph_iff` A5:190 | pointwise EL expression (dL/dPhi − d/dx dL/dPhi') = 0 ⇔ d/dx[muB(|Phi'|/a0) Phi'] + mu_K^2 (Phi + C) = K rho (1-D), r^2 form (spherical) | FAITHFUL | the 3-D form is not claimed (line 245 says S2b PARTIAL) | — |
| 49 | 240-242 | with mu_K = 0 in spherical symmetry the solution is built from the density; the quadratic has exactly one non-negative root; FTC gives the field | `sph_exists` A9:407, `E1_inversion` A9:68, `sphere_holds` FS:215 | as said | FAITHFUL | | — |
| 50 | 242-243 | uniqueness needs equal central mass; a counterexample shows it is needed | `E4_unique` A9:420, `E4_needs_central_mass` A9:469 | as said (rho = 1, M0 = 0 vs 1) | FAITHFUL | | — |
| 51 | 243-246 | status PROVED conditional on the cited static reduction, spherical symmetry, cold term absent; 3-D EL equivalence S2b quoted PARTIAL; 3-D existence OPEN | spine row S2b | quoted record word with its limits | FAITHFUL | | S2b: SOB1.Box.LiebermanC1 CONDITIONAL ON AN OPEN ITEM, row states it |
| 52 | 251-254 | with the cold term absent and in spherical symmetry the field equation integrates once to the law | `L3_law` A5:248, `L5_link` A5:417 | mu_K = 0, EL = 0, g > 0 differentiable, Newton and mass hypotheses, centre regularity ⇒ g_N = g^2/(a0 + g) and the cap identity | FAITHFUL | centre regularity is met by the constructed sphere (line 146 "without a central mass") | L3_law SC4 NOT DECIDED (no contradiction) |
| 53 | 257-262 | cap is one line of algebra from the law; within the AQUAL class a response obeying it for every g > 0 must be x/(1+x); F unique by the mean value theorem; conversely the cap holds exactly for the action's F | `T1_cap_iff_law`, `T2_mu_forced`, `T3_F_forced`, `L5_converse` A5:557 | as said | FAITHFUL | | — |
| 54 | 262 | limits 0 ≤ g − g_N ≤ a0 and (r g)^2 → G M a0 | `T6Static` conjuncts (FS) | as said | FAITHFUL | | — |
| 55 | 262-264 | status PROVED conditional on mu_K = 0 (rule 6) and spherical symmetry; cap and AQUAL class are postulates | `L5_aqual_iff_cold` A5:401, `L5_cold_iff_muK_zero` A5:437 | as said | FAITHFUL | | — |
| 56 | 269-271 | vacuum postulate: L > 0 with G rho L = c^2/L, c^2 = 2 a0 L; holds exactly when kappa = 1/2 | `VacuumSourced` FPC1:154, `T4_kappa_half` FPC1:158, `T4_iff` FPC1:190 | as said | FAITHFUL | | — |
| 57 | 271-272 | "For every other positive kappa there is a model of every other premise" | `T7a_kappa_free` FPC1:420 | ∃ C : Core (G, c, H0, Omega_L, X = 5.41, L*, footing, a0, mu_q, F_q, cap) with a0 = kappa' c sqrt(G rho), Nonempty CapSphere, Nonempty DRV1.Background; vacuum postulate ⇔ kappa' = 1/2. The model's sphere is DRV1's point mass (rho = 0) and its background is de Sitter with n = 0. | STRONGER IN PROSE (medium-high) | "every other premise" in this note means the fields of FullPremises (Sec. 2). The Lean model is of `Core` only: no time interval, no Einstein equation with matter, no baryons, no clock, no density, no no-slip, no screen key. Its background is DRV1's global class, which NVA1 proved has no member with baryons and rho_L ≥ 0. | DRV1.Background: restricted class (NVA1 A2/B) |
| 58 | 272-273 | "with the measured value of X dropped every non-negative share and positive L* satisfy all the principles" | `T7b_X_Lstar_free` FPC1:439 | ∃ C : Core with X = X', L* = L', VacuumSourced, Nonempty CapSphere (point mass), Nonempty DRV1.Background (n = 0) | STRONGER IN PROSE (medium) | Sec. 2 lists among the "Principles" Einstein's equation on I with matter, baryon conservation, mu_c > 0 and the clock's equation; T7b covers only Core + the vacuum postulate, with a matter-free global background. ("Principles" matches the Lean structure name `FirstPrinciples` minus `X_measured`, which is the only reading under which the sentence is exact.) | DRV1.Background: restricted class |
| 59 | 274-276 | canonical a0 = sqrt(Omega_L) c H0/Z, alternative a0 = c H0/Z, Z = 2 sqrt(8 pi/3) | `FormB.a0_alt_value` DRV1/Spine.lean:66, `a0_canonical_value` :70 | as said, with 5.7888 < Z < 5.7889 | FAITHFUL | values themselves outside this lane | WITNESSED |
| 60 | 279-280, 287-288 | "The form of the screen comes from the action's stiffness term in the linear regime"; "Status: the form PROVED, conditional on the linear regime and one fixed m" | `kernel_lorentzian` A2:60, `chain_screen_yukawa` A2:614; SKY1.lean `kernel_q0` | Lean takes the kernel chi/rho = m/(1−m+q^2 m/2) as a closed form and proves its Lorentzian form, the Yukawa field and bounds. SKY1's header: the variations and dispersion relations are sympy; "their outputs enter here as the derived closed forms". | STRONGER IN PROSE (medium) | The step "kernel = the action's linear response from its stiffness term" is computer algebra (SKY1), not Lean, and is not among the note's cited items (abstract, lines 37, 182, 424, 482 name only the three reductions and the black hole). | — |
| 61 | 281-285 | kernel m/(1−m+q^2 m/2) = chi0/(1+lam^2 k^2), lam = L* sqrt(m/(2(1−m))); g_x = G M chi0/r^2 [1 − (1 + r/lam) e^{−r/lam}] | `kernel_lorentzian`, `lamOf`, `gx`, `gx_deficit` A2 | algebraic identities, exact | FAITHFUL | | — |
| 62 | 286-287 | radial step is the curve's idealisation within two proved bounds; lam = L* only at m = 2/3 | `YukawaScreen.vs_step`, `chain_screen_yukawa` A2:614, `gx_inner_limit` A2:430, `gx_deficit_le` A2:460, `lam_eq_Lstar_iff` A2:107 | as said | FAITHFUL | | — |
| 63 | 289-291 | radius step P14 a PREMISE; L* FITTED, no mechanism; `Lstar_free` | `Lstar_free` A2:550 | ∃ YukawaScreen with L* = L' for every L' > 0 | FAITHFUL | | — |
| 64 | 294-302 | "A uniform clock charge is unstable to clumping ... With the auxiliary field frozen and omega^2 = W2, W2 (k^2 + mu^2) = −K N0 mu^2, so W2 < 0 at every k, and W2(k) = W2(0)/2 exactly when k^2 = mu^2"; status PROVED conditional on that regime and the cited 1+1 reduction | `jeans_derived` A12:648, `rate_half_at_mu` A12:710, `jeans_locked` A12:740, `jeans_holds` FULL:256 | hypotheses: chi0 smooth with chi0_xx = 0 (frozen), s_t^2 = 1, s_q = ±1, K > 0, mu ≠ 0, N0bg > 0, **rhob = −N0bg** (A12 header: "the uniform-source subtraction, an ASSUMPTION"), k ≠ 0 ⇒ background solves both equations; growing mode exists iff s_q = +1; wave iff s_q = −1 | STRONGER IN PROSE (medium) | The uniform-source subtraction (baryon density set to minus the background charge so that the uniform state solves Poisson's equation) is a hypothesis of every Jeans conjunct and is not stated in the note. The A12 word quoted (`w_a12`) names only the frozen chi. | jeans_derived: not examined in Lean |
| 65 | 299-301 | first-order residuals derived as derivatives at zero amplitude and solved for plane waves and growing modes | `L1C_is_deriv` A12:292, `first_order_wave`, `first_order_growth` A12 | as said | FAITHFUL | | — |
| 66 | 305-310 | falling clock on PG time: static spherical hole is SdS; Q = 1, so cold term, charge and law vanish (stealth) | `BHHolds` BH:421 (`field_holds`, `clock_holds`, `BranchHolds`), `sds_of_fe` BH:294 | under BHPremises (cited `fe`, cited `j1_law`, measured `mass_at`, rules `q_one`, `falling`): F = N = f; Q = 1 on the exterior; flux 0 | FAITHFUL | | — |
| 67 | 311-313 | r F − r + Lambda r^3/3 has zero derivative on (0, ∞), equals −2 m; at Lambda = 0 horizon, photon sphere, shadow by algebra | `sds_of_fe`, `horizon_holds`, `bsq_eq` BH | as said; optics at Lambda = 0 | FAITHFUL | | — |
| 68 | 313-316 | status PROVED conditional on the cited reduced field equations and two rule fields; black-hole premises are a separate structure | `BHPremises` BH:232 | `fe` (CITED), `j1_law` (CITED, the law's coefficient), `q_one`, `falling` (RULE), `mass_at` (MEASURED) | FAITHFUL | `j1_law` is a second cited field, part of the same reduced equations | — |
| 69 | 316-317 | the falling/held join OPEN; BHS1 found NO JOINED SOLUTION in the static class | BHS1 A1 word (`BHS1.no_join`) | quoted lane word | NOT A LEAN CLAIM | quoted, no statement given | no_join: EMPTY by design (no-go) |
| 70 | 320-321 | BHS1 A4: reduced equations in Lean modulo one named premise PalaisStaticSpherical (`stealth_reduced_EL`) | BHS1/Reduced.lean:412, :427 (at pin) | four reduced EL expressions of the 1-D Lagrangian vanish on SdS + PG clock, P = 0, for r with f r ∈ (0, 1); Palais premise links them to (A) | FAITHFUL | | — |
| 71 | 321-324 | BHS1 A5: four-dimensional covariant equations of the action evaluated in Lean on the PG SdS chart, no symmetry reduction, modulo `CovariantELForm` (quoted: "Eg, ET, EP, Elam are (A)'s Euler-Lagrange equations at P = 0, lambda = 0"); not done: "a Lean derivation of the EL equations from the action itself" | BHS1/Covariant.lean:407, :428, :433 (at pin) | Eg, ET, EP, Elam vanish on the chart domain; CovariantELForm := (those vanish) → SolvesA | FAITHFUL | limit quoted beside. Later repair: HIL1/FEQ1 derive the P = 0 field equations from the action on a chart, BHW1 on the wide chart (not FCN1's claim) | SC4: satisfiable (SolvesA := True) |
| 72 | 324-326 | DRV1 A16 keeps S18 "OPEN under A9, reason narrowed"; "The only premise left is CovariantELForm"; FPC1's block not updated | DRV1 RESULT.md | quoted record words | FAITHFUL | | — |
| 73 | 329-336 | held clock Q(r) = C e^{−Phi(r)}; n(r) = (mu^2/K)(C e^{−Phi} − 1); n = 0 on [r1, r2] ⇔ mu = 0 (Phi strictly monotone); background needs a^3 f'(Q) = X B0 > 0, hence mu_c ≠ 0 | `Qh` A11:157, `dens`, `L5_absent_iff_mu_zero` A11:336, `HeldClassHolds` FS:252 | as said; Phi strictly monotone is proved for the constructed potential (`pot_strictMono`) | FAITHFUL | "hence mu_c ≠ 0" is not a Lean theorem: mu_c > 0 is the premise `μc_pos`, listed in Sec. 2 (line 135). | — |
| 74 | 336-337 | f' vanishes only at Q = 1; a held region with non-zero field spans an interval of rates; the same f on both sides (`fq_same`) | `L3_absent_iff_flat_mono` A11:234, `fq_same` FULL:93 | as said | FAITHFUL | | — |
| 75 | 337-341 | status: obstruction PROVED, rule 6 a PREMISE; scope: held clock of uniform rate, cold term a function of Q alone; tau = C t | `one_stiffness_seam` FS:305, `seam_holds` FULL:212, `held_class_holds` FS:270 | SeamHolds at mu_c > 0 | FAITHFUL | | — |
| 76 | 349 | the time-dependent sector is not part of `full_chain` | FULL:273 | true | FAITHFUL | | — |
| 77 | 349-352 | DJN1: in the 1+1 weak-field reduction, for any smooth clock, cold density tied to the clock's rate at every event (`lock`); law on only where the cold density has a gradient (`law_on_forces_gradient`); no cold density ⇒ no law whatever the clock does (`no_third_option_any_motion`) | DJN1/DJN1.lean:473, :569, :578 (at pin) | lock: on shell of EL_rho, rho = −(mu^2/K) S (mu, K ≠ 0); SmF = `ContDiff ℝ ∞` (smooth, not analytic); on an open set with EL_rho, EL_P: not (rho ≡ 0 and W'(P) ≠ 0 somewhere) | FAITHFUL | | NVA1 SC1: no analytic-level class in DJN1 |
| 78 | 367-370 | table row OSP1: "BAROTROPIC CLASS CLOSED (conditional on H and F) + STATIC LOOPHOLE NAMED" | OSP1 RESULT.md | quoted lane word | NOT A LEAN CLAIM | quoted, attributed | — |
| 79 | 371-373 | table row OSP2: "LOCAL-DENSITY KEYS CLOSED (conditional ...)" | OSP2 RESULT.md | quoted | NOT A LEAN CLAIM | | — |
| 80 | 374-375 | table row DJN1: "DYNAMIC LOCK PROVED + CHARGE BALANCE + SHALLOW WATER"; join "closed as a keep-out" | DJN1 RESULT.md | quoted; the lock is entry #77 | NOT A LEAN CLAIM | | — |
| 81 | 376-377 | table row DJN1 A1: "JOIN EQUATIONS PROVED"; time-only switch PROVED on held zones, closure CITED; CTS1 later found the closure does not hold | DJN1 RESULT_A1.md | quoted, with the later withdrawal stated | NOT A LEAN CLAIM | | — |
| 82 | 378-381 | table row CTS1: "SPLIT GROWTH LAW PROVED" ... | CTS1 VERDICT.md | quoted | NOT A LEAN CLAIM | statement not given | NVA1 SC1: no analytic-level class |
| 83 | 382-383 | table row SHL1: "SHELL LAW PROVED" ... | SHL1 VERDICT.md | quoted | NOT A LEAN CLAIM | | NVA1 SC1 clear |
| 84 | 384-385 | table row TKS1: "THETA KEY EQUATIONS PROVED" ... | TKS1 VERDICT.md | quoted | NOT A LEAN CLAIM | | NVA1 SC1 clear |
| 85 | 386-388 | table row FLK1: "FLAT KEY THEOREMS PROVED" ... | FLK1 VERDICT.md | quoted | NOT A LEAN CLAIM | | NVA1 SC1 clear |
| 86 | 389, 399-401 | table row and sentence EGR1: "NOT EVALUABLE ..."; regulator words; "This is not a no-go theorem for c(P)" | EGR1 VERDICT.md | quoted | NOT A LEAN CLAIM | | — |
| 87 | 412-415 | G0b NO-GO (PROVEN) is the record's word, not part of the Lean chain | decision file | as said | NOT A LEAN CLAIM | | — |
| 88 | 419-421 | fitted: kappa (equivalent to the vacuum postulate), share, L* (every positive length carries a screen, `Lstar_free`), rule 6's two numbers | `T4_iff`, `Lstar_free` | as said | FAITHFUL | | — |
| 89 | 423-425 | inputs: cap and AQUAL class, P14, rule 5, rule 6 (action cannot produce it); cited: three reductions and the hole's reduced equations | premise fields; `Aof` | as said | FAITHFUL | the SKY1 kernel computation is not in the cited list (see #60) | — |
| 90 | 425-427 | the sphere's density is not the background's; the two share only G, H0, X and a0 | `static_indep` FS:185; StaticPremises vs FullPremises fields | sphere rho (field `ρ`) unrelated to nb; static conclusion independent of the background slot | FAITHFUL | | — |
| 91 | 429-437 | spine word and counts; S2b on boxes proved modulo Lieberman 1991; S14b-T3 PROVED (T^3 only, constant media, outside the counts); S18 "only premise left is CovariantELForm" | DRV1 RESULT.md; SOB1 | quoted record words with limits | FAITHFUL | | LiebermanC1 CONDITIONAL (stated); g8b_chain_T3 WITNESSED |
| 92 | 441-443 | black-hole step readings (FPC1 block, BHS1 A4, A5, S18) | as #68-72 | quoted | FAITHFUL | | — |
| 93 | 446-450 | standard axioms only; 30 of 30 declarations; full_chain on the three axioms; physics premises are fields | `fpc1_full_axioms.out` | as said | FAITHFUL | | — |
| 94 | 452-454 | 0 sorryAx lines, 0 errors or warnings, 0 sorry/axiom/native_decide in source | `fpc1_full_axioms.out` | as said | FAITHFUL | | — |
| 95 | 456-458 | 3 twins, 3 fail (e.g. share X + 1; positive stiffness with zero held-clock density) | `mutate/FPC1_FULL_MUTATE_M1..M3.lean`, `fpc1_full_mutate.out` | M3 share X + 1, M2 one stiffness with zero shell density, M1 without `baryons`; each exit 1 | FAITHFUL | | — |
| 96 | 460-467 | build description, Lean and Mathlib versions | `build_full.sh` | — | NOT A LEAN CLAIM | | — |
| 97 | 478-479 | the proofs are machine-checked; choice of premises and summaries are not | — | — | FAITHFUL | | — |
| 98 | 480-482 | a Lean theorem certifies a conclusion from its premises, not that premises describe nature; the three reductions are cited | — | — | FAITHFUL | see #60 for the uncited kernel step | — |

## Counts

98 entries.

| verdict | n |
|---|---|
| FAITHFUL | 76 |
| STRONGER IN PROSE | 8 |
| WEAKER IN PROSE | 0 |
| NOT A LEAN CLAIM | 14 |
| NOT DECIDED | 0 |

Four distinct gaps behind the 8 STRONGER entries (each box line repeats a section sentence): the cosmological
premise (#6, #44, low confidence), the screen kernel (#13, #60, medium), the Jeans subtraction (#14, #64, medium), the
independence models (#57 medium-high, #58 medium).

## STRONGER IN PROSE entries, with a proposed corrected sentence

- **#6 (line 62)** "the background on a time interval from Einstein's equation with the clock's stiff remainder
  dropped". Proposed: "the background on a time interval from an assumed Einstein equation whose content is the
  baryons, added to action (A)'s matter, plus the clock's dust part (its stiff remainder dropped)".
- **#13 (line 66)** "the screen's linear kernel". Proposed: "the algebra of the screen's linear kernel (the kernel
  itself is a computer-algebra result from the action, taken as given)".
- **#14 (line 66)** "the Jeans relation". Proposed: "the Jeans relation, with the uniform background charge
  subtracted in Poisson's equation (an assumption)".
- **#44 (lines 215-216)** "Status: PROVED, conditional on Einstein's equation with the clock's stiff remainder
  dropped". Proposed: "Status: PROVED, conditional on Einstein's equation with the stated content, which is not
  action (A)'s own metric equation: the baryon dust is added to it and the clock's stiff remainder is dropped."
- **#57 (lines 271-272)** "For every other positive kappa there is a model of every other premise". Proposed: "For
  every other positive kappa there is a model of the core premises (the cap principle, the AQUAL class and the
  measured constants with X = 5.41), with a point-mass sphere and a matter-free background."
- **#58 (lines 272-273)** "with the measured value of X dropped every non-negative share and positive L* satisfy all
  the principles". Proposed: "with the measured value of X dropped, every non-negative share and positive L* satisfy
  the core premises and the vacuum postulate (point-mass sphere, matter-free background)."
- **#60 (lines 279-280, 287-288)** "The form of the screen comes from the action's stiffness term in the linear
  regime ... the form PROVED". Proposed: "The kernel is the action's linear response by computer algebra (lane SKY1),
  not Lean; Lean proves its Lorentzian form, the Yukawa field and the two bounds against the step."
- **#64 (lines 294-302)** "Status: PROVED, conditional on that regime and on the cited 1+1 reduction". Proposed:
  "Status: PROVED, conditional on that regime, on the cited 1+1 reduction and on the uniform-source subtraction (the
  baryon density set to minus the background charge so that the uniform state solves Poisson's equation)."

## Control

The sentence at lines 107-111 ("The final assembly (addendum A16) therefore states the background on an open time
interval and supersedes A7 for a universe with matter") comes out **FAITHFUL** (#24): `FullPremises` carries an open,
preconnected time set I containing 0 with every background field on I, and `full_chain_nonvacuous` gives a model
with B0 > 0 on (tb, ∞). Control as required.

## The cosmological premise (the point the brief asked about)

The note describes `efe` as Einstein's equation on flat FRW with content rho_L + B0/a^3 + X B0/a^3 and pressure
−rho_L (line 133, exactly the Lean field), types it "assumed" and "a principle" (lines 68, 132), and says twice that
the clock's stiff remainder is dropped (lines 62, 215), quoting the record (`out_stiff`). It does **not** say that the
baryon dust is outside action (A) (FEQ1: (A)'s Lean density has no baryon term), and it does **not** say that `efe`
is not action (A)'s own metric equation. FEQ1, after the pin, proved efe = (A)'s metric equation + baryon dust − the
stiff remainder. The note never calls efe a reduction of (A) and never says the background is derived from the
action; its "three reductions" (line 171) are the static, minisuperspace and 1+1 Lagrangians. Entries #6 and #44 are
marked STRONGER IN PROSE with low confidence on that omission; FAITHFUL is a defensible reading.

## Headline

Title and abstract are **true as printed today**, through `FPC1Full.full_chain` (73 premise fields, 6 conjuncts;
30 declarations on the standard axioms, 0 sorryAx; FPC1's Lean unchanged from the pin to origin) together with
`FPC1Full.full_chain_nonvacuous` (a model with matter on each footing; NVA1: WITNESSED) and, for "the one-stiffness
problem it leaves open", `seam_holds` / `FPC1FS.one_stiffness_seam`. The abstract states the limits that matter at
the headline level: a closed implication from listed premises, not a derivation of them; rule 6 by definition; rule 5
as a hypothesis; reductions cited. The mismatches above are in the body (premise description, screen, Jeans,
independence models), not in the headline. Later lanes strengthen, not weaken, the chain's base: FEQ1 derives
`clock_eq` from (A) on FRW; it also shows `efe` stays a premise that differs from (A)'s metric equation.

## Limits

- This compares sentences with Lean statements. It proves nothing new and judges no physics; numbers, data and gate
  words are outside.
- The mechanism-lane rows (#78-#86) were graded as quoted lane words; their Lean was not read in this part beyond
  NVA1's whole-record scan for the analytic-level class (none found there).
- No note, kit or Lean file was edited.
