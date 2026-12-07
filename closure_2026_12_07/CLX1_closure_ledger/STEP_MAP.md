# CLX1: Neon's 50-step closure plan mapped onto the record

**A RECORD lane. It reads the record and adds no physics. It adopts nothing and changes no scorecard or gate word.**
Record read at HEAD 510dd39f32 (2026-12-07). Each quote is followed by the short hash of the last commit that touched
the quoted file (`git log -1 --format=%h -- <file>`). "untracked" means the file is not committed and so has no hash.
Footings canonical / alt, never pooled. kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 ADOPTED. Cold dark energy is
a gravitating field component, never a particle.

**Status words.**
- ON RECORD: a committed lane did it; its word is quoted.
- RUNNING: a lane started on 12-07 (ESM1, VKZ2, MWH1, FPP2, RGR1).
- OWNER DECISION ONLY: an archive, adopt, lock, unblind or publish step.
- NEW LANE NEEDED: a brief is given in section 2.
- NOT ACTIONABLE: the reason is given.

**Premise words.** Neon's premise for each step is checked against the record: CONFIRMED, OVERSTATED, NOT FOUND or
WRONG.

**How this was searched.** Four read-only Opus searches (steps 1-12, 13-22, 23-35, 36-50) used grep across the repo,
excluding .git, and quoted each lane's own result file. The lead re-read the charter and scorecard sources directly.

**A note on RUNNING lanes.**
- FPP2 and RGR1 have no folder, file or commit at this HEAD.
- ESM1 has only an untracked `RECORD_CHECK.md`.
- MWH1 has its criteria committed (7f1de02be1) and an untracked `run/` folder.
- VKZ2 has stage-1 criteria committed (9182b5405d).

## 1. The map

| step | Neon's step | status | lane(s) and word, quoted | premise check |
|---|---|---|---|---|
| 1 | Archive Path A, PA1-PA16 | **OWNER DECISION ONLY** | `particle_path_a/README.md` (87da5fb685) gives each lane's word. PA9 "KILLED (U, E, C)". PA6 "NOT DECIDED". PA16 "NOT VISIBLE, SHORT BY A FACTOR F = 4.98; SURVIVES". PA17 "**CLOSED**" closes only PA16's sodium notch. No archive file exists. The 11-30 lift says "Adoption would need a separate owner decision". | **OVERSTATED.** Path A is not exhausted on its own terms: PA6 is NOT DECIDED, PA16 SURVIVES, several classes are "NOT EVALUABLE (no compiler)", and half B is unread. |
| 2 | Archive MGMI1 and CQ2X1 as closed | **OWNER DECISION ONLY** | MGMI1 (8f856bf18f): "lensing window W_L \| [0, 0.00]: EMPTY beyond pure AQUAL"; stage 3 "NOT TRIGGERED". CQ2X1 (d7d24b2598): frozen word "GRADER FAILED"; post result D1 "FAILS CASSINI, ROBUST TO THE CONTROL MISSES". | **OVERSTATED.** Both results are negative, but neither lane is marked closed. CQ2X1's frozen word is a grader failure, not a fail of the law. |
| 3 | Closure charter | **OWNER DECISION ONLY** | Drafted here as `CLOSURE_CHARTER_DRAFT.md`. It is built on BCS1 (41eb929f95), JCL1 (05e0721a71) and ARA3/GTL1. | **OVERSTATED.** The record already has exit lines: BCS1 section 5, "What would kill it", and section 6, "What a derived closure would need". What it lacks is a retire rule and a completion rule. |
| 4 | Scorecard reconciliation, incl. PA16 Primakoff wording | **OWNER DECISION ONLY** | Drafted here as `SCORECARD_RECONCILIATION_DRAFT.md`. PA16's correction is in place (26298339da): "CORRECTION (2026-12-07, after the result; the criteria's same sentence is left as frozen): that reason is wrong." | **CONFIRMED.** The scorecard has not been touched since 2026-11-29 (41eb929f95), and row 38 is stale. Neither the scorecard nor STANDING quotes PA16. The old reason survives, on purpose, only in PA16's frozen criteria (c7a7e0aafb) and in the untracked Neon review. |
| 5 | Adopt FPP1 addendum S0a-S0c as binding gates | **OWNER DECISION ONLY** | `FPP1_ADDENDUM_S0.md` (067ab2e110) defines three gates: S0a, a spiral / elliptical split; S0b, a pressure audit (Sun, BBN, neutron stars); S0c, Bullet lensing peaks on the galaxies. It says: "Neon's thresholds are PROPOSED. They become gates only in a frozen FP kill-criteria file, and only by a dated owner decision." | **OVERSTATED.** The addendum itself records "No 0.03 dex line exists", and it finds no interior-pressure line on the record. |
| 6 | FPP1 cell O3: Ricci-type nonlocal f(box^-1 R) | **RUNNING** (FPP2) | `FPP1_AXIOM_MATRIX.md` (8bd954ed5c): "Ricci-type: no record result". | **CONFIRMED.** |
| 7 | O4: Finsler (Randers / Bogoslovsky) | **RUNNING** (FPP2) | the same matrix: "No record result" | **CONFIRMED** |
| 8 | O5: metric-affine (Palatini) | **RUNNING** (FPP2) | the same matrix: "no record result" | **CONFIRMED** |
| 9 | O6: GRT conserved vacuum tensor | **RUNNING** (FPP2) | the same matrix: the galaxy-law version is "not tested" | **CONFIRMED** |
| 10 | Elliptic khronon-frame smoothing test | **RUNNING** (ESM1) | The untracked ESM1 `RECORD_CHECK.md` says "PARTLY TESTED. The idea is on the record; the test ESM1 is asked to run is not." Prior lanes: KT14-KT19 filtered phantom (KT19 "SURVIVES SPARC on rms ... no tilt"), f27/f29/f30, and MIN1. GDS1 (8d2b3d2037): "GRADIENT UNSTABLE (FATAL)". | **CONFIRMED** |
| 11 | Lock the spatial field equation | **OWNER DECISION ONLY** | RTS1 `FORM_B_RELATIVISTIC_THEORY.md` (d11b5088a6) has a section "3. The field equations (certified, QX17 / QX17D)", E1-E5. MGMI1 calls AQUAL "the field form B's static limit already uses". No lock statement exists. | **OVERSTATED.** The equations are written and certified. What is missing is only a dated "locked" word, which is the owner's. |
| 12 | Keep SPARC half B blinded | **NOT ACTIONABLE** | The split exists only inside Path A: PA5 criteria (802a1a884a) say "an object is in half A iff int(sha256(name...)) % 2 == 0". PA6, PA7 and PA15 reuse it; PA7 (ff1929bba1) says "Half B stays unread". | **WRONG for form B.** Form B and the law have already been read on all 175 galaxies (SPD1, CQ2X1). There is nothing to keep blind. |
| 13 | C2-type regulator +(alpha/2)(div a)^2 | **RUNNING** (RGR1) | This regulator class has already been graded. SV2 (515dffd883): "NO REPAIR IN CLASS". AS2 (7fc1ca6297), whose options list "(D.a)^2": "EMPTY FOR THIS GRAMMAR". X14B (8516c78af0), C1 at P9 and C1-L (a) alpha theta^2: "FAILS (P6; FT; N)". D0PN1 (7dd894fef0) "NO SLOW-MOTION LIMIT AT c2 = 0"; D0PN2 (c8da518057) "TUNED"; D0PN3 (9291058623) "CHERENKOV FAILS". KSC1 (1dd0fc3eb8) "NOT DECIDED". | **OVERSTATED.** RGR1 must say what it adds beyond SV2, AS2, X14B and D0PN1-3. GDS1: "A variant that might evade S2d ... would need its own criteria". |
| 14 | X14 1+1D collapse re-run | **RUNNING** (RGR1's 1+1D fold) | X14 (11f2dceb59): "CAUSTICS GENERIC"; "EVERY COMPLETION NEEDS A NEW SCALE". X14B: "every pasted fold completion FAILS in the form graded". CQ6 (896489ee4f) and CQ8 (3a4849b4b8) are "NOT EVALUABLE"; SHK1 (e150fd9c25) "1-D NOT CONVERGED". | **OVERSTATED.** A plain re-run is already on record. What is still open is a regulated run past the fold whose controls pass. |
| 15 | Full covariant DOF count | **NOT ACTIONABLE** (for form B) | DOF1 (cfa066f490): "The count is 3 per point: two tensor modes at c and one khronon scalar"; Minkowski "WEAKLY HYPERBOLIC"; the ADM check "Word as frozen: MISMATCH". | **WRONG.** The count is done, linear and with frozen coefficients. A new count is due only for a new regulated action (RGR1's output). |
| 16 | Derive rule 5 (the L* screen) from the action | **NOT ACTIONABLE** | NIS1 (b50b471494): "NONE IN THE CATALOGUE ... L* stays a fitted constant of the action, like kappa." ARA6 (39ca25645d): "NO, on both footings, for both registered screens". | **CONFIRMED.** The record has no ingredient to start from; a lane needs one named first. |
| 17 | Small-scale survival of a derived screen (Cassini, LLR, pulsars, GW170817) | **NOT ACTIONABLE** (waits on 16) | The fitted screen passes: G1 "PASSES" (margin 2.8e7), G4 c_T "PASSES", G9 "PASSES" (TABLE.md 27126ce5b1); GTL2 (7c1bf08b87) "G9 alpha1 CERTIFIED". G9H1 (ee652c33de): "h1 STANDS AS ASSUMED". The unscreened law fails Cassini (CQ2X1). | **NOT FOUND as posed.** No derived screen exists to test. |
| 18 | Derive rule 6 (the cold component) from the action | **NOT ACTIONABLE** in form B's family | JCL1 (05e0721a71): "NOT CONSTRUCTIBLE in form B's action family". FCL1 (bf73cf1101): "Form C is CLOSED in the member sense". TFD1-3 (untracked) say the flow delivers too little. | **CONFIRMED.** A route needs a new family, which the owner names (see step 22). |
| 19 | Grade a derived cold component across scales (QX18 +0.21, QX20 +0.47) | **NOT ACTIONABLE** (waits on 18) | QX18 (76cb811401): "FAIL on both footings", +0.210 / +0.189. QX20 (41d601b6ce): "NO SINGLE VARIABLE"; X-COP "+0.467 / +0.435". EIM1 (d5510ef7a9): "NOT EVALUABLE"; G10d "stays FAILS". EIM2 (c7c2e12625): "the 8 Re points are MEASURED". | **OVERSTATED.** Both numbers are residuals of the plain law, not grades of a cold component, and +0.47 is the X-COP class mean. |
| 20 | The Bullet (RB1) with dynamical stripping | **NEW LANE NEEDED** (N5) | RB1 (877a94368d): "CONSISTENT [STRIPPING-DEPENDENT]". "No measurement on disk fixes the subcluster's pre-merger gas, so S1 is an assumption". X32 (547ae0b9b9, an older sector): "UNDECIDED". | **CONFIRMED** |
| 21 | Audit the constants a0, kappa, L* | **ON RECORD** | KDL1 (45464b00ca) and HOLD1 (6891d85103): "NONE: KAPPA STAYS FITTED". KFP1 (57398d1d1e): "CONDITIONAL DERIVATION ... kappa = 1/2 stays FITTED". KLN1 (8bec9b5f06): "CERTIFIED FROM ONE POSTULATE (EQUIVALENT TO KAPPA = 1/2)". AOC1 (a828621710) and AOC2 (b949bc0de1): "NONE". NIS1: L* "stays a fitted constant". CAP1: "a0 INPUT". | **OVERSTATED.** The audit is done; every constant is on record as fitted or an input. |
| 22 | Freeze one covariant action | **OWNER DECISION ONLY** | RTS1 (d11b5088a6): "freezes nothing ... adopts nothing". ARA3 (3c78a1c9e7): "no action passes every gate G0-G15"; G0 "FAILS". ARA7 (23f492f6ab): "no survivor". | **CONFIRMED.** By JCL1 and FCL1, any action frozen as complete must come from a new family that the owner adopts. |
| 23 | SWA1 rows 20 and 25 on the completed action | **ON RECORD** | SWA1 (41eb929f95): row 20 "FAILS"; row 25 placed "FAILS". RTG13 (eb21f772ba): "canonical: FAILS. alt: FAILS." | **OVERSTATED.** Both rows are graded for the adopted form. A re-grade is due only if a new action changes the cluster or linear content. |
| 24 | Repair RGE1, close row 40 | **NEW LANE NEEDED** (N1) | RGE1 (56576eccda): row 40 "ROW READING OPEN (G7's frozen bound reads COULD CHANGE, because the bound read the wrong column ...)". The cause: the column "is the law on the stars at 1 x M_star, not the band at 1.78 x M_star". No repair lane exists; REB1 (c66134a3a2) covers row 41 only. | **CONFIRMED** |
| 25 | CMB TT / TE / EE / phi-phi | **ON RECORD** (linear) | CSA1 (b6f54dfdee): peaks "SHARED (H0 free)"; lensing "SHARED (claim HOLDS on both)". CO1 (3408454953): "ROWS HOLD / ROWS HOLD". G14 "PASSES" (by construction). | **CONFIRMED** that no nonlinear phi-phi likelihood exists. The linear content equals the cold reference by construction, so a nonlinear lane has low power. |
| 26 | P(k), f sigma8, BAO / RSD | **ON RECORD** | CO1: DESI DR1 f sigma8 ShapeFit + BAO "PASS". DPV1 (4e011ca167): "f sigma8 (z 0.07): PASSES / PASSES"; the growth index "STILL FAILS", as it does for LCDM. CSA1 BAO: "SHARED (H0 free)". Scorecard row 24: "PASSES / NO POWER". | **OVERSTATED.** The record has no full-shape RSD multipole fit. |
| 27 | KiDS / DES early-type lensing, row 12 | **NEW LANE NEEDED** (N3) | KO2 (6f6cafe3d4): "NO VERDICT for late types and NO VERDICT for early types". K3B1 (8fecbecaa4): "NO VERDICT (known answer KA-K5a failed)". RGK1 (2b49fa87e9): early types "LAYOUT MISSES (data above)". KSI1 (0dc76c6d96): "NO VERDICT (frozen) / NO POWER". DES: none. | **CONFIRMED.** The row is open only because the instrument fails its known answer. |
| 28 | SLACS and flux-ratio anomalies | **NEW LANE NEEDED** (N6) | SRF1 (35e8964a4b) is the Lyman-alpha forest flux window. EUC13 (46891ba8cb) uses SLACS only as a known answer ("KA1 SLACS +0.0815 / +0.0696"). | **WRONG.** SRF1 is not a lensing test, and no SLACS-graded or flux-ratio lane exists. |
| 29 | BBN and H(z) | **NEW LANE NEEDED** (N4, small) | ALL_GATES_NOGO (fbe8082708): "The CMB and BBN need mu_K >= 8.9e6 Mpc^-1". EQUATIONS_IN_ORDER row 3.5 (d71ed082de): "BBN needs mu_K >= 1.84e8 h/Mpc". CMB2 (f0b638f80d): "NO, both footings". CSA1 dark-energy history: "NOT SEPARATED". The scorecard has no BBN row and no H(z) row. | **CONFIRMED.** No BBN grade exists for the adopted form at P9. P9 is mu_K = 1e9 per Mpc, above both quoted floors, so the check is likely a pass and cheap. |
| 30 | Remote GCs above L* (NGC 2419, Pal 4, Pal 14) | **NEW LANE NEEDED** (N7) | G6 "PASSES ... the row passes by construction" (TABLE.md). ARA6: "NO, on both footings". GFC2 (046fe86df8): "UNDECIDED / UNDECIDED", on 27 mostly inner cones without these three clusters. MVS1 (e6e9c4d0ea): "CHANGED BY MOTION, number only". | **OVERSTATED.** These clusters are on record, but only as the input to D10's L* floor. No lane treats Pal 4 and Pal 14 as moving or tidal. |
| 31 | Tidal dwarfs (NGC 5291) | **NEW LANE NEEDED** (N2) | CFG936 (92ee16f2dd): "NOT DIAGNOSTIC (BELOW THE LAW), ROBUST, on both footings"; six TDGs "-0.690 +- 0.078 dex"; NGC 5291N -0.40 +- 0.18, S -0.61 +- 0.15, SW -0.62 +- 0.22 (canonical). CFG7 (2511c88943): "Newtonian: chi^2 = 1.09 for 6 objects". No closure-era lane and no scorecard row. | **CONFIRMED** |
| 32 | HALOGAS cubes | **RUNNING** (VKZ2) | VKZ1 (3a09f828d6): "NOT EVALUABLE (1 usable galaxy of the 5 the gate needs)". The VKZ2 criteria are committed (9182b5405d). | **CONFIRMED** |
| 33 | K_z vertical force | **RUNNING** (VKZ2) | KZD1 (7ff0de6305): "NO VERDICT for form B and LEVEL against LCDM's halo predicted in advance". MIN1 (32be9efb4e): "it does not give the exact tilt". | **CONFIRMED** |
| 34 | Matched-baryon EFE | **ON RECORD** | FCG1 (f3e987a278): members against matched non-members, "NO DIFFERENCE FOUND", both footings. FCG2 (3e02bce944): "STANDS WITH LIMITS". EFT1 (5054b8fa69): "NO POWER". EFT2 (fd6fd5e924): "UNDECIDED (collinearity)". DF3D1 (50e8daf303): "Every galaxy word is EFE FAILS". | **OVERSTATED.** FCG1's matching is on acceleration and surface brightness, not baryonic mass. A mass-matched version is optional. |
| 35 | High-z a0 with high-v/sigma CO / dust discs and lensed discs | **NEW LANE NEEDED** (N8) | A0ZB3 (7e9c55ffbf): "Flat and rho_DE(z) are NOT EXCLUDED on both footings ... This FLIPS A0ZB1's EXCLUDED." A0ZB4 (448ff2cfce): "UNDECIDED, for every branch and footing"; "rotation-dominated discs (v/sigma ~ 3) sit ABOVE flat a0". RCZ1 (0bb5fa4d90): "MIXED" / "NOT SEPARATED". MDS1: "NOT DECIDABLE". Lensed discs: no lane. | **OVERSTATED.** A pressure-support split exists (A0ZB4). No lane uses lensed discs. |
| 36 | Bias-corrected halo-free MW census | **RUNNING** (MWH1) | MWS1 (66c05aaa4a): "the halo-free censuses disagree with each other by a factor of two". MWS2 (58724dde55): "G12 FAILS on both footings" on Lian's profile. MWC1 (c9d39377da): flip masses 4.165e10 / 3.692e10 (McMillan shape). | **CONFIRMED** |
| 37 | Settle the footing | **OWNER DECISION ONLY** | FTG1 (c14ec3e741): "The word, as frozen: LEVEL". FTG2 (709285898e): "Frozen word: NO WORD. The tally reads LEVEL under the rule". | **CONFIRMED** that the footing is unsettled. The data give no word; MWH1 may move this. |
| 38 | Final freeze | **OWNER DECISION ONLY** | DR4FRZ (1da5eb7100): "FROZEN BEFORE RELEASE ... 131", "HASH MISMATCH 0" (DR4 registrations only). BCS1: "ADOPTED by the owner on 2026-11-15 as the record's closure statement". | **CONFIRMED.** No freeze covers the whole record. |
| 39 | Unblind SPARC half B | **NOT ACTIONABLE** | As step 12. PA7's half B opens only if a row passes on half A, and none did. | **WRONG for form B.** Nothing is blinded. |
| 40 | Verify all lanes' controls / MUTATE / Lean | **NEW LANE NEEDED** (N9) | GTL1 (6f9dea643b): "19 of 36 rows per footing certified, 17 not arithmetic, 0 mismatches". GTL5 (017b08db7d): "per footing 18 CERTIFIED, 11 UNDER STATED HYPOTHESES, 3 CITED, 4 WAIT ON AN OWNER LINE, 0 NOT CERTIFIED". | **OVERSTATED.** The gates are fully indexed in Lean. No record-wide audit of lane controls and MUTATE twins exists. |
| 41 | Red team (DF2 / DF4, ultra-faints, compact ellipticals, El Gordo, MACS J0025) | **NEW LANE NEEDED** (N10, partial) | DF3D1: "STATIC FORM B DOES NOT HOST THEM". RB2 (4a50df7ff3): "B FAILS ON THE HOSTED ROWS". RGD1 (698adf07dd): "LABELS UNCHANGED". RTG10 (8823a9be04) and RTG13 are on record. LNG1 `NOGO_STATEMENT.md` (c64d5051c5): "Form B itself has no El Gordo number." MACS J0025 appears only in MG1's list (773208734f). Compact ellipticals: no lane. | **OVERSTATED.** DF2 / DF4 and the ultra-faints are done. El Gordo, MACS J0025 and the compact ellipticals have no form B lane. |
| 42 | Bayesian comparison vs LCDM | **ON RECORD** (gate level) | LCG1 (423ef7d741): "COUNT all16 LCDM: PASSES 7, FAILS 5, NOT DECIDED 1 ... NOT IN THE RECORD 3"; form B 10 / 5 / 1. LFL1 (8085f60556): DR3 "LEVEL". DR4MJ1 (8366631b96): post hoc, "raw Bayes factor is 17.9 : 1 (canonical) and 32.6 : 1 (alt) for form B", on self-built rows that MWS1 / MWS2 put in doubt. | **WRONG.** A comparison exists. A record-wide Bayesian evidence does not, and the owner's 11-28 rule asks for prediction against prediction, not a fitted rival. |
| 43 | Master verdict table | **OWNER DECISION ONLY** (choose the master) | There are two tables: the scorecard (45 rows, 41eb929f95) and ARA3's gate table (27126ce5b1, which still prints G8 FAILS). GTL5_INDEX (a7d38e2267) holds 36 rows per footing with certificates. | **WRONG.** Tables exist. The open question is which one is the master, and that it should carry the 12-04 G8 decision. |
| 44 | Execute the charter | **OWNER DECISION ONLY** | waits on step 3 | n/a |
| 45 | Theory paper | **OWNER DECISION ONLY** | The PAPER72 v1.8 kit (`closure_2026_11_29/paper72_v1_8/`) says "NOT DEPOSITED. A deposit needs the owner's own go." v1.7 is DOI 10.5281/zenodo.24249046. EQN1 is published as a postulate (10.5281/zenodo.24900125). | **OVERSTATED.** A paper of record exists (PAPER72 v1.7). |
| 46 | Empirical ledger paper | **OWNER DECISION ONLY** | DR4RES1 "Gaia DR4 Scored as Registered" (10.5281/zenodo.24763220); CLS1 closure statement (10.5281/zenodo.24764103); BCS1 inside PAPER72 v1.7. | **OVERSTATED.** Ledgers are deposited for DR4 and the closure statement. No record-wide ledger paper exists. |
| 47 | Reproducibility package | **NEW LANE NEEDED** (N11) | Lean pins are in `fable_independent_2026/lean_2026/` and each deposit ships its own manifest. There is no root environment file, Makefile or container. | **CONFIRMED** |
| 48 | External reviews | **OWNER DECISION ONLY** (outreach) | The CODEX_* folders and `ARA3/redteam/REFEREE_ARA2.md` are model-run internal reviews. MNRAS rejected twice (MN-26-3158-P, MN-26-3271-P). | **CONFIRMED.** No outside human review is on record. Contacting reviewers is outward-facing and is the owner's to do. |
| 49 | Zenodo / arXiv | **OWNER DECISION ONLY** | Many Zenodo deposits exist; no arXiv posting was found. | n/a. Nothing is deposited without the owner's "publish". |
| 50 | Tag v1.0-CLOSURE | **OWNER DECISION ONLY** | The newest tag is v10.0.0 (2026-11-29). No v1.0-CLOSURE tag exists. | n/a. The name would also clash with the existing v1.x tags. |

## 2. Counts

| status | steps | count |
|---|---|---|
| ON RECORD | 21, 23, 25, 26, 34, 42 | 6 |
| RUNNING | 6, 7, 8, 9, 10, 13, 14, 32, 33, 36 | 10 |
| OWNER DECISION ONLY | 1, 2, 3, 4, 5, 11, 22, 37, 38, 43, 44, 45, 46, 48, 49, 50 | 16 |
| NEW LANE NEEDED | 20, 24, 27, 28, 29, 30, 31, 35, 40, 41, 47 | 11 |
| NOT ACTIONABLE | 12, 15, 16, 17, 18, 19, 39 | 7 |
| total | | 50 |

| premise word | count |
|---|---|
| CONFIRMED | 22 (4, 6-10, 16, 18, 20, 22, 24, 25, 27, 29, 31, 32, 33, 36, 37, 38, 47, 48) |
| OVERSTATED | 18 (1, 2, 3, 5, 11, 13, 14, 19, 21, 23, 26, 30, 34, 35, 40, 41, 45, 46) |
| WRONG | 6 (12, 15, 28, 39, 42, 43) |
| NOT FOUND | 1 (17) |
| n/a (procedural) | 3 (44, 49, 50) |

## 3. Briefs for every NEW LANE NEEDED

Ranked by how much each lane could decide for the compute it needs. The full briefs for the top three are in
`README.md`.

| rank | id (proposed) | step | brief | compute | could decide |
|---|---|---|---|---|---|
| 1 | N1 (RGE2) | 24 | Re-grade RGE1's G7 bound on the correct column, the law's band at 1.78 x M_star, which `rge1_posthoc.py` already rebuilds. Use criteria frozen alone first, with a wrong twin that reads the old column. | minutes; the inputs are on disk | row 40's reading (now OPEN) |
| 2 | N2 (TDG1) | 31 | Grade NGC 5291's three TDGs (and NGC 7252E as a control) under form B at P9 with rule 6, using CFG936's inputs. The question is whether form B gives the law's boost there (CFG936: -0.69 dex below the law) or Newton. | minutes to an hour | a candidate new FAIL row, or a pass if rule 6 or a tidal age argument puts them in Newton |
| 3 | N3 (KO3) | 27 | Repair KO2's instrument so that it recovers the KA-K5a / KA-3b known answers, then grade row 12 by type. RGK1's post hoc says early types sit 4.9 widths above the layout. | hours (the KiDS stacks are on disk) | row 12 / G11b: NO POWER -> a word, possibly FAILS for early types |
| 4 | N4 (BBN1) | 29 | Show by one inequality and a Lean twin that P9 (mu_K = 1e9 per Mpc) clears EQUATIONS_IN_ORDER's "BBN needs mu_K >= 1.84e8 h/Mpc" and ALL_GATES_NOGO's 8.9e6 line. Add H(z) from CSA1's history row. | minutes | adds a missing row (likely a pass) |
| 5 | N5 (BUL1) | 20 | Bullet with dynamical ram-pressure stripping of the subcluster's gas, under form B at P9, graded on RB1's lines. | days (hydro) | G13c / row 19: an untested assumption -> a word |
| 6 | N6 (SLF1) | 28 | SLACS Einstein-radius mass against the law plus the cold share inside R_3, and quad-lens flux-ratio anomalies against form B's substructure (none). | a day | a new lensing row |
| 7 | N7 (PAL1) | 30 | Pal 4 and Pal 14 with orbital phase and tides (MVS1's motion terms) against L* = 25 pc; NGC 2419 as a control. | hours | G6 PASSES by construction -> a data word |
| 8 | N8 (A0L1) | 35 | High-z a0 on lensed discs and on v/sigma > 5 CO / dust discs only, with A0ZB3's halo-free baryons. | a day; the data may not reach | row 26 / K5 at a powered z* |
| 9 | N9 (CTL1) | 40 | Record-wide audit: does every lane since 11-01 have criteria committed alone, a MUTATE twin that bites and a Lean exit 0? | hours, bookkeeping | trust, not physics |
| 10 | N10 (RTX1) | 41 | Form B numbers for El Gordo, MACS J0025 and compact ellipticals (M32-type). | days | three red-team rows |
| 11 | N11 (REP1) | 47 | A reproducibility package: environment pins, one Makefile target per deposit, checksums. | a day of engineering | none, but needed for step 48 |

## 4. Things the map found that no step names

- `TABLE.md` (27126ce5b1) still prints G8 FAILS and 9 / 6 / 1. The owner's decision of 2026-12-04 moved G8 to PASSES
  (10 / 5 / 1).
- Scorecard row 38 still reads "due 2026-12-02".
- Several lanes cited above are untracked and have no commit: TFD1-3, `CODEX_rule6_dynamics`, ESM1's record check, the
  MWH1 `run/` folder, and A0ZB1 / A0ZB2's words, which sit only in their `.out` files.
- RGR1 and FPP2 have nothing on disk at this HEAD.

kappa = 1/2 FITTED. Not theory closed. Adopts nothing.
